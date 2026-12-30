"""Additional search of pinned public metabolomics catalogs. No sample data queried."""

import re
from concurrent.futures import ThreadPoolExecutor

import duckdb
import pandas as pd

from .io import HERE, SNAP, expect, fetch, report, require, source, table

TERMS = {
    "lesion": r"endometriosis|endometriotic|endometrioma|ectopic endometr",
    "reproductive": r"endometri|uterine|uterus|menstrua|ovarian|ovary|follicular fluid|granulosa|oocyt|cumulus cell",
    "glutathione_or_product": r"glutathione|\bGSH\b|\bGSSG\b|\bGCL[CM]?\b|glutamyl.?cystein",
    "stop_or_return": r"wash[- ]?out|post[- ]?wash|withdra|cessation|after removal|drug[- ]?free|re[- ]?feeding|reoxygenat|repleni|repletion|resynth|recovery",
}
REFMET = {"glutathione", "oxidized glutathione", "gamma-glutamylcysteine"}


def study_list():
    expect("mtbls_notes.txt", "2,560 distinct MTBLS accessions")
    z = pd.read_excel(
        source("mtbls_metadata.xlsx"), index_col=0, engine="openpyxl"
    ).T.fillna("")
    require(
        z.index.is_unique
        and z.shape == (2560, 15)
        and (z["MTBLS.Accession"] == z.index).all(),
        "Review MetaboLights catalog",
    )
    return {
        k: f"{v['MTBLS.StudyTitle']} {v['MTBLS.StudyDescription']}"
        for k, v in z.iterrows()
    }


def extra_headers(download=False):
    pins = pd.read_csv(HERE / "header_sources.tsv", sep="\t", keep_default_na=False)
    require(
        pins.accession.is_unique
        and len(pins) == 352
        and pins.bytes.eq(8192).all()
        and pins.accession.str.fullmatch(r"MTBLS\d+").all(),
        "Invalid supplemental headers",
    )
    for r in pins.itertuples():
        name = r.accession + ".head"
        require(
            ("/mztabm/" + r.accession + "/") in r.url and r.url.endswith(".mztab"),
            "Header URI",
        )
        SNAP[name] = {
            "url": r.url,
            "sha256": r.sha256,
            "bytes": 8192,
            "group": "header",
        }
    with ThreadPoolExecutor(max_workers=3) as pool:
        paths = list(pool.map(fetch if download else source, pins.accession + ".head"))
    docs = {}
    truncated = 0
    for path in paths:
        content = path.read_bytes().decode("utf8", errors="replace")
        a = content.splitlines()
        row = [s for s in a if s.startswith(("MTD\ttitle\t", "MTD\tdescription\t"))]
        require(
            len(row) == 2 and "MTD\tmzTab-ID\t" + path.stem in a, "Check study header"
        )
        truncated += int(a[-1] == row[-1] and not content.endswith("\n"))
        docs[path.stem] = " ".join(q.split("\t", 2)[2] for q in row)
    return docs, truncated


def workbench():
    expect(
        "mw_notes.txt",
        "734 had at least 100 distinct normalized names",
        "1,890 studies",
    )
    expect(
        "mw_method.txt",
        "CREATE TABLE IF NOT EXISTS study (",
        "CREATE TABLE IF NOT EXISTS study_refmet_name (",
    )
    config = {
        "threads": 1,
        "enable_external_access": False,
        "allow_unsigned_extensions": False,
        "autoinstall_known_extensions": False,
        "autoload_known_extensions": False,
    }
    with duckdb.connect(
        str(source("mw_catalog.duckdb")), read_only=True, config=config
    ) as db:
        db.execute("SET lock_configuration = true")
        rows = db.execute(
            "SELECT study_id,title,unique_refmet_name_count FROM study WHERE human_sample_count>0 ORDER BY study_id"
        ).fetchall()
        names = db.execute(
            "SELECT study_id,name_key FROM study_refmet_name WHERE name_key IN ('glutathione','oxidized glutathione','gamma-glutamylcysteine') ORDER BY study_id,name_key"
        ).fetchall()
        counts = dict(
            db.execute(
                "SELECT study_id,count(*) FROM study_refmet_name GROUP BY study_id"
            ).fetchall()
        )
    require(
        len(rows) == len({k for k, _, _ in rows}) == 1890
        and len(counts) == 734
        and sum(counts.values()) == 303413
        and all(c == counts.get(k) for k, _, c in rows if c and c >= 100),
        "Check study eligibility",
    )
    matched = {k: set() for k in counts}
    for k, name in names:
        matched[k].add(name)
    require(all(s <= REFMET for s in matched.values()), "Check annotation vocabulary")
    return {k: text or "" for k, text, _ in rows}, matched


def evaluate(tag, docs, matched=None):
    counts = []
    leads = []
    for key, s in sorted(docs.items()):
        flags = {k: bool(re.search(v, s, re.IGNORECASE)) for k, v in TERMS.items()}
        if matched is not None:
            flags.update(
                {
                    "has_name_set": key in matched,
                    "named_GSH": "glutathione" in matched.get(key, set()),
                    "named_GSSG": "oxidized glutathione" in matched.get(key, set()),
                    "named_GCL_product": "gamma-glutamylcysteine"
                    in matched.get(key, set()),
                    "named_all_three": matched.get(key) == REFMET,
                }
            )
        names = matched.get(key, set()) if matched is not None else set()
        flags["metabolite_and_stop"] = (
            bool(names or flags["glutathione_or_product"]) and flags["stop_or_return"]
        )
        flags["reproductive_and_stop"] = (
            flags["reproductive"] and flags["stop_or_return"]
        )
        flags["reproductive_and_metabolite"] = flags["reproductive"] and (
            flags["glutathione_or_product"] or bool(names)
        )
        flags["reproductive_metabolite_and_stop"] = (
            flags["reproductive"] and flags["metabolite_and_stop"]
        )
        counts.append(flags)
        if (
            flags["lesion"]
            or flags["reproductive_and_stop"]
            or flags["reproductive_and_metabolite"]
        ):
            leads.append({"archive": tag, "accession": key, **flags})
    return {
        "archive": tag,
        "records": len(counts),
        **pd.DataFrame(counts).sum().to_dict(),
    }, leads


def main(download=False):
    original = study_list()
    other, truncated = extra_headers(download)
    require(set(original).isdisjoint(other), "Duplicate accession")
    titles, names = workbench()
    results = []
    leads = []
    for group in [
        ("MetaboLights inventory", original, None),
        ("additional mzTab-M headers", other, None),
        ("Workbench human titles", titles, names),
    ]:
        details, hits = evaluate(*group)
        results.append(details)
        leads.extend(hits)
    table("metabolite_catalogs", results)
    table("metabolite_flags", leads)
    queries = pd.read_csv(HERE / "additional_queries.tsv", sep="\t")
    require(
        (queries.returned <= queries.limit).all()
        and not queries.duplicated(["method", "query"]).any(),
        "Unexpected query counts",
    )
    expect(
        "st585.txt",
        "STUDY_ID:ST000585",
        "DEEP ENDOMETRIOSIS",
        "prospective case-control study",
    )
    report(
        "metabolite_search",
        {
            "searches_after_initial_release": len(queries),
            "at_result_limit": int(queries.returned.eq(queries.limit).sum()),
            "titles_only_workbench": len(titles),
            "with_refmet_name_sets": len(names),
            "supplemental_MetaboLights_headers": len(other),
            "description_may_be_truncated": truncated,
            "scope": "Two overlapping resources. The first 8192 bytes of one mzTab-M per additional MetaboLights accession. Many Workbench name sets and all metabolite intensities are absent from its catalog. Missing annotations do not preclude a measurement.",
        },
    )
