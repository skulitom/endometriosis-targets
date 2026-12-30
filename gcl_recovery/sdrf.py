"""Public sample-sheet checks and conditional RNA sensitivity analyses."""

import argparse
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path

import pandas as pd

from glutathione import io as prior

from . import balance, label_limits
from .io import (
    HERE,
    REUSE,
    SDRF_PINS,
    expect,
    fetch,
    report,
    require,
    source,
    table,
    verify_note,
)
from .lesions import data

SAMPLE = "source name"
FILE = "comment[data file]"
ASSAY = "assay name"
LABEL = "comment[label]"
IND = "characteristics[individual]"
SITE = "characteristics[sampling site]"
KIND = "characteristics[sample type]"
PART = "characteristics[organism part]"
GROUP = "characteristics[phenotype]"
STATUS = "characteristics[disease]"
MATERIAL = "characteristics[material type]"
CELL = "characteristics[cell type]"
REPL = "characteristics[biological replicate]"
POOL = "characteristics[pooled sample]"
NORM = "normal endometrium"
EC = "ectopic endometrium"
EU = "eutopic endometrium"
SPECTRA = "proteomic profiling by mass spectrometry"
SETTINGS = {
    "PXD002845": "Primary stromal cells and a reference standard",
    "PXD002444": "Mammary fibroblasts",
    "PXD003252": "Ovarian cancer line",
    "PXD006553": "Oxidative damage in peritoneal lesions",
    "PXD009090": "Uterine lining",
    "PXD011091": "Serum",
    "PXD022354": "12-Z epithelial line with inflammatory stimulation",
    "PXD027648": "Before and after treatment in uterine lining",
    "PXD028199": "Follicular fluid",
}
SHEET_RULES = {
    "glutathione": r"glutathion|\bgsh\b|\bgssg\b|\bgcl[cm]?\b|gluta(?:mate|myl)[ -]*cysteine",
    "label": r"isotop|silac|tracer|13c[ -]?gly|15n[ -]?gly|pulse[ -]?chase",
    "treatment_field": r"\[(?:treatment|exposure|compound|intervention|dose|treatment status)\]",
    "time_field": r"\[[^\]\n\t]*(?:time|duration|post treatment|follow[- ]?up|interval|exposure period|withdrawal)[^\]\n\t]*\]",
    "post_term": r"\b(?:post|pre)[- ]?(?:metformin|treatment|exposure)|after treatment",
    "stop_term": r"\bwash(?:ed|ing)?[- ]?out|withdrawal|discontinuation|cessation|after removal|reoxygenat|treatment[- ]free|replenish|repletion|\brecovery\b",
}
CORE_OLD = [
    "s4_method.txt",
    "s4_readme.txt",
    "s4_note.txt",
    "s4.csv",
    "s8.csv",
    "group_note.txt",
    "gse212787.csv",
    "gse212787_groups.csv",
]


def verify(download):
    for k in ["PROTEOME_NOTE", "LABEL_NOTE", "BALANCE_NOTE", "WEIGHT_REGION"]:
        verify_note(k)
    key = "geo_endometriosis_01.json"
    require(prior.validate(key)["sha256"] == REUSE[key], "Transcriptome record pin")
    (prior.fetch if download else prior.source)(key)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch if download else source, [*SDRF_PINS, *CORE_OLD]))
    digest = prior.sha(HERE.parent / "glutathione" / "results" / "tissue_scores.tsv")
    require(
        digest == "5d515b6a0503d8ed1f1f1795e777cad55eef91bf74aeb03fe5284e9c147013e7",
        "Recheck paired score reference",
    )


def classify(text):
    return {
        f"mentions_{key}": bool(re.search(rx, text, re.IGNORECASE))
        for key, rx in SHEET_RULES.items()
    }


def registered():
    r = []
    for name in sorted(x for x in SDRF_PINS if x.endswith(".html")):
        code = "PXD002845" if name == "pxd_record.html" else Path(name).stem
        s = source(name).read_text()
        require(f"ProteomeXchange Dataset {code}" in s, "Missing project title")
        txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s))
        title_desc = txt.split(" Title ", 1)[1].split(" HostingRepository", 1)[0]
        aliases = set(re.findall(r"IPX\d{10}", s))
        require(len(aliases) <= 1 and len(title_desc) > 25, "Study record structure")
        r.append(
            {
                "dataset": code,
                "alias": next(iter(aliases), None),
                "context": SETTINGS[code],
                **classify(title_desc),
            }
        )
    expect("pxd_record.html", "26654049", "SILAC standard", "stromal cell proteomes")
    expect("PXD022354.html", "12-Z endometriotic cell line", "metabolomic")
    expect(
        "PXD027648.html",
        "IPX0003337000",
        "Paired endometrial tissues",
        "before and after two months",
    )
    expect("PXD028199.html", "IPX0003461000", "follicle fluid")
    require(len(r) == len(SETTINGS), "Missing archived project")
    table("sdrf_projects", r)


def display(d, key):
    if key not in d:
        return "not listed"
    vals = sorted(set(d[key]))
    require(len(vals) < 10 and all(len(v) < 120 for v in vals), "Review group label")
    return " | ".join(vals)


def inventory():
    tables = {}
    out = []
    for name in sorted(k for k in SDRF_PINS if k.endswith(".sdrf.tsv")):
        tag = name.removesuffix(".sdrf.tsv")
        src = source(name)
        d = pd.read_csv(src, sep="\t", keep_default_na=False, dtype=str)
        tables[tag] = d
        desc = src.read_text()
        a = display(d, "comment[sdrf annotation tool]")
        out.append(
            {
                "sheet": tag,
                "accession": tag.split("-")[0],
                "rows": len(d),
                "source_labels": d[SAMPLE].nunique(),
                "assay_labels": d[ASSAY].nunique(),
                "data_files": d[FILE].nunique(),
                "organism": display(d, "characteristics[organism]"),
                "tissue": display(d, PART),
                "cell": display(d, CELL),
                "status": display(d, STATUS),
                "type": display(d, MATERIAL),
                "analysis": display(d, "technology type"),
                "annotation_tool": a.split(";")[0].removeprefix("NT="),
                **classify(desc),
            }
        )
    require(
        len(out) == 25 and len({x["accession"] for x in out}) == 24,
        "Review design search",
    )
    return tables, table("sdrf_coverage", out)


def check_ovarian(d, rna):
    """Compare strings across methods. No inference of identity, pairing or phase."""
    require(
        len(d) == 58
        and d[FILE].is_unique
        and d[ASSAY].is_unique
        and d[MATERIAL].eq("tissue").all()
        and d[CELL].eq("not available").all()
        and d["technology type"].eq(SPECTRA).all()
        and d[LABEL].eq("label free sample").all()
        and d["comment[sdrf annotation tool]"].eq("manual curation").all()
        and d[GROUP].equals(d["factor value[phenotype]"]),
        "PXD036497 design",
    )
    x = d[d[KIND] == "study sample"].copy()
    other = d[d[KIND] == "pooled"]
    require(
        len(x) == 24
        and x[IND].eq("not available").all()
        and x[POOL].eq("not pooled").all()
        and x[SAMPLE].is_unique
        and x[SAMPLE].str.fullmatch(r"(?:NC|EC|EU)[0-9]+[PS]").all()
        and set(rna.index) <= set(x[SAMPLE])
        and set(d[KIND]) == {"study sample", "pooled"}
        and other[POOL].eq("pooled").all(),
        "Review sample overlap",
    )
    checks = []
    x["code"] = x[SAMPLE].str[:2]
    x["linked"] = x[SAMPLE].isin(set(rna.index))
    x["suffix"] = x[SAMPLE].str[-1]
    for code, name, site, n in [
        ("EC", EC, "ovary", 11),
        ("EU", EU, "uterus", 7),
        ("NC", NORM, "uterus", 6),
    ]:
        q = x[x.code == code]
        match = q[q.linked]
        require(
            len(q) == q[REPL].nunique() == n
            and q[SITE].eq(site).all()
            and q[GROUP].eq(name).all()
            and set(rna.index[rna.group == code]) == set(match[SAMPLE]),
            "Unexpected sample annotation",
        )
        checks.append(
            {
                "group": code,
                "source_phenotype": name,
                "sampling_site": site,
                "unpooled_labels": n,
                "RNA_columns_matching_label": len(match),
                "extra_protein_labels": n - len(match),
                **{
                    f"extra_{s}": int((~q.linked & q.suffix.eq(s)).sum())
                    for s in ["P", "S"]
                },
            }
        )
    design = sorted(
        [
            [
                len(z),
                z["comment[technical replicate]"].nunique(),
                z["comment[fraction identifier]"].nunique(),
            ]
            for _, z in other.groupby(SAMPLE)
        ]
    )
    require(design == [[4, 4, 1], [30, 1, 30]], "Check pooled technical replicates")
    extra = x[~x.linked]
    require(len(extra) == 4 and extra.code.eq("EC").all(), "Mismatch in extra labels")
    return (
        checks,
        dict(Counter(extra.suffix)),
        {
            "PXD036497_pooled_labels": len(design),
            "PXD036497_pooled_files": len(other),
            "PXD036497_pooled_structure_files_repeats_fractions": design,
            "PXD036497_linked_by_label_only": int(x.linked.sum()),
            "table_S4_individual_protein_data": False,
            "sample_identity_confirmed": False,
            "matched_people_confirmed": False,
        },
    )


def check_silac(d):
    proof = json.loads(source("PXD002845.evidence.json").read_text())
    history = json.loads(source("PXD002845.provenance.json").read_text())
    trail = history["entries"]
    key = "PXD002845.sdrf.tsv"
    require(
        proof["artifact"] == history["artifact"] == key
        and proof["artifact_sha256"]
        == trail[-1]["sha256_after"]
        == SDRF_PINS[key]["sha256"]
        and all(b["sha256_before"] == a["sha256_after"] for a, b in pairwise(trail)),
        "SDRF integrity chain changed",
    )
    require(
        len(d) == 230
        and d[FILE].nunique() == 115
        and d.groupby(FILE)[ASSAY].nunique().eq(1).all()
        and d.groupby(FILE).size().eq(2).all()
        and d.groupby(FILE)[LABEL].nunique().eq(2).all()
        and d[LABEL].eq("SILAC heavy").equals(d[KIND].eq("reference"))
        and d[LABEL].eq("SILAC light").equals(d[KIND].eq("study sample")),
        "Recheck SILAC metadata",
    )
    a = d[d[KIND] == "study sample"]
    b = d[d[KIND] == "reference"]
    require(
        len(a) == len(b) == 115
        and a[IND].eq("not available").all()
        and a[CELL].eq("stromal cell of endometrium").all()
        and a[POOL].eq("not pooled").all()
        and b[IND].eq("pooled").all()
        and b[POOL].nunique() == 1
        and b[POOL].str.contains("Ishikawa", regex=False).all()
        and a[SAMPLE].nunique() == 16,
        "Review light and heavy roles",
    )
    rows = []
    for (part, status), g in a.groupby([PART, STATUS]):
        rows.append(
            {
                "part": part,
                "status": status,
                "light_source_labels": g[SAMPLE].nunique(),
                "raw_files": g[FILE].nunique(),
                "paired_heavy_channels": len(g),
                "individual_codes_available": False,
            }
        )
    require(
        sum(z["light_source_labels"] for z in rows) == 16 and len(rows) == 3,
        "Study groups",
    )
    return rows


def compare_timing(d):
    group = "factor value[condition]"
    q = d.groupby(group)
    cols = {k: set(g[IND]) for k, g in q}
    left = cols["endometriosis (pre-metformin)"]
    right = cols["endometriosis (post-metformin)"]
    control = cols["normal control"]
    require(
        len(d) == 20
        and d[MATERIAL].eq("tissue").all()
        and d[PART].eq("endometrium").all()
        and len(cols) == 3
        and not (left | right | control) & {"not available", "not applicable", ""}
        and d.groupby([group, IND]).size().eq(2).all()
        and d.groupby([group, IND])[REPL].nunique().eq(2).all(),
        "Unresolved structure of pre/post sample sheet",
    )
    return {
        "IPX0003337000_pre_codes": len(left),
        "IPX0003337000_post_codes": len(right),
        "IPX0003337000_control_codes": len(control),
        "IPX0003337000_shared_pre_post": len(left & right),
        "IPX0003337000_shared_control_pre": len(control & left),
        "IPX0003337000_shared_control_post": len(control & right),
        "IPX0003337000_rows_per_code_condition": 2,
        "IPX0003337000_matched_changes_computed": False,
    }


def other_sources(tables):
    d = tables["PXD066685"]
    e = tables["PXD022354"]
    require(
        d[CELL].eq("stromal cell of endometrium").all()
        and d[MATERIAL].eq("cell").all()
        and d[SAMPLE].is_unique
        and d[IND].eq("not available").all()
        and e[MATERIAL].eq("cell line").all()
        and e[CELL].eq("epithelial cell").all()
        and e.groupby("characteristics[treatment]")[SAMPLE].nunique().eq(3).all(),
        "Check other protein sources",
    )
    pairs = {}
    modes = {}
    for mode in ["neg", "pos"]:
        z = tables["IPX0004595000-" + mode]
        a = z[z[KIND] == "study sample"]
        require(
            a[PART].eq("follicular fluid").all()
            and a["technology type"].eq("LC-MS-based metabolomics").all()
            and a.groupby(STATUS)[SAMPLE].nunique().to_dict()
            == {"endometriosis": 25, "normal": 25},
            "Fluid samples",
        )
        pairs[mode] = set(zip(a[SAMPLE], a[STATUS], strict=True))
        modes[mode] = len(a)
    return {
        "PXD066685_samples": d[GROUP].value_counts().to_dict(),
        "PXD022354_source_labels": e[SAMPLE].nunique(),
        "PXD022354_conditions": e["characteristics[treatment]"].nunique(),
        "PXD022354_files": e[FILE].nunique(),
        "IPX0004595000_study_rows": modes,
        "IPX0004595000_labels_per_status_per_mode": 25,
        "IPX0004595000_same_label_and_group_in_both_modes": len(
            pairs["neg"] & pairs["pos"]
        ),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    verify(p.parse_args().fetch)
    registered()
    sheets, coverage = inventory()
    _, _, z, _, _, _ = data()
    checks, counts, meta = check_ovarian(sheets["PXD036497"], z)
    table("sdrf_overlap", checks)
    table("sdrf_standard", check_silac(sheets["PXD002845"]))
    report(
        "sdrf_audit",
        {
            "sheets": len(sheets),
            "accessions": coverage.accession.nunique(),
            **meta,
            **compare_timing(sheets["IPX0003337000"]),
            **other_sources(sheets),
            "sample_sheet_kinetic_estimates": 0,
            "imputed_samples": 0,
        },
    )
    label_limits.calculations(counts)
    balance.analyze(counts)
    print(
        "Verified 25 annotation sheets. Rechecked mixed-tissue RNA across references and weights."
    )


if __name__ == "__main__":
    main()
