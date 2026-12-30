"""Targeted archive triage, including separate optional manuscript text snapshots.

Numbers count records in a particular archive, never people or qualifying studies.
No private data, prose or hit snippets are written to results.
"""

import json
import re
import unicodedata
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

from glutathione.io import source as archived
from glutathione.literature import bibliography, records

from .io import HERE, REUSE, SNAP, fetch, report, require, source, table


def clean(s):
    text = unicodedata.normalize("NFKC", s or "").lower()
    return re.sub(r"\s+", " ", re.sub("[–—‑−]", "-", text))


PATTERNS = {
    "glutathione": r"\b(?:gsh|gssg|gcl[cm]?|glutathione)\b|(?:gluta(?:mate|myl)|glutamic)[ -]*cysteine|γ[ -]?glu[ -]?cys",
    "production": r"\b(?:gcl[cm]?|gss)\b|(?:gluta(?:mate|myl)|glutamic)[ -]*cysteine|(?:glutathione|gsh)[ -]+(?:de novo |re-?)?(?:synth|turnover|formation|flux|produc)|(?:formation|production|synthesis|turnover) of (?:glutathione|gsh)",
    "stop": r"\bwash(?:ed|ing)?[- ]?(?:out|off|away)|\bwithdraw(?:al|n|ing)?\b|cessation|discontinu(?:ation|ed)|after (?:the )?remov(?:al|ing)|following (?:the )?removal|drug[- ]free|post[- ]wash|treatment[- ]free|reoxygenat|re-?feeding|\b(?:was|were|then) (?:removed|withdrawn)\b",
    "return": r"recov(?:er|ery)|re-?synth|re-?plenish|replet|restor|re-?generat|rebound|return(?:s|ed)? to (?:pre|normal|bas|control)|re-?establish",
    "lesion": r"endometriosis|endometrioti|endometriom|ectopic endometr|ectopic stromal",
    "reproductive": r"endometri|endometrium|eutopic|uterin|uterus|ovarian|ovary|oocyt|granulosa|cumulus|follicular",
    "epithelium": r"epitheli|glandular",
    "stroma": r"stromal?|fibroblast",
    "ferroptosis": r"ferropt|erastin|rsl3|gpx4",
    "timing": r"\b(?:h|hr|hrs|hours?|min|mins|minutes?|days?|time points?|time[- ]?course|time series|longitudinal|kinetic\w*|intervals?)\b",
    "tracer": r"tracer|isotop|(?:13c|15n)[ -]?(?:gly|cys|glu)|label(?:l?ing|led)",
}
PATTERNS = {k: re.compile(v) for k, v in PATTERNS.items()}


def flags(t):
    s = clean(t)
    out = {k: bool(r.search(s)) for k, r in PATTERNS.items()}
    g = out["glutathione"]
    out.update(
        {
            "GSH_and_stop": g and out["stop"],
            "GSH_and_return": g and out["return"],
            "GSH_stop_or_return_reproductive": g
            and out["reproductive"]
            and (out["stop"] or out["return"]),
            "GSH_lesion_stop": g and out["lesion"] and out["stop"],
            "GSH_lesion_return": g and out["lesion"] and out["return"],
            "GSH_lesion_both_cell_terms": g
            and out["lesion"]
            and out["stroma"]
            and out["epithelium"],
            "GSH_lesion_stop_both_cell_terms": g
            and out["lesion"]
            and out["stroma"]
            and out["epithelium"]
            and out["stop"],
            "GSH_lesion_tracer": g and out["lesion"] and out["tracer"],
        }
    )
    return out


def archives():
    old = {str(k): s for k, s in records().items()}
    modern = defaultdict(set)
    geo = defaultdict(set)
    human = set()
    for key in sorted(REUSE):
        if key.startswith("oe_"):
            for entry in json.loads(archived(key).read_text())["papers"]:
                require(
                    entry["source"] == "PubMed" and entry["pmid"].isdigit(),
                    "PMID changed",
                )
                modern[entry["pmid"]].add(
                    entry["title"] + " " + (entry.get("abstract") or "")
                )
        elif key.startswith("geo_"):
            data = json.loads(archived(key).read_text())
            require(
                len(data["datasets"]) == data["n_datasets"], "GEO catalogue changed"
            )
            for entry in data["datasets"]:
                code = entry["gse_id"]
                require(re.fullmatch(r"GSE[0-9]+", code), "Malformed record")
                if "Homo sapiens" in entry["organism"]:
                    human.add(code)
                geo[code].update(
                    entry[k]
                    for k in ["title", "summary", "overall_design"]
                    if entry.get(k)
                )
    updates = {k: " ".join(sorted(v)) for k, v in modern.items()}
    series = {k: " ".join(sorted(geo[k])) for k in sorted(human)}
    titles = bibliography()
    require(
        [len(x) for x in [old, updates, series, titles]] == [29548, 424, 2493, 10000],
        "Archive counts changed",
    )
    return {
        "older PubMed records": old,
        "selected PubMed updates": updates,
        "human GEO descriptions": series,
        "PMC titles": titles,
    }


def scan(pools, stem):
    sizes = []
    leads = []
    for key, docs in pools.items():
        total = defaultdict(int)
        for code, s in sorted(docs.items()):
            f = flags(s)
            for k, v in f.items():
                total[k] += int(v)
            if (
                f["GSH_stop_or_return_reproductive"]
                or f["GSH_lesion_both_cell_terms"]
                or f["GSH_lesion_tracer"]
                or (f["production"] and f["lesion"])
                or (
                    "GEO" in key
                    and f["reproductive"]
                    and f["stop"]
                    and f["ferroptosis"]
                )
            ):
                leads.append({"archive": key, "record": code, **f})
        sizes.append({"archive": key, "records": len(docs), **total})
    table(stem + "_counts", sizes)
    table(stem + "_flags", leads)


def extra(download=False):
    """Optional companion screen. Keep separate from the primary analysis."""
    pins = pd.read_csv(HERE / "text_sources.tsv", sep="\t", keep_default_na=False)
    require(
        pins.key.is_unique
        and pins.sha256.nunique() == 483
        and len(pins) == 494
        and pins.key.str.fullmatch(r"ms_[A-Z]+\d+\.txt").all(),
        "Review secondary text pins",
    )
    for row in pins.itertuples():
        SNAP[row.key] = {
            "bytes": row.bytes,
            "sha256": row.sha256,
            "url": row.url,
            "group": "screen",
        }
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch if download else source, pins.key))
    docs = {}
    for r in pins.itertuples():
        require(
            SNAP[r.key]["sha256"] == SNAP[r.canonical]["sha256"], "Duplicate mismatch"
        )
        if r.key == r.canonical:
            docs[r.key] = source(r.key).read_text(errors="replace")
    require(len(docs) == 483, "Check canonical files")
    scan({"search-selected text files": docs}, "supplement")


def main():
    pools = archives()
    scan(pools, "archive")
    q = pd.read_csv(HERE / "searches.tsv", sep="\t")
    require(
        (q.returned <= q.limit).all()
        and not q.duplicated(["method", "repository", "query"]).any(),
        "Review query records",
    )
    report(
        "discovery",
        {
            "code_queries": q.method.eq("code").sum(),
            "repository_queries": q.method.eq("repo").sum(),
            "at_limit": (q.returned == q.limit).sum(),
            "all_queries": len(q),
            "secondary_text_files": 494,
            "byte_distinct": 483,
            "limitations": "Selected, incomplete GitHub snapshots and search results. Not exhaustive. "
            "Counts overlap across sources. Term co-occurrence is for triage only.",
        },
    )
    return pools
