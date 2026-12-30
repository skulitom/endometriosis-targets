"""Check earlier archives with broader terms and no required mention of recovery."""

import argparse
import json
import re
from concurrent.futures import ThreadPoolExecutor
from functools import cache

import pandas as pd

from glutathione import io as prior
from glutathione.literature import journal

from .io import HERE, OUT, REUSE, report, require, table, verify_note
from .screen import PATTERNS, archives, clean

PINS = json.loads((HERE / "search_reuse.json").read_text())
DIRECT = re.compile(
    r"glutathion|\b(?:h?g-?sh|gs-?sg|gsh2|gshr|gsh-?red|gssg-?r|gsh-?px|gsh-?s|gsh-?t|gsr|gss|gcl[cm]?|gcl[hs]s|gcsh|gcsl|gsh1|gcl[ -]?h|gcl[ -]?l)\b"
    r"|buthionine|(?:gamma|γ|y)[ -]?(?:gcs\b|glucys)|(?:gluta(?:mate|myl)|glutamic)[ -]*(?:l[ -]*)?cyst(?:e?in|eine)"
    r"|(?:γ|gamma)[ -]?glu[ -]?cys|glutaredoxin|bis-?glutathion|(?:gsh|gssg)-?grx|grx1-?rogfp"
)
REPRO = re.compile(
    r"endomet|uterin|uterus|eutopic|decidua|menstrua|chocolate cyst|ectopic stroma|adenomyos|ovar(?:y|ies|ian)|oophor|granulosa|oocyt|cumulus|theca cell|follicular|ovulat|folliculogenesis"
)
REDOX = re.compile(
    r"ferropt|redox|antioxid|anti-oxid|oxidative|reactive oxygen|\bros\b|lipid peroxid|gpx-?4|lipid oxid|thiols?|sulfhydryl|sulphydryl|free radicals?|hydrogen peroxide|\bh2o2\b|cystine|erastin|rsl-?3\b"
)
AFTER = re.compile(
    r"\bwash(?:ed|ing)?[- ]?(?:out|off|away)|\bwithdraw(?:al|n|ing)?\b|cessation|discontinu(?:ation|ed)|(?:after|following) (?:the )?remov(?:al|ing)|(?:drug|treatment|compound)[ -]free|post[- ]?wash|\b(?:was|were|then) (?:removed|withdrawn)\b"
    r"|re-?(?:oxygenat|perfu|feed|warm|synthesi|plenish|accumulat|expos|oxidat)|thaw|post[- ]?warm|after warming|recover(?:ed|ing|y)|replet|resum(?:e|ption)|return(?:s|ed)? to (?:pre|normal|bas|control)|after stopping|(?:post|after)[ -]?treatment|pulse[- ]?chase|reversal|rebound"
)
CELL = re.compile(
    r"endometr(?:ial|iotic) cells?|epitheli|stromal?|fibroblast|perivascular|gland(?:s|ular)?\b|granulosa|oocyt|cumulus|organoid|theca cell|ectopic.{0,20}cells?|cell culture|primary cells?"
)
LESION = re.compile(
    r"endometriosis|endometrioti|endometriom|ectopic (?:endometr|stroma)|chocolate cyst"
)
SHARED = [
    "older PubMed records",
    "selected PubMed updates",
    "human GEO descriptions",
    "PMC titles",
]


def verify(fetch):
    verify_note("SEARCH_NOTE")
    verify_note("OMISSION_NOTE")
    keys = dict(PINS)
    keys.update(
        {
            k: v
            for k, v in REUSE.items()
            if k.startswith(("oe_", "geo_"))
            or k in {"pmc_endometriosis.json", "pubmed_results_temporal.RDS"}
        }
    )
    for key, sha in keys.items():
        require(prior.validate(key)["sha256"] == sha, "Changed source version")
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(prior.fetch if fetch else prior.source, keys))
    return len(keys)


def additional():
    docs, n = journal()
    require(n == 140 and len(docs) == 10742, "DOI archive changed")
    out = {"citation DOI": docs}
    for name, key, unit, cols, org, N in [
        ("ferroptosis GEO", "ferro_census.tsv", "gse_id", ["title"], "taxon", 607),
        (
            "ferroptosis omics",
            "ferro_omics.tsv",
            "dataset_id",
            ["disease_or_lineage", "perturbations_or_targets", "title"],
            "species",
            155,
        ),
    ]:
        t = pd.read_csv(prior.source(key), sep="\t", dtype=str, keep_default_na=False)
        z = t[t[org].str.contains("human|homo sapiens", case=False)]
        require(len(z) == N and z[unit].is_unique, "Ferroptosis index changed")
        out[name] = {
            r[unit]: " ".join(r[k] for k in cols) for r in z.to_dict("records")
        }
    return out


def identify(t, shared):
    v = clean(t)
    base = bool(PATTERNS["glutathione"].search(v))
    g = base or bool(DIRECT.search(v))
    r = bool(REPRO.search(v))
    redox = bool(REDOX.search(v))
    after = bool(AFTER.search(v))
    a = g and (shared or r)
    b = r and redox and after
    c = redox and bool(LESION.search(v)) and bool(CELL.search(v))
    return {
        "cell_rule": c,
        "initial_term": base,
        "expanded_term": g,
        "reproductive": r,
        "oxidative": redox,
        "timing": after,
        "direct_rule": a,
        "indirect_rule": b,
        "selected": a or b or c,
    }


@cache
def collections():
    old = archives()
    require(list(old) == SHARED, "Primary sources changed")
    return {**old, **additional()}


def selected():
    for name, docs in collections().items():
        for code, body in sorted(docs.items()):
            yield name, code, identify(body, name in SHARED)


def url(code):
    if code.isdigit():
        return "https://pubmed.ncbi.nlm.nih.gov/" + code + "/"
    if re.fullmatch(r"PMC[0-9]+", code):
        return "https://pmc.ncbi.nlm.nih.gov/articles/" + code + "/"
    if re.fullmatch(r"GSE[0-9]+", code):
        return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + code
    if re.fullmatch(r"ST[0-9]+", code):
        return (
            "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID="
            + code
        )
    require(
        bool(re.fullmatch(r"10\.\d+/[a-z0-9./_-]+", code)),
        "Review unfamiliar identifier",
    )
    return "https://doi.org/" + code


def pooled(stats):
    """Pool sample means and sample standard deviations by the exact identities."""
    n = sum(a for a, m, s in stats)
    require(
        len(stats) > 0
        and all(
            isinstance(a, int) and a > 1 and s >= 0 and m >= 0 for a, m, s in stats
        ),
        "Review fluid data",
    )
    mean = sum(a * m for a, m, s in stats) / n
    ss = sum((a - 1) * s * s + a * (m - mean) ** 2 for a, m, s in stats)
    return n, mean, (ss / (n - 1)) ** 0.5


def fluid():
    d = clean(collections()[SHARED[0]]["12860343"])
    x = re.findall(r"([0-9]+\.[0-9]+)\s*\+/-\s*([0-9]+\.[0-9]+)\s*micromol/ml", d)
    n = re.findall(r"\bn=(\d+)", d)
    require(
        x == [("0.22", "0.01"), ("0.21", "0.05"), ("0.24", "0.03"), ("0.23", "0.05")]
        and n == ["11", "10", "17", "12"]
        and all(
            t in d
            for t in [
                "follicular or dermoid",
                "i or ii rafs",
                "mean (+/-s.d.)",
                "no significant difference",
            ]
        ),
        "Review archived concentration record",
    )
    stats = [(int(i), float(m), float(s)) for i, (m, s) in zip(n, x, strict=True)]
    a, b = pooled(stats[:2]), pooled(stats[2:])
    groups = [
        "stage I or II",
        "stage III or IV",
        "follicular cyst",
        "dermoid cyst",
        "combined endometriosis",
        "combined other cysts",
    ]
    table(
        "search_fluid",
        [
            {
                "PMID": "12860343",
                "group": name,
                "source": "rounded abstract" if i < 4 else "derived",
                "n": c,
                "mean_micromol_per_ml": mean,
                "sd_micromol_per_ml": sd,
            }
            for i, (name, (c, mean, sd)) in enumerate(
                zip(groups, [*stats, a, b], strict=True)
            )
        ],
    )
    half = 0.005
    return {
        "derived_ratio": a[1] / b[1],
        "derived_difference_micromol_per_ml": a[1] - b[1],
        "rounding_only_ratio_low": (a[1] - half) / (b[1] + half),
        "rounding_only_ratio_high": (a[1] + half) / (b[1] - half),
        "sample": "peritoneal fluid",
        "denominator": "other ovarian cysts",
        "limitation": "The sensitivity to rounding excludes sampling uncertainty. No cellular rate or healthy reference.",
    }


def checked(records):
    review = pd.read_csv(
        HERE / "search_review.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    cells = pd.read_csv(
        HERE / "search_cells.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    initial = pd.read_csv(OUT / "archive_flags.tsv", sep="\t", dtype=str)
    known = pd.read_csv(OUT / "evidence.tsv", sep="\t", dtype=str)
    idx = ["archive", "record"]

    def pair_set(t):
        return set(t[idx].itertuples(index=False, name=None))

    for sheet in [review, cells]:
        require(len(pair_set(sheet)) == len(sheet), "Repeated archive record")
    first = records[records.direct_rule | records.indirect_rule]
    second = records[records.cell_rule & ~(records.direct_rule | records.indirect_rule)]
    require(
        pair_set(first) == pair_set(review)
        and pair_set(second) == pair_set(cells)
        and pair_set(initial) <= pair_set(first),
        "A candidate has not been reviewed",
    )
    for row in review.itertuples():
        require(
            len(row.anchor) >= 3
            and clean(row.anchor) in clean(collections()[row.archive][row.record])
            and row.reading,
            "Review anchor no longer matches",
        )
    require(
        cells.topic.str.len().gt(0).all()
        and {"19498006", "33378529"} <= set(cells.record)
        and {"19895372", "31439975", "28457937", "GSE247695"} <= set(review.record),
        "Positive controls for contextual coverage",
    )
    reviewed = first.merge(review, on=idx, validate="one_to_one")
    more = second.merge(cells, on=idx, validate="one_to_one")
    columns = idx + [
        "link",
        "in_initial_flags",
        "in_main_ledger",
        "initial_term",
        "expanded_term",
        "direct_rule",
        "indirect_rule",
        "cell_rule",
    ]
    for df in [reviewed, more]:
        df["link"] = df.record.map(url)
        df["in_initial_flags"] = [
            pair in pair_set(initial)
            for pair in df[idx].itertuples(index=False, name=None)
        ]
        df["in_main_ledger"] = df.record.isin(set(known.id))
    table("search_reviewed", reviewed[columns + ["category", "setting", "reading"]])
    table("search_omissions", more[columns + ["topic", "comment"]])
    return {
        "first_stage_rows": len(first),
        "additional_cells_rows": len(second),
        "rows_in_initial_flags": len(initial),
        "rows_in_main_ledger": int(records.record.isin(set(known.id)).sum()),
        "unique_ids_in_selection": records.record.nunique(),
        "first_stage_primary_reasons": review.category.value_counts().to_dict(),
        "new_compatible_kinetic_comparisons_verified": 0,
        "review_basis": "AI triage of available text, excerpts and titles. Older records can contain stray text. Anchors check alignment only. These decisions cannot exclude measurements elsewhere.",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    count = verify(p.parse_args().fetch)
    queries = pd.read_csv(HERE / "expanded_queries.tsv", sep="\t")
    require(
        not queries.duplicated(["batch", "row"]).any()
        and (queries.returned <= queries.limit).all(),
        "Query totals",
    )
    fields = pd.DataFrame(
        [{"archive": name, "record": code, **row} for name, code, row in selected()]
    )
    fields["secondary_only"] = (
        fields.cell_rule & ~fields.direct_rule & ~fields.indirect_rule
    )
    stats = fields.drop(columns="record").groupby("archive", sort=False).sum()
    stats.insert(0, "n", fields.groupby("archive").size())
    stats.insert(
        1,
        "empty_text",
        [sum(not s.strip() for s in docs.values()) for docs in collections().values()],
    )
    table("search_counts", stats.reset_index())
    flags = fields[fields.selected]
    report(
        "search_audit",
        {
            "pins_checked": count,
            **checked(flags),
            "PMID_12860343": fluid(),
            "queries": len(queries),
            "at_limit": int(queries.returned.eq(queries.limit).sum()),
            "overall_scope": "Records can overlap and are not an exhaustive sample of studies.",
        },
    )
    print("Expanded archive entries checked", len(flags))


if __name__ == "__main__":
    main()
