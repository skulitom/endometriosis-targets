"""Post hoc analyses of reproductive support cells. Distinct controls and indications."""

from __future__ import annotations

import csv
import gzip
import json
from itertools import combinations

import numpy as np
import pandas as pd

from .cultures import delta, enumerate_labels, welch_bounds
from .io import expect, report, source, table
from .scores import (
    CORE,
    GENES,
    PRIMARY,
    holm,
    median_ratios,
    one_to_one,
    summary,
    value_matrix,
)


def study(fname, key, n, text):
    rows = json.loads(source(fname).read_text())["datasets"]
    (d,) = [x for x in rows if x["gse_id"] == key]
    if not (
        d["organism"] == "Homo sapiens"
        and d["n_samples"] == n
        and all(
            s.lower()
            in " ".join([d["title"], d["summary"], d["overall_design"]]).lower()
            for s in text
        )
    ):
        raise ValueError(f"Study mismatch {key}")
    return d


def expected_ids():
    z = pd.read_csv(
        source("GSE179640_DE_stromal_fibroblast_EcP_vs_EuE.tsv"),
        sep="\t",
        keep_default_na=False,
    )
    return one_to_one(z, "symbol", "ensembl_gene_id").loc[list(CORE)]


def gc_load():
    study(
        "geo_endometriosis_01.json",
        "GSE192636",
        10,
        [
            "granulosa",
            "five women with ovarian endometriosis",
            "five with tubal factor infertility",
        ],
    )
    x = pd.read_csv(
        source("b115_GSE192636_mRNA_counts_all.txt.gz"), sep="\t", keep_default_na=False
    )
    group = [p + "_" + str(i) for p in ("Control", "EM") for i in range(1, 6)]
    if x.columns[4:].tolist() != group:
        raise ValueError("Granulosa group mismatch")
    duplicate = x.Gene_id.duplicated(keep=False)
    keep = ~duplicate & ~x.Gene_Name.duplicated(keep=False)
    z = x.loc[keep].set_index("Gene_Name")
    if not (z.loc[list(CORE), "Gene_id"] == expected_ids()).all():
        raise ValueError("Nonunique or changed core IDs")
    raw = x[group].to_numpy(float)
    panel = z[group].reindex(GENES)
    if (
        not np.array_equal(raw, raw.round())
        or not np.isfinite(raw).all()
        or raw.min() < 0
        or not np.isfinite(panel.loc[list(CORE)]).all(axis=None)
    ):
        raise ValueError("Granulosa counts")
    return (
        raw,
        panel.to_numpy(float),
        duplicate.to_numpy(),
        np.array([s.startswith("EM") for s in group]),
    )


def granulosa():
    counts, a, duplicate, labels = gc_load()
    profiles = {
        "median ratios": np.log2(a / median_ratios(counts) + 1).T,
        "unique IDs in size factors": np.log2(
            a / median_ratios(counts[~duplicate]) + 1
        ).T,
        "CPM": np.log2(a / counts.sum(axis=0) * 1e6 + 1).T,
    }
    r = profiles["median ratios"]
    z = value_matrix(r[:, :4])[:, :3]
    est = delta(z, labels)
    p1, p2, n = enumerate_labels(z, labels)
    lo, hi = welch_bounds(z, labels)
    leave = []
    for j in range(len(labels)):
        ok = np.arange(len(labels)) != j
        b = np.log2(a[:4, ok] / median_ratios(counts[:, ok]) + 1).T
        leave.append(delta(value_matrix(b), labels[ok]))
    if n != 252:
        raise ValueError("Group sizes")
    table(
        "granulosa_scores",
        [
            {
                "score": s,
                "log2_change": est[j],
                "ratio": 2 ** est[j],
                "welch_low": lo[j],
                "welch_high": hi[j],
                "assignments": n,
                "p_abs": p1[j],
                "p_two_tails": p2[j],
                "holm_abs": holm(p1)[j],
                "holm_two_tails": holm(p2)[j],
                "omit_one_low": np.min(leave, axis=0)[j],
                "omit_one_high": np.max(leave, axis=0)[j],
            }
            for j, s in enumerate(PRIMARY)
        ],
    )
    table(
        "granulosa_scales",
        [
            dict(method=k, **summary(dict(zip(GENES, delta(y, labels), strict=True))))
            for k, y in profiles.items()
        ],
    )
    table(
        "granulosa_genes",
        [
            {
                "gene": g,
                "unique_and_mapped": np.isfinite(a[i]).all(),
                "log2_change": delta(r, labels)[i],
                "nonzero_case": int((a[i, labels] > 0).sum())
                if np.isfinite(a[i]).all()
                else None,
                "nonzero_reference": int((a[i, ~labels] > 0).sum())
                if np.isfinite(a[i]).all()
                else None,
            }
            for i, g in enumerate(GENES)
        ],
    )
    report(
        "granulosa_check",
        {
            "study": "GSE192636",
            "rows": len(counts),
            "duplicate_ID_rows": duplicate.sum(),
            "test": "ovarian endometriosis",
            "reference": "tubal-factor infertility",
            "n_test": labels.sum(),
            "n_reference": (~labels).sum(),
        },
    )
    return a[:4, ~labels]


def other_gc(primary):
    study("geo_pcos_01.json", "GSE138518", 6, ["granulosa", "PCOS"])
    study("geo_pcos_05.json", "GSE168404", 40, ["granulosa", "control"])
    expect("b212_README.md", "Controls (n=5): C1, C2, C3, C4, C5")
    x = pd.read_excel(
        source("b115_GSE138518_RNA.xlsx"), sheet_name="RNA", keep_default_na=False
    )
    x = x.loc[~x.SYMBOL.duplicated(keep=False)].set_index("SYMBOL")
    nc = ["N20", "N21", "N25"]
    g = x.loc[list(CORE), nc].to_numpy(float)
    h = x.loc[list(CORE), [s + "_FPKM" for s in nc]].to_numpy(float)
    y = pd.read_csv(
        source("b212_GSE168404_mRNA_C-vs-P.all.txt"),
        sep="\t",
        encoding="utf-16",
        keep_default_na=False,
    )
    y = y.loc[~y.iloc[:, 1].duplicated(keep=False)].set_index(y.columns[1])
    u = y.loc[list(CORE), [f"C{i}" for i in range(1, 6)]].to_numpy(float)
    if not np.array_equal(g > 0, h > 0) or not np.isfinite(u).all():
        raise ValueError("Protein-coding transcript identity or coverage")
    rows = []
    for st, frame, grp in [
        ("GSE192636", primary, "tubal-factor infertility"),
        ("GSE138518", g, "N labels"),
        ("GSE168404", u, "C labels"),
    ]:
        if not np.isfinite(frame).all() or frame.min() < 0:
            raise ValueError("Unexpected expression")
        rows.append(
            {
                "study": st,
                "reference": grp,
                "n_profiles": frame.shape[1],
                "nonzero_three_same_profile": (frame[:3] > 0).all(axis=0).sum(),
                "nonzero_four_same_profile": (frame > 0).all(axis=0).sum(),
                **dict(zip(CORE, (frame > 0).sum(axis=1), strict=True)),
            }
        )
    table("granulosa_coverage", rows)


def uterus_samples():
    study(
        "geo_pcos_01.json",
        "GSE171507",
        72,
        ["endometrial stromal cells", "PCOS", "decidualized"],
    )
    with gzip.open(
        source("b115_GSE171507_series_matrix.txt.gz"), "rt", encoding="utf8"
    ) as f:
        rows = [r for r in csv.reader(f, delimiter="\t") if r and r[0].startswith("!")]

    def get(key, prefix=""):
        (hits,) = [r[1:] for r in rows if r[0] == "!" + key and r[1].startswith(prefix)]
        if len(hits) != 72 or not all(v.startswith(prefix) for v in hits):
            raise ValueError("Bad sample descriptions")
        return [s.removeprefix(prefix) for s in hits]

    if ["!Series_pubmed_id", "34381107"] not in rows or set(
        get("Sample_source_name_ch1")
    ) != {"Endometrial stromal cells"}:
        raise ValueError("Source of uterine samples")
    m = pd.DataFrame(
        {
            "title": get("Sample_title"),
            "diagnosis": get("Sample_characteristics_ch1", "condition: "),
            "treatment": get("Sample_characteristics_ch1", "treatment: "),
            "key": get("Sample_geo_accession"),
        }
    )
    m["code"] = m.title.str.split().str[-1]
    m["donor"] = m.title.str.split("_").str[0]
    m["regular"] = m.code.str.fullmatch("S[0-9]+")
    m = m.set_index("code")
    a = pd.read_csv(
        source("b115_GSE171507_GEO_salmon_counts.tsv.gz"), sep="\t", index_col=0
    )
    if not (
        a.columns.is_unique
        and a.index.is_unique
        and m.index.is_unique
        and m.key.is_unique
        and set(a.columns) == set(m.index)
        and m.regular.sum() == 60
        and m.loc[~m.regular, "donor"].nunique() == 1
        and m.groupby("donor").diagnosis.nunique().eq(1).all()
        and m.title.str.split("_").str[1].str.split().str[0].eq(m.treatment).all()
    ):
        raise ValueError("Ambiguous treatment or sample codes")
    r = m[m.regular]
    if not (
        set(r.diagnosis) == {"control", "PCOS"}
        and r.donor.nunique() == 12
        and set(r.treatment) == {"E2", "EP", "V", "EDHT", "EPDHT"}
        and not r.duplicated(["donor", "treatment"]).any()
        and r.groupby("diagnosis").donor.nunique().eq(6).all()
    ):
        raise ValueError("Check paired design")
    return a[m.index], m


def uterus():
    a, m = uterus_samples()
    core = expected_ids().tolist()
    conditions = ["E2", "EP", "V", "EDHT", "EPDHT"]
    ans = []
    for mode, meta in [
        ("regular", m[m.regular]),
        ("regular CPM", m[m.regular]),
        ("all collapsed", m),
    ]:
        vals = a[meta.index].to_numpy(float)
        denom = vals.sum(axis=0) / 1e6 if "CPM" in mode else median_ratios(vals)
        transform = np.log2(a.loc[core, meta.index].to_numpy(float) / denom + 1)
        z = pd.DataFrame(transform.T, index=meta.index, columns=list(CORE))
        z = (
            z.join(meta[["donor", "diagnosis", "treatment"]])
            .groupby(["diagnosis", "donor", "treatment"])
            .mean()
        )
        for diagnosis in ["control", "PCOS"]:
            panel = z.loc[diagnosis]
            for ref, test in combinations(conditions, 2):
                if mode != "regular" and (ref, test) != ("E2", "EP"):
                    continue
                delta = panel.xs(test, level="treatment") - panel.xs(
                    ref, level="treatment"
                )
                if delta.shape != (6, 4):
                    raise ValueError("Check completeness of paired samples")
                paired = value_matrix(delta.to_numpy())
                details = {}
                for j, s in enumerate(PRIMARY):
                    v = paired[:, j]
                    loo = (v.sum() - v) / (len(v) - 1)
                    details[s + "_positive"] = (v > 0).sum()
                    details[s + "_loo_low"] = loo.min()
                    details[s + "_loo_high"] = loo.max()
                ans.append(
                    dict(
                        study="GSE171507",
                        group=diagnosis,
                        mode=mode,
                        test=test,
                        reference=ref,
                        n_donors=len(delta),
                        **summary(delta.mean()),
                        **details,
                    )
                )
    table("uterine_cultures", ans)


def main():
    r = granulosa()
    other_gc(r)
    uterus()
