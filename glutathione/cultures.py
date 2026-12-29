"""GSE87809 primary cultures. The biological unit is the individual, not the cell."""

from __future__ import annotations

import csv
import gzip
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import rankdata, t

from .io import report, source, table
from .scores import (
    GENES,
    PRIMARY,
    WEIGHTS,
    holm,
    human_ids,
    median_ratios,
    one_to_one,
    summary,
    value_matrix,
)


def metadata():
    with gzip.open(
        source("GSE87809_series_matrix.txt.gz"), "rt", encoding="utf-8"
    ) as f:
        meta = [l for l in csv.reader(f, delimiter="\t") if l and l[0].startswith("!")]

    def row(k, start=""):
        [r] = [l[1:] for l in meta if l[0] == "!" + k and l[1].startswith(start)]
        if len(r) != 9:
            raise ValueError("Expect nine cultures")
        return pd.Series(r)

    ids = row("Sample_geo_accession")
    ind = row("Sample_characteristics_ch1", "individual:")
    site = row("Sample_characteristics_ch1", "sites:")
    group = row("Sample_characteristics_ch1", "disease state:")
    case = group.eq("disease state: endometriosis")
    if not (
        ids.is_unique
        and ind.is_unique
        and ids.str.fullmatch("GSM[0-9]+").all()
        and case.sum() == 4
        and (
            case
            == site.str.contains("Ectopic endometriotic stroma : ovary", regex=False)
        ).all()
        and ((~case) == site.str.contains("Endometrial stroma", regex=False)).all()
        and ((~case) == group.eq("disease state: control")).all()
        and row("Sample_organism_ch1").eq("Homo sapiens").all()
        and row("Sample_source_name_ch1").str.startswith("OESC").equals(case)
        and row("Sample_growth_protocol_ch1").nunique() == 1
        and ["!Series_pubmed_id", "28125717"] in meta
    ):
        raise ValueError("Review sample definitions before interpreting")
    return pd.Series(case.to_numpy(), index=ids)


def match_fpkm(d):
    """Check the column order by centered marker-excluded transcript profiles."""
    f = pd.read_csv(
        source("GSE87809_endometriosis_RNA_seq_FPKM.txt.gz"), sep="\t", index_col=0
    )
    f = f[~f.index.duplicated(keep=False)].drop(columns="locus")
    if (
        not f.columns.is_unique
        or len(f.columns) != len(d.columns)
        or not np.isfinite(f.values).all()
        or f.values.min() < 0
    ):
        raise ValueError("Check original matrix")
    shared = d.index.intersection(f.index).difference(GENES)
    keep = shared[(d.loc[shared].min(axis=1) >= 20) & (f.loc[shared].min(axis=1) > 0.1)]

    def relative(x):
        a = np.log2(x.loc[keep].to_numpy(float))
        a -= a.mean(axis=1, keepdims=True)
        return a - np.median(a, axis=0)

    n = len(d.columns)
    cor = np.corrcoef(relative(d).T, relative(f).T)[:n, n:]
    diag = np.diag(cor)
    other = cor[~np.eye(n, dtype=bool)]
    if (
        len(keep) < 1000
        or not np.isfinite(cor).all()
        or diag.min() < 0.9
        or diag.min() - other.max() < 0.1
    ):
        raise ValueError("No clean independent confirmation of FPKM column order")
    return f, {
        "nonpanel_genes": len(keep),
        "smallest_matching_correlation": float(diag.min()),
        "largest_other_correlation": float(other.max()),
    }


def load():
    ct = metadata()
    x = pd.read_csv(
        source("GSE87809_raw_counts_GRCh38.p13_NCBI.tsv.gz"), sep="\t", index_col=0
    )
    if (
        not x.index.is_unique
        or not x.columns.is_unique
        or set(x.columns) != set(ct.index)
    ):
        raise ValueError("Raw matrix identifiers")
    x = x[ct.index]
    counts = x.to_numpy(float)
    if not np.array_equal(counts, np.round(counts)):
        raise ValueError("Integer counts needed")
    x.index = x.index.astype(str).map(
        one_to_one(human_ids(), "EntrezGene ID", "Symbol")
    )
    x = x.loc[x.index.notna()]
    if not x.index.is_unique:
        raise ValueError("Ambiguous symbols")
    fp, qc = match_fpkm(x)
    return (
        ct.to_numpy(),
        counts,
        x.loc[list(GENES)].to_numpy(float),
        fp.loc[list(GENES)].to_numpy(float),
        qc,
    )


def delta(x, label):
    return x[label].mean(axis=0) - x[~label].mean(axis=0)


def enumerate_labels(x, label):
    """Rows are samples. Evaluate all equally sized groups including observed."""
    x = np.asarray(x, float)
    if (
        len(label) != len(x)
        or not np.isfinite(x).all()
        or not 0 < label.sum() < len(label)
    ):
        raise ValueError("Unusable randomization inputs")
    obs = delta(x, label)
    null = []
    for z in combinations(range(len(x)), int(label.sum())):
        ix = np.zeros(len(x), bool)
        ix[list(z)] = True
        null.append(delta(x, ix))
    a = np.asarray(null)
    tol = 1e-12
    absolute = (np.abs(a) >= np.abs(obs) - tol).mean(axis=0)
    tails = np.minimum(
        1, 2 * np.minimum((a <= obs + tol).mean(axis=0), (a >= obs - tol).mean(axis=0))
    )
    return absolute, tails, len(a)


def welch_bounds(x, grp):
    """Model-dependent interval for context only."""
    a, b = x[grp], x[~grp]
    v1 = a.var(axis=0, ddof=1) / len(a)
    v2 = b.var(axis=0, ddof=1) / len(b)
    df = (v1 + v2) ** 2 / (v1**2 / (len(a) - 1) + v2**2 / (len(b) - 1))
    rad = t.ppf(0.975, df) * np.sqrt(v1 + v2)
    est = delta(x, grp)
    return est - rad, est + rad


def main():
    grp, counts, panel, fp, qc = load()
    scale = median_ratios(counts)
    norm = panel / scale
    if norm.min() <= 0:
        raise ValueError("Log sensitivity requires strictly positive expression")
    xs = {
        "median_ratios_plus_one": np.log2(norm + 1).T,
        "median_ratios_no_offset": np.log2(norm).T,
        "raw_no_offset": np.log2(panel).T,
        "FPKM_plus_one": np.log2(fp + 1).T,
    }
    x = xs["median_ratios_plus_one"]
    z = value_matrix(x[:, :4])
    if not np.allclose(
        value_matrix(xs["raw_no_offset"][:, :4])[:, 2],
        value_matrix(xs["median_ratios_no_offset"][:, :4])[:, 2],
    ):
        raise ValueError(
            "Balance is invariant to multiplicative scaling without offsets"
        )
    abs_p, two, n = enumerate_labels(z, grp)
    rank_p, rank_two, _ = enumerate_labels(rankdata(z, axis=0), grp)
    if n != 126:
        raise ValueError("Review cohort size")
    effects = delta(z, grp)
    low, high = welch_bounds(z, grp)
    loo = []
    for i in range(len(grp)):
        keep = np.arange(len(grp)) != i
        a = np.log2(panel[:, keep] / median_ratios(counts[:, keep]) + 1).T
        loo.append(delta(value_matrix(a[:, :4]), grp[keep]))
    fields = {
        "p_abs": abs_p,
        "p_two_tails": two,
        "p_rank_abs": rank_p,
        "p_rank_two_tails": rank_two,
    }
    adjusted = {k: holm(v[:3]) for k, v in fields.items()}
    pairs = z[grp][:, None, :] - z[~grp][None, :, :]
    rows = []
    for j, s in enumerate(WEIGHTS):
        rows.append(
            {
                "score": s,
                "primary": s in PRIMARY,
                "log2_change": effects[j],
                "ratio": 2 ** effects[j],
                "welch_low_log2": low[j],
                "welch_high_log2": high[j],
                "n_labelings": n,
                **{k: v[j] for k, v in fields.items()},
                **{"holm_" + k: v[j] if j < 3 else None for k, v in adjusted.items()},
                "leave_one_out_min": np.min(loo, axis=0)[j],
                "leave_one_out_max": np.max(loo, axis=0)[j],
                "higher_pairs_of_20": int((pairs[:, :, j] > 0).sum()),
                "tied_pairs_of_20": int((pairs[:, :, j] == 0).sum()),
                "smallest_pair_difference": pairs[:, :, j].min(),
                "largest_pair_difference": pairs[:, :, j].max(),
            }
        )
    table("culture_scores", rows)
    table(
        "culture_scales",
        [
            {"scale": label, **summary(dict(zip(GENES, delta(a, grp), strict=True)))}
            for label, a in xs.items()
        ],
    )
    lo, hi = welch_bounds(x, grp)
    table(
        "culture_genes",
        [
            {
                "gene": g,
                "log2_change": delta(x, grp)[j],
                "ratio": 2 ** delta(x, grp)[j],
                "welch_low_log2": lo[j],
                "welch_high_log2": hi[j],
                "min_count": int(panel[j].min()),
                "max_count": int(panel[j].max()),
                "FPKM_plus_one_log2_change": delta(xs["FPKM_plus_one"], grp)[j],
            }
            for j, g in enumerate(GENES)
        ],
    )
    report(
        "culture_check",
        {
            "case_cultures": grp.sum(),
            "control_cultures": (~grp).sum(),
            "reference_rows_all_positive": (counts > 0).all(axis=1).sum(),
            "count_rows": len(counts),
            "FPKM_order_check": qc,
            "case_site": "ovarian ectopic stroma",
            "control_site": "uterine stroma",
            "treatment_or_withdrawal": False,
        },
    )
