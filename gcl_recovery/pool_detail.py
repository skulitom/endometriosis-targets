"""Post hoc checks of spacing, overlap and protein agreement. See POOL_DETAIL.md."""

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from .io import require, table
from .pool_data import GROUP


def edges(d):
    n = len(d)
    c, m, y = (d[g].to_numpy() for g in ["GCLC", "GCLM", "GSH"])
    low, high = np.where(c[:, None] < c[None, :])
    ok = m[low] != m[high]
    i, j = low[ok], high[ok]
    a, b = (rankdata(x, method="average") - 1 for x in [c, m])
    ac = a[j] - a[i]
    am = np.abs(b[i] - b[j])
    # Four bins of rank positions. Ties use the average position.
    bins = np.floor(4 * a / n)
    return pd.DataFrame(
        {
            "distance": ac,
            "rank_gap": ac / (n - 1),
            "larger_axis": np.sign(ac - am),
            "bin_pair": 4 * bins[i] + bins[j],
            "opposed": m[i] > m[j],
            "score": 0.5 + 0.5 * np.sign(y[j] - y[i]),
        }
    )


def align(g, by):
    rows = []
    for _, t in g.groupby(by):
        left = t.loc[t.opposed, "score"]
        right = t.loc[~t.opposed, "score"]
        nl, nr = len(left), len(right)
        if nl and nr:
            rows.append((nl, nr, nl * nr / (nl + nr), left.mean(), right.mean()))
    if not rows:
        return None
    a = np.array(rows)
    x, y = np.average(a[:, 3:], axis=0, weights=a[:, 2])
    return {
        "strata": len(rows),
        "opposed_pairs": int(a[:, 0].sum()),
        "both_lower_pairs": int(a[:, 1].sum()),
        "opposed_fraction": x,
        "both_lower_fraction": y,
        "difference": x - y,
    }


def lineages(z):
    for _, d in z.groupby(GROUP):
        if len(d) >= 5:
            yield d


def gaps(sets):
    records = []
    for field, key, condition in [
        ("rank gap in C", "up to 25%", lambda d: d.rank_gap <= 0.25),
        (
            "rank gap in C",
            "over 25% through 50%",
            lambda d: d.rank_gap.between(0.25, 0.5, inclusive="right"),
        ),
        (
            "rank gap in C",
            "over 50% through 75%",
            lambda d: d.rank_gap.between(0.5, 0.75, inclusive="right"),
        ),
        ("rank gap in C", "over 75%", lambda d: d.rank_gap > 0.75),
        ("relative gaps", "larger C gap", lambda d: d.larger_axis > 0),
        ("relative gaps", "equal gaps", lambda d: d.larger_axis == 0),
        ("relative gaps", "larger M gap", lambda d: d.larger_axis < 0),
    ]:
        a = [d.loc[condition(d) & d.opposed, "score"] for d in sets]
        a = [v for v in a if len(v)]
        fractions = [v.mean() for v in a]
        records.append(
            {
                "comparison": field,
                "subset": key,
                "lineages": len(a),
                "pairs": sum(map(len, a)),
                "equal_lineage_fraction": np.mean(fractions) if a else np.nan,
                "pair_weighted_fraction": pd.concat(a).mean() if a else np.nan,
                "lineages_with_10_pairs": sum(len(v) >= 10 for v in a),
                "mean_among_lineages_with_10_pairs": np.mean(
                    [v.mean() for v in a if len(v) >= 10]
                )
                if any(len(v) >= 10 for v in a)
                else np.nan,
            }
        )
    return records


def concordance(d):
    a, b, c, m = (d[k].to_numpy() for k in ["GCLC_RNA", "GCLM_RNA", "GCLC", "GCLM"])
    i, j = np.where((a[:, None] < a[None, :]) & (b[:, None] > b[None, :]))
    tie = (c[i] == c[j]) | (m[i] == m[j])
    x, y = c[i] < c[j], m[i] > m[j]
    kinds = {
        "both protein directions": x & y,
        "C only": x & ~y,
        "M only": ~x & y,
        "neither": ~x & ~y,
    }
    return {
        "total": len(i),
        "protein tie": int(tie.sum()),
        **{key: int((v & ~tie).sum()) for key, v in kinds.items()},
    }


def analyze(z):
    sets = [edges(d) for d in lineages(z)]
    table("pool_spacing", gaps(sets))
    out = []
    for by in ["distance", "bin_pair"]:
        rows = [r for g in sets if (r := align(g, by)) is not None]
        require(len(rows) >= 2, "Insufficient support for gap adjustment")
        d = pd.DataFrame(rows)
        leave = (d.difference.sum() - d.difference) / (len(rows) - 1)
        out.append(
            {
                "match": by,
                "lineages": len(rows),
                "strata": int(d.strata.sum()),
                "opposed_pairs": int(d.opposed_pairs.sum()),
                "both_lower_pairs": int(d.both_lower_pairs.sum()),
                "opposed_fraction": d.opposed_fraction.mean(),
                "both_lower_fraction": d.both_lower_fraction.mean(),
                "difference": d.difference.mean(),
                "drop_one_min": leave.min(),
                "drop_one_max": leave.max(),
            }
        )
    table("pool_overlap", out)
    allrows = [
        concordance(d) for d in lineages(z.dropna(subset=["GCLC_RNA", "GCLM_RNA"]))
    ]
    d = pd.DataFrame(allrows)
    d = d.loc[d.total > 0]
    require(
        d.total.eq(d.drop(columns=["total"]).sum(axis=1)).all(), "Agreement partition"
    )
    table(
        "pool_agreement",
        [
            {
                "agreement_given_lower_C_higher_M_RNA": key,
                "lineages": len(d),
                "rna_pairs": int(d.total.sum()),
                "pairs": int(d[key].sum()),
                "equal_lineage_fraction": (d[key] / d.total).mean(),
                "pair_weighted_fraction": d[key].sum() / d.total.sum(),
            }
            for key in d.columns
            if key != "total"
        ],
    )
