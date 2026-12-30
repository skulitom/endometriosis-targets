"""Conditional bounds for unmatched labels. Never impute an RNA profile."""

from numbers import Integral

import numpy as np
import pandas as pd

from .contrasts import CORE
from .io import require, table
from .lesions import MARKERS, data


def extended_median(x, extra):
    """Range of medians after appending arbitrary entries on an unbounded scale."""
    x = np.asarray(x, dtype=float)
    require(
        x.ndim == 1
        and len(x) > 0
        and np.isfinite(x).all()
        and isinstance(extra, Integral)
        and 0 <= extra < len(x),
        "Need more observed profiles than additions",
    )
    order = np.sort(x)
    m = len(x) + extra
    middle = np.array([(m - 1) // 2, m // 2])
    return float(order[middle - extra].mean()), float(order[middle].mean())


def compare(x, y, extra):
    a, b = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    lo, hi = extended_median(a, extra)
    require(b.ndim == 1 and len(b) > 0 and np.isfinite(b).all(), "No reference")
    weight = len(a) + extra
    scores = (a[:, None] > b) + 0.5 * (a[:, None] == b)
    lower = scores.sum() / (weight * len(b))
    upper = lower + extra / weight
    level = np.median(b)
    return {
        "observed_test": len(a),
        "observed_reference": len(b),
        "hypothetical_extra": extra,
        "observed_strictly_below_every_reference": int(np.sum(a < b.min())),
        "observed_strictly_above_every_reference": int(np.sum(a > b.max())),
        "observed_median_fold": 2 ** (np.median(a) - level),
        "extended_median_fold_low": 2 ** (lo - level),
        "extended_median_fold_high": 2 ** (hi - level),
        "direction_vs_median": "lower"
        if hi < level
        else "higher"
        if lo > level
        else "unresolved",
        "direction_vs_every_reference": "lower"
        if hi < b.min()
        else "higher"
        if lo > b.max()
        else "unresolved",
        "observed_pair_share": scores.mean(),
        "extended_pair_share_low": lower,
        "extended_pair_share_high": upper,
        "observed_mean_log2_gap": a.mean() - b.mean(),
        "new_group_log2_gap_needed_for_mean_tie": len(a) * (b.mean() - a.mean()) / extra
        if extra
        else None,
    }


def calculations(extra_counts):
    _, x, z, u, log, _ = data()
    require(
        set(extra_counts) == {"P", "S"} and extra_counts == {"P": 2, "S": 2},
        "Review unmatched profiles",
    )
    cpm = np.log2(1e6 * u.div(x.sum(axis=0), axis=1) + 0.5)
    raw = np.log2(u.loc["GCLM"] / u.loc["GCLC"])
    target = []
    common = []
    for method, v in [
        ("log2(count / median ratio + 1)", log),
        ("log2(CPM + 0.5)", cpm),
    ]:
        for ref in ["NC", "EU"]:
            for sub in ["all", "P"]:
                use = (
                    pd.Series(True, index=z.index) if sub == "all" else z.suffix.eq(sub)
                )
                a = z.group.eq("EC") & use
                b = z.group.eq(ref) & use
                extra = (
                    sum(extra_counts.values()) if sub == "all" else extra_counts[sub]
                )
                for name, genes in {"none": [], **MARKERS}.items():
                    base = v.loc[genes].mean(axis=0) if genes else 0
                    w = v.loc[CORE].subtract(base, axis="columns")
                    w.loc["M_minus_C"] = w.loc["GCLM"] - w.loc["GCLC"]
                    require(
                        np.allclose(
                            w.loc["M_minus_C"],
                            v.loc["GCLM"] - v.loc["GCLC"],
                            rtol=1e-10,
                            atol=1e-12,
                        ),
                        "Shared reference cancellation",
                    )
                    if name == "none" and method.startswith("log2(count"):
                        w.loc["unoffset_M_minus_C"] = raw
                    info = {
                        "reference": ref,
                        "suffix": sub,
                        "scale": method,
                        "marker_denominator": name,
                    }
                    for gene, row in w.iterrows():
                        target.append(
                            {**info, "feature": gene, **compare(row[a], row[b], extra)}
                        )
                    low = w.loc["GCLC", a] < w.loc["GCLC", b].min()
                    high = w.loc["GCLM", a] > w.loc["GCLM", b].max()
                    n = int((low & high).sum())
                    common.append(
                        {
                            **info,
                            "observed": int(a.sum()),
                            "extra": extra,
                            "observed_lower_C_higher_M_than_all_references": n,
                            "share_in_expanded_set_low": n / (int(a.sum()) + extra),
                            "share_in_expanded_set_high": (n + extra)
                            / (int(a.sum()) + extra),
                            "majority_for_all_additions": 2 * n > int(a.sum()) + extra,
                        }
                    )
    table("label_bounds", target)
    table("label_joint", common)
