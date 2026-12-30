"""Scale-specific comparisons of the two GCL subunits. No activity conversion."""

from __future__ import annotations

from itertools import combinations

import numpy as np
from scipy.stats import t

from .io import require

SUBS = ["GCLC", "GCLM"]
CORE = SUBS + ["GSS", "GSR", "GPX4"]
IDENTITY = {
    "GCLC": ("ENSG00000001084", "P48506"),
    "GCLM": ("ENSG00000023909", "P48507"),
    "GSS": ("ENSG00000100983", "P48637"),
    "GSR": ("ENSG00000104687", "P00390"),
    "GPX4": ("ENSG00000167468", "P36969"),
}


def two(x, y):
    """Log2 changes in C, M, and their difference. No within-sample stoichiometry."""
    a, b = float(x), float(y)
    require(np.isfinite([a, b]).all(), "Two finite log contrasts needed")
    return {
        "log2_C": a,
        "log2_M": b,
        "log2_M_minus_C": b - a,
        "C_fold": 2**a,
        "M_fold": 2**b,
        "relative_M_over_C": 2 ** (b - a),
        "lower_C_higher_M": a < 0 < b,
    }


def panel(x):
    """Observations by C, M and M minus C. Inputs already on log or array scale."""
    a = np.asarray(x, float)
    require(
        a.ndim == 2 and a.shape[1] == 2 and len(a) > 0 and np.isfinite(a).all(),
        "Need two finite columns for C and M",
    )
    return np.column_stack((a, a[:, 1] - a[:, 0]))


def contrast(x, idx):
    idx = np.asarray(idx)
    require(
        idx.dtype == bool and idx.shape == (len(x),) and idx.any() and not idx.all(),
        "Two groups needed",
    )
    return x[idx].mean(axis=0) - x[~idx].mean(axis=0)


def assignments(x, labels):
    """Descriptive rank among all equal-size assignments. No disease randomization assumed."""
    x = np.asarray(x, float)
    labels = np.asarray(labels)
    obs = contrast(x, labels)
    require(
        x.ndim == 2 and np.isfinite(x).all() and len(x) <= 18,
        "Small comparable sample panels only",
    )
    k = int(labels.sum())
    groups = np.array(list(combinations(range(len(x)), k)))
    a = x[groups].sum(axis=1)
    delta = a / k - (x.sum(axis=0) - a) / (len(x) - k)
    return len(delta), (np.abs(delta) >= np.abs(obs) - 1e-10).sum(axis=0)


def unpaired(x, labels):
    """Separate, non-overlapping profiles. Values must be comparable within each column."""
    y = panel(x)
    labels = np.asarray(labels)
    obs = contrast(y, labels)
    pos, neg = y[labels], y[~labels]
    require(min(len(pos), len(neg)) >= 2, "Insufficient observations")
    loo = np.array(
        [contrast(np.delete(y, i, 0), np.delete(labels, i)) for i in range(len(y))]
    )
    n, rank = assignments(y, labels)
    p = (pos[:, None, :] > neg[None, :, :]).mean((0, 1))
    ties = (pos[:, None, :] == neg[None, :, :]).mean((0, 1))
    return [
        {
            "feature": feature,
            "test_n": len(pos),
            "reference_n": len(neg),
            "change": obs[j],
            "relative_fold": 2 ** obs[j],
            "median_difference": np.median(pos[:, j]) - np.median(neg[:, j]),
            "omit_one_min": loo[:, j].min(),
            "omit_one_max": loo[:, j].max(),
            "fraction_larger_ties_half": p[j] + ties[j] * 0.5,
            "assignments": n,
            "absolute_as_extreme": int(rank[j]),
            "assignment_fraction": rank[j] / n,
        }
        for j, feature in enumerate(SUBS + ["M_minus_C"])
    ]


def paired(delta):
    """Within-person tissue differences. No assumptions about raw array intensity scales."""
    y = panel(delta)
    n = len(y)
    require(n >= 2, "Need multiple pairs")
    m = y.mean(axis=0)
    loo = (y.sum(axis=0) - y) / (n - 1)
    err = t.ppf(0.975, n - 1) * y.std(axis=0, ddof=1) / np.sqrt(n)
    out = {
        "pairs": n,
        "both_directions": int(((y[:, 0] < 0) & (y[:, 1] > 0)).sum()),
        "C_lower": int((y[:, 0] < 0).sum()),
        "M_higher": int((y[:, 1] > 0).sum()),
        "M_minus_C_positive": int((y[:, 2] > 0).sum()),
    }
    return [
        {
            **out,
            "feature": feature,
            "change": m[j],
            "median": np.median(y[:, j]),
            "t95_low": m[j] - err[j],
            "t95_high": m[j] + err[j],
            "omit_one_min": loo[:, j].min(),
            "omit_one_max": loo[:, j].max(),
        }
        for j, feature in enumerate(SUBS + ["M_minus_C"])
    ]
