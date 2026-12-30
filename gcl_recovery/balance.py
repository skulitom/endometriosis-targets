"""Expression contrasts on a fixed set of human samples. No reaction rates."""

from itertools import combinations, product

import numpy as np
import pandas as pd

from glutathione.scores import CORE, summary

from .exact_ranks import exact_extrema
from .io import OUT, require, table, verify_note
from .label_limits import compare
from .lesions import data

DEN = ["GCLC", "GSS", "GCLM"]
EPS = 1e-10
WEIGHTS = {
    "equal catalytic": np.array([0.5, 0.5, 0.0]),
    "equal three": np.full(3, 1 / 3),
    **dict(zip(DEN, np.eye(3), strict=True)),
}


def points(x, y, two):
    """Every vertex of the ordering regions on the simplex or catalytic edge."""
    # Columns of each profile are log2 GSR relative to C, GSS and M.
    # Coordinates u and v represent weights on C and GSS. The remaining
    # weight, on M, equals 1-u-v. Equalities are a*u + b*v = c.
    borders = [[1, 0, 0], [0, 1, 0], [1, 1, 1]]
    for z in [x, y]:
        for p, q in combinations(z, 2):
            a, b, c = p - q
            line = np.array([a - c, b - c, -c])
            scale = np.linalg.norm(line[:2])
            if scale > 0:
                borders.append(line / scale)
    candidates = []
    links = (
        ((borders[2], line) for line in borders) if two else combinations(borders, 2)
    )
    for first, second in links:
        a, b, c = first
        d, e, f = second
        det = a * e - b * d
        if abs(det) < 1e-14:
            continue
        u = (e * c - b * f) / det
        v = (a * f - c * d) / det
        w = np.array([u, v, 1 - u - v])
        if w.min() >= -EPS:
            w[w < EPS] = 0
            candidates.append(w / w.sum())
    p = np.array(candidates)
    require(
        len(p) > 0
        and np.isfinite(p).all()
        and np.allclose(p.sum(axis=1), 1, atol=EPS, rtol=0)
        and (not two or (p[:, 2] == 0).all()),
        "Weight domain check",
    )
    return p


def median_gaps(x, y, extra, weights):
    """Smallest and largest median difference for each fixed weight."""
    a = np.sort(x @ weights.T, axis=0)
    level = np.median(y @ weights.T, axis=0)
    n = len(x) + extra
    k = np.array([(n - 1) // 2, n // 2])
    lo = a[k - extra, :].mean(axis=0) - level
    hi = a[k, :].mean(axis=0) - level
    return lo, hi


def extrema(x, y, extra, two):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    require(
        all(
            z.ndim == 2 and z.shape[1] == 3 and len(z) > 0 and np.isfinite(z).all()
            for z in (x, y)
        )
        and isinstance(extra, int)
        and 0 <= extra < len(x),
        "Invalid weight input",
    )
    p = points(x, y, two)
    a, b = median_gaps(x, y, extra, p)
    lo = float(a.min())
    hi = float(b.max())
    # Cross-check against a separate integer grid, all single components
    # and the equal weights including thirds.
    test = (
        np.array(
            [
                [i, j, 60 - i - j]
                for i in range(61)
                for j in range(61 - i)
                if not two or i + j == 60
            ]
        )
        / 60.0
    )
    lower, upper = median_gaps(x, y, extra, test)
    require(
        (a <= b + EPS).all() and lower.min() >= lo - EPS and upper.max() <= hi + EPS,
        "Grid check of varying median order",
    )
    exact_lo, exact_hi = exact_extrema(x, y, extra, two)
    require(
        abs(float(exact_lo) - lo) <= EPS and abs(float(exact_hi) - hi) <= EPS,
        "Integer verification of rank extrema",
    )
    # Count a guaranteed direction for an individual profile only if all
    # possible single-gene denominators satisfy the comparison.
    d = 2 if two else 3
    high = (x[:, :d] > y[:, :d].max(axis=0) + EPS).all(axis=1)
    low = (x[:, :d] < y[:, :d].min(axis=0) - EPS).all(axis=1)
    return {
        "denominators": "GCLC GSS" if two else "GCLC GSS GCLM",
        "observed_test": len(x),
        "observed_reference": len(y),
        "extra": extra,
        "median_log2_gap_min": lo,
        "median_log2_gap_max": hi,
        "median_ratio_min": 2**lo,
        "median_ratio_max": 2**hi,
        "direction": "higher" if lo > EPS else "lower" if hi < -EPS else "unresolved",
        "observed_above_all_for_all_weights": int(high.sum()),
        "observed_below_all_for_all_weights": int(low.sum()),
        "grid_only_low": float(lower.min()),
        "grid_only_high": float(upper.max()),
    }


def crossing(a, b):
    """Weight of the modifier where an average log contrast changes sign."""
    if not np.isfinite([a, b]).all():
        raise ValueError("Non-finite endpoints")
    if abs(a - b) <= EPS or min(a, b) > 0 or max(a, b) < 0:
        return None
    return min(1.0, max(0.0, float(a / (a - b))))


def effect(name, site, reference, cls, kind, logs):
    s = summary(logs)
    return {
        "analysis": name,
        "test": site,
        "reference": reference,
        "class": cls,
        "assay": kind,
        "catalytic_mean": s["ratio_S"],
        "GSR_fold": s["ratio_R"],
        "relative_two": s["ratio_B"],
        "relative_three": 2 ** s["B_with_GCLM"],
        "two_min": 2 ** s["B_two_min"],
        "two_max": 2 ** s["B_two_max"],
        "three_min": 2 ** s["B_three_min"],
        "three_max": 2 ** s["B_three_max"],
        "weight_at_tie": crossing(s["B"], s["B_vs_GCLM"]),
        "all_three_direction": s["sign_three"],
    }


def analyze(counts):
    for name in ["BALANCE_NOTE", "WEIGHT_REGION"]:
        verify_note(name)
    protein, _, z, u, log, _ = data()
    original = u.loc[list(CORE)]
    require((original > 0).all(axis=None), "Positive RNA required")
    panel = np.log2(original)
    relative = panel.loc["GSR"].to_numpy()[:, None] - panel.loc[DEN].T.to_numpy()
    # A common positive within-column change of units must cancel.
    alt = np.log2(original / original.sum(axis=0))
    require(
        np.allclose(
            relative,
            alt.loc["GSR"].to_numpy()[:, None] - alt.loc[DEN].T.to_numpy(),
            atol=EPS,
            rtol=0,
        ),
        "Units",
    )
    shifts = [
        effect(
            "Table S4 transcription",
            "EC",
            "NC",
            "mixed",
            "protein",
            protein.log2FC.to_dict(),
        )
    ]
    bounds = []
    fixed = []
    for ref in ["NC", "EU"]:
        mean = log.loc[:, z.group.eq("EC")].mean(axis=1) - log.loc[
            :, z.group.eq(ref)
        ].mean(axis=1)
        shifts.append(
            effect("GSE212787 normalized", "EC", ref, "mixed", "RNA", mean.to_dict())
        )
        for suffix in ["all", "P"]:
            use = (
                z.suffix.eq(suffix) if suffix == "P" else pd.Series(True, index=z.index)
            )
            a = relative[z.group.eq("EC") & use]
            b = relative[z.group.eq(ref) & use]
            add = sum(counts.values()) if suffix == "all" else counts[suffix]
            labels = {"reference": ref, "suffix": suffix}
            for extra, two in product([0, add], [True, False]):
                bounds.append({**labels, **extrema(a, b, extra, two)})
            for kind, w in WEIGHTS.items():
                fixed.append(
                    {**labels, "denominator": kind, **compare(a @ w, b @ w, add)}
                )
    # Identity of the earlier human paired model inputs is checked in the release checksums.
    paired = pd.read_csv(
        OUT.parents[1] / "glutathione" / "results" / "tissue_scores.tsv", sep="\t"
    )
    paired = paired[paired.study.eq("GSE179640")]
    require(
        len(paired) == 2 and paired.n_paired.tolist() == [8, 7],
        "Review peritoneal contrasts",
    )
    for _, row in paired.iterrows():
        r = effect(
            "GSE179640 EndoTarget paired", "EcP", "EuE", row.cell, "RNA", row.to_dict()
        )
        require(abs(r["relative_two"] - row.ratio_B) < 1e-6, "Prior score discrepancy")
        shifts.append(r)
    stroma = pd.read_csv(OUT / "donor_stromal.tsv", sep="\t").set_index("gene")
    shifts.append(
        effect(
            "GSE179640 alternate paired",
            "EcP",
            "EuE",
            "Stroma",
            "RNA",
            stroma.log2.to_dict(),
        )
    )
    pools = pd.read_csv(OUT / "donor_site.tsv", sep="\t")
    for (test, ref, cls), v in pools.groupby(["test", "reference", "class"]):
        vals = np.log2(v.set_index("gene").mean_ratio)
        shifts.append(effect("GSE179640 pooled", test, ref, cls, "RNA", vals.to_dict()))
    table("balance_means", shifts)
    table("balance_medians", bounds)
    table("balance_fixed", fixed)
