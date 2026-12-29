"""Glutathione mass balance and partial identification. All built-in examples are mathematical.

Per fixed viable population at an instant. H and D are molecule amounts of GSH and GSSG.
Synthesis and import are in reduced units. P, R and loss_D are in molecules of GSSG
per unit time. Z is total labeled glutathione units. ZD counts labeled halves of GSSG.
Assume instantaneous mixing, no label preference, no other tracked pools or interconversion.
This module has no mapping from RNA, protein, viability or MS intensity to a rate.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import linprog

from .io import report, table

RATES = ("synthesis", "recycling", "oxidation", "loss_H", "loss_D", "import_H")
MASS = np.array([[1, 2, -2, -1, 0, 1], [0, -1, 1, 0, -1, 0]], float)
TOTAL = MASS[0] + 2 * MASS[1]


def isotope_rows(fH, fD, u, uI=0.0):
    """Fractions at the observed instant. fD is per half, not per disulfide molecule."""
    if not all(0 <= k <= 1 for k in (fH, fD, u, uI)):
        raise ValueError("Label fractions must lie in [0,1]")
    return np.array(
        [[u, 0, 0, -fH, -2 * fD, uI], [0, -2 * fD, 2 * fH, 0, -2 * fD, 0]], float
    )


def ranges(matrix, observed, error=0.0, bounds=None):
    """Project a nonnegative linear feasible set onto each rate axis.

    error is an absolute observation band per derivative. Infinite endpoints are valid.
    An inconsistent set raises ValueError. A point is only identified under the stated
    model and constraints. No probabilistic uncertainties are inferred by this routine.
    """
    a = np.asarray(matrix, float)
    b = np.asarray(observed, float)
    if a.ndim != 2 or a.shape != (len(b), len(RATES)) or b.ndim != 1:
        raise ValueError("Expected one scalar observation per row and six rate columns")
    tol = np.broadcast_to(np.asarray(error, float), b.shape)
    if (tol < 0).any() or any(not np.isfinite(v).all() for v in (a, b, tol)):
        raise ValueError("Expect finite observations and nonnegative bands")
    bds = [(0, None)] * len(RATES) if bounds is None else list(bounds)
    if len(bds) != len(RATES) or any(
        l is None
        or not np.isfinite(l)
        or l < 0
        or (r is not None and (not np.isfinite(r) or r < l))
        for l, r in bds
    ):
        raise ValueError("Bounds must admit nonnegative finite rates")

    def optimize(c):
        res = linprog(
            c,
            A_ub=np.r_[a, -a],
            b_ub=np.r_[b + tol, -b + tol],
            bounds=bds,
            method="highs",
        )
        if res.status == 3:
            return -np.inf
        if res.status == 2:
            raise ValueError("Inconsistent observations")
        if not res.success:
            raise ArithmeticError(res.message)
        return float(res.fun)

    return {
        s: (max(0.0, optimize(e)), -optimize(-e))
        for s, e in zip(RATES, np.eye(len(RATES)), strict=True)
    }


def example_rows():
    # A fabricated, unitless point inside the model. No concentrations or interventions.
    v = np.array([4.0, 3.0, 4.0, 1.0, 0.5, 0.0])
    fixed = {3, 4, 5}
    bare = np.eye(6)
    mixed = isotope_rows(0.25, 0.125, 0.5)
    equal = isotope_rows(0.25, 0.25, 0.5)
    close = isotope_rows(0.25, 0.249, 0.5)

    def setup(rows, known):
        m = np.vstack(rows)
        bds = [(x, x) if j in known else (0, None) for j, x in enumerate(v)]
        return m, m @ v, bds

    scenarios = [
        ("only pool levels", [np.zeros((1, 6))], set(), 0.0),
        ("pool derivatives", [MASS], set(), 0.0),
        ("pool derivatives and known losses", [MASS], {3, 4}, 0.0),
        ("pool derivatives and all boundary terms", [MASS], fixed, 0.0),
        ("plus total label only", [MASS, mixed[0]], fixed, 0.0),
        ("plus separate labels, equal fractions", [MASS, equal], fixed, 0.0),
        ("plus separate labels, distinct fractions", [MASS, mixed], fixed, 0.0),
        ("distinct fractions with measurement bands", [MASS, mixed], fixed, 0.01),
        ("similar fractions with same bands", [MASS, close], fixed, 0.01),
        ("both labels, unknown losses and import", [MASS, mixed], set(), 0.0),
        ("independent oxidation and all boundary terms", [MASS, bare[2]], fixed, 0.0),
    ]
    for key, rows, known, tol in scenarios:
        a, b, bounds = setup(rows, known)
        rank = np.linalg.matrix_rank(np.vstack([a, bare[sorted(known)]]))
        for term, (low, high) in ranges(a, b, tol, bounds).items():
            yield {
                "example": key,
                "artificial": True,
                "rank": rank,
                "derivative_error": tol,
                "quantity": term,
                "lower": low,
                "upper": None if np.isinf(high) else max(0.0, high),
                "unbounded": bool(np.isinf(high)),
                "point_identified": bool(np.isclose(low, high, atol=1e-7, rtol=0)),
            }


def witnesses():
    # Exactly the same synthetic H and D trajectories over 0 <= t <= 1.
    base = np.array([4.0, 3.0, 4.0, 1.0, 0.5, 0.0])
    cases = {
        "A": base,
        "B": base + [0, 7, 7, 0, 0, 0],
        "C": base + [6, 0, 0, 6, 0, 0],
        "D": base + [-2, 0, 0, 0, 0, 2],
    }
    rows = []
    for name, v in cases.items():
        if not np.allclose(MASS @ v, MASS @ base) or v.min() < 0:
            raise ValueError("Counterexample mismatch")
        for t in np.linspace(0.0, 1.0, 5):
            h, d = np.array([1.0, 0.5]) + t * (MASS @ v)
            rows.append(
                dict(
                    example=name,
                    artificial=True,
                    t=t,
                    GSH=h,
                    GSSG=d,
                    total=h + 2 * d,
                    **dict(zip(RATES, v, strict=True)),
                )
            )
    return rows


def main():
    if not np.array_equal(TOTAL, [1, 0, 0, -1, -2, 1]):
        raise ValueError("Redox fluxes must cancel")
    table("mathematical_ranges", list(example_rows()))
    table("mathematical_witnesses", witnesses())
    # No qualified human measurements of these rates are embedded in any example.
    report(
        "identification",
        {
            "rates": list(RATES),
            "mass_balance_rows": MASS.tolist(),
            "total_row": TOTAL.tolist(),
            "rank_from_pool_derivatives": np.linalg.matrix_rank(MASS),
            "human_lesion_flux_estimates": None,
            "healthy_tissue_margin": None,
            "ill_conditioning": "The multiplier on labeled D noise grows as 1 / (2 abs(fH - fD)).",
            "numbers_in_mathematical_tables": "Artificial checks only. Never fitted to cells.",
        },
    )
