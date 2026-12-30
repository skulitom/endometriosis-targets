"""Independent optimization checks. Run after donor_check with the cache present.

The integer solutions are compatible allocations, never measured observations.
They are checked in memory and not saved.
"""

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

from .donor_check import audit_counts, choose, measurements, verify
from .io import OUT, require
from .mixing import read


def feasible(x, y, shared, kx, ky):
    order_x = sorted(x)
    order_y = sorted(y)
    n, m = len(x), len(y)
    top = np.array([x[i] for i in order_x] + [y[i] for i in order_y], dtype=np.int64)
    eq = np.zeros((2, n + m), dtype=np.int64)
    eq[0, :n] = 1
    eq[1, n:] = 1
    limit = np.array([kx, ky], dtype=np.int64)
    diff = np.zeros((len(shared), n + m), dtype=np.int64)
    for j, i in enumerate(sorted(shared)):
        diff[j, order_x.index(i)] = y[i]
        diff[j, n + order_y.index(i)] = -x[i]
    result = milp(
        np.zeros(n + m),
        integrality=np.ones(n + m),
        bounds=Bounds(np.zeros(n + m), top),
        constraints=[
            LinearConstraint(eq, limit, limit),
            LinearConstraint(diff, -np.inf, -1),
        ],
        options={"presolve": True},
    )
    if result.status == 2:
        return False
    require(result.success, "Independent integer check indeterminate")
    a = np.rint(result.x).astype(np.int64)
    require(
        (a >= 0).all()
        and (a <= top).all()
        and np.array_equal(eq @ a, limit)
        and (diff @ a < 0).all(),
        "Integer feasibility check failed",
    )
    return True


def linear_threshold(a, b, x, y):
    """Use a joint linear program for the smallest allowance under equal means."""
    n, m = len(a), len(b)
    size = n + m
    cost = np.zeros(size + 1)
    cost[-1] = 1
    lhs = np.zeros((3, size + 1))
    lhs[0, :n] = a
    lhs[1, n:-1] = b
    lhs[2, :n] = 1 / n
    lhs[2, n:-1] = -1 / m
    rhs = np.array([sum(a) * x, sum(b) * y, 0])
    nominal = np.array([x] * n + [y] * m)
    # -h mu <= donor mean - mu <= h mu
    mat = np.column_stack(
        (np.vstack((np.eye(size), -np.eye(size))), -np.tile(nominal, 2))
    )
    vec = np.r_[nominal, -nominal]
    res = linprog(
        cost, A_ub=mat, b_ub=vec, A_eq=lhs, b_eq=rhs, bounds=(0, None), method="highs"
    )
    if res.status == 2:
        return None
    require(
        res.success
        and np.max(abs(lhs @ res.x - rhs)) < 1e-6
        and np.max(mat @ res.x - vec) < 1e-6,
        "Threshold verification failed",
    )
    return float(res.fun)


def main():
    verify(False)
    d = read()
    caps, _ = audit_counts(d)
    z = measurements(d)
    paired = pd.read_csv(OUT / "donor_pair_directions.tsv", sep="\t").rename(
        columns={"class": "cls"}
    )
    for r in paired.itertuples():
        a, b = caps[r.lesion, r.cls], caps[r.reference, r.cls]
        ids, ids2 = choose(
            caps, r.lesion, r.reference, r.cls, r.minimum_cells, r.selection
        )
        require(
            ids == ids2 and len(ids) == r.lesion_codes == r.reference_codes,
            "Paired subset",
        )
        x, y = [
            z[site, r.cls].at[r.gene, "positive"] for site in [r.lesion, r.reference]
        ]
        require(
            feasible(a, b, ids, x, y) == r.all_strictly_lower_possible
            and feasible(b, a, ids, y, x) == r.all_strictly_higher_possible,
            "Dynamic program and integer allocation disagree",
        )
    effects = pd.read_csv(OUT / "donor_heterogeneity.tsv", sep="\t").rename(
        columns={"class": "cls"}
    )
    worst = 0.0
    for r in effects.itertuples():
        a, b = [list(caps[site, r.cls].values()) for site in [r.lesion, r.reference]]
        x, y = [
            z[site, r.cls].at[r.gene, "mean_expression"]
            for site in [r.lesion, r.reference]
        ]
        h = linear_threshold(a, b, x, y)
        if h is None:
            require(
                np.isnan(r.allowance_at_first_overlap), "LP indicates infeasibility"
            )
        else:
            err = abs(r.allowance_at_first_overlap - h)
            require(err < 1e-7, "Bisection and LP disagree")
            worst = max(err, worst)
    print(
        f"Verified {2 * len(paired)} proposed directions and {len(effects)} mean thresholds. Maximum absolute difference from the saved thresholds {worst:.3g}."
    )


if __name__ == "__main__":
    main()
