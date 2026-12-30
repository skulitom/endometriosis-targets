"""Compare two-compartment RNA changes with the same reference-matched genes."""

from itertools import product

import numpy as np
import pandas as pd

from .contrasts import CORE
from .io import require, table

AXES = {
    "reference": ["mean_expression", "fraction"],
    "reference quotient": ["per_detection", "fraction"],
    "also detection change": ["mean_expression", "fraction", "detection_ratio"],
}
COMPARISONS = [
    ("EcP", "Ctrl"),
    ("EcP", "EuE"),
    ("EcP", "EcPA"),
    ("EcO", "Ctrl"),
    ("EcO", "EuE"),
    ("EcO", "EcPA"),
    ("EuE", "Ctrl"),
    ("EcPA", "Ctrl"),
]


def select_pairs(z, gene, columns):
    values = z[columns]
    positive = values[(values > 0).all(axis=1)]
    require(
        gene in positive.index
        and positive.index.is_unique
        and np.isfinite(positive).all(axis=None),
        "Incomplete matching features",
    )
    bg = positive.drop(index=CORE, errors="ignore")
    dist = np.abs(np.log2(bg.to_numpy() / positive.loc[gene].to_numpy())).max(axis=1)
    for setting, width in [
        ("window", 0.10),
        ("window", 0.25),
        ("window", 0.5),
        ("nearest", 50),
        ("nearest", 200),
        ("nearest", 500),
    ]:
        if setting == "nearest":
            if len(dist) < width:
                continue
            radius = float(np.partition(dist, width - 1)[width - 1])
        else:
            radius = width
        hits = bg.index[dist <= radius]
        yield (
            {
                "selection": setting,
                "width": width,
                "max_log2_distance": radius,
                "reference_matches": len(hits),
            },
            hits,
        )


def frontier(a):
    """Flag points with no other point strictly smaller on both coordinates."""
    a = np.asarray(a, dtype=float)
    require(
        a.ndim == 2 and a.shape[1] == 2 and len(a) > 0 and np.isfinite(a).all(),
        "Check bivariate points",
    )
    sort = np.argsort(a[:, 0], kind="stable")
    x, y = a[sort].T
    prior = np.r_[np.inf, np.minimum.accumulate(y)[:-1]]
    starts = np.searchsorted(x, x, side="left")
    f = np.empty(len(a), dtype=bool)
    f[sort] = y <= prior[starts]
    return f


def changes(z, expected):
    d = z.dropna()
    below = d.lt(expected, axis=1)
    n = len(d)
    flags = frontier(np.vstack([d.to_numpy(), expected.to_numpy()]))
    require(flags[-1] == (not below.all(axis=1).any()), "Unexpected bivariate rank")
    return {
        "points_including_target": len(flags),
        "points_without_any_strictly_lower_in_both": int(flags.sum()),
        "available": n,
        "below_stroma": int(below.iloc[:, 0].sum()),
        "below_epithelium": int(below.iloc[:, 1].sum()),
        "below_both": int(below.all(axis=1).sum()),
        "below_exactly_one": int(below.sum(axis=1).eq(1).sum()),
        "below_neither": int((~below.any(axis=1)).sum()),
        "ties_either": int(d.eq(expected, axis=1).any(axis=1).sum()),
        "percent_below_both": 100 * below.all(axis=1).mean() if n else None,
    }


def analyze(data, classes, decompose):
    require(classes == ["Stromal", "Epithelial"], "Check cell column order")
    context = []
    common = []
    for test, ref in COMPARISONS:
        obs = {}
        values = {}
        for cell in classes:
            x = data[test, cell]
            y = data[ref, cell]
            d = decompose(x, y)
            values[cell] = d.per_detection_ratio
            obs[cell] = y[["mean_expression", "fraction", "per_detection"]].assign(
                detection_ratio=d.detection_ratio
            )
            for g in CORE:
                case = x.loc[g]
                ctrl = y.loc[g]
                context.append(
                    {
                        "test": test,
                        "reference": ref,
                        "class": cell,
                        "gene": g,
                        "test_cells": int(case.cells),
                        "reference_cells": int(ctrl.cells),
                        "test_mean": case.mean_expression,
                        "reference_mean": ctrl.mean_expression,
                        "test_detected_fraction": case.fraction,
                        "reference_detected_fraction": ctrl.fraction,
                        "test_signal_per_detection": case.per_detection,
                        "reference_signal_per_detection": ctrl.per_detection,
                        **d.loc[g].to_dict(),
                    }
                )
        ratios = pd.DataFrame(values)
        z = pd.concat(obs, axis=1)
        for gene, (scheme, axes) in product(CORE, AXES.items()):
            features = list(product(classes, axes))
            for tag, hit in select_pairs(z, gene, features):
                common.append(
                    {
                        "test": test,
                        "reference": ref,
                        "gene": gene,
                        "matching": scheme,
                        **tag,
                        **changes(ratios.loc[hit], ratios.loc[gene]),
                    }
                )
    summaries = []
    for (t, cell), d in data.items():
        summaries.append(
            {
                "tissue": t,
                "class": cell,
                "available_genes": len(d),
                "at_least_one_detection": int((d.positive > 0).sum()),
                "cells": int(d.cells.iloc[0]),
                "mean_genes_detected_per_profile": d.fraction.sum(),
                "mean_summed_signal": d.mean_expression.sum(),
            }
        )
    rows = pd.DataFrame(context)
    # Re-express each affected-site ratio using two other reported contrasts.
    for k in ["mean_ratio", "detection_ratio", "per_detection_ratio"]:
        v = rows.pivot(index=["class", "gene"], columns=["test", "reference"], values=k)
        for site, other in product(["EcP", "EcO"], ["EuE", "EcPA"]):
            require(
                np.allclose(
                    v[site, "Ctrl"],
                    v[site, other] * v[other, "Ctrl"],
                    rtol=1e-10,
                    atol=1e-12,
                ),
                "Reference identity failure",
            )
    table("donor_site", context)
    table("donor_common", common)
    table("donor_complexity", summaries)
