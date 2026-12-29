"""Post hoc tests for missed nonlinear dependence in human model measurements."""

from itertools import product

import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesRegressor

from .io import report, table
from .multilayer import add_proteins
from .scores import CORE
from .validation import GROUP, SEED, cluster_rho, load, oof

CONTEXT = ("SLC7A11", "G6PD", "PGD", "IDH1", "ME1", "GPX4", "AIFM2", "GCH1", "NFE2L2")
POOLS = ("GSH_signal", "GSSG_signal")
FEATURES = {
    "B": ("B",),
    "S+R": ("S", "R"),
    "components": CORE,
    "context": CORE + CONTEXT,
}
POOL_FEATURES = {
    "components": CORE,
    "measured pools": POOLS,
    "components + pools": CORE + POOLS,
}
BLOOD = ("Lymphoid", "Myeloid")
OPTS = {
    "n_estimators": 96,
    "min_samples_leaf": 20,
    "max_features": 1.0,
    "bootstrap": False,
    "random_state": SEED + 952,
    "n_jobs": 1,
}


def tree_oof(z, cols, endpoint):
    """Fit separately for each endpoint, always excluding the full test lineage."""
    if endpoint in cols or not set(cols) <= set(
        CORE + CONTEXT + POOLS + ("B", "S", "R")
    ):
        raise ValueError("Outcome or unapproved feature")
    x = z[list(cols)].to_numpy(float)
    y = z[endpoint].to_numpy(float)
    labs = z[GROUP].to_numpy()
    pred = np.full_like(y, np.nan)
    for key in np.unique(labs):
        test = labs == key
        estimator = ExtraTreesRegressor(**OPTS)
        estimator.fit(x[~test], y[~test])
        pred[test] = estimator.predict(x[test])
    if not np.isfinite(pred).all():
        raise ValueError("Incomplete predictions")
    return pred


def evaluate(lineages, y, pred, base):
    loss = pd.DataFrame(
        {"y": (y - pred) ** 2, "ref": (y - base) ** 2, "n": 1, "lineage": lineages}
    )
    folded = loss.groupby("lineage").sum()
    for label in ("lineages", "lines"):
        scale = folded.n if label == "lineages" else np.ones(len(folded))
        v = folded.y / scale
        b = folded.ref / scale
        score = 1 - v.sum() / b.sum()
        omission = 1 - (v.sum() - v) / (b.sum() - b)
        denom = len(folded) if label == "lineages" else len(loss)
        yield {
            "weight": label,
            "n_lines": len(loss),
            "n_lineages": len(folded),
            "groups_improved": int((v < b).sum()),
            "mse": v.sum() / denom,
            "baseline_mse": b.sum() / denom,
            "one_minus_mse_ratio": score,
            "omit_evaluation_low": omission.min(),
            "omit_evaluation_high": omission.max(),
        }


def test_set(z, endpoints, models, scope, panel):
    all_features = sorted({col for features in models.values() for col in features})
    for y in endpoints:
        q = z.dropna(subset=[y, *all_features])
        if not np.isfinite(q[[y, *all_features]].to_numpy(float)).all():
            raise ValueError("Invalid comparison")
        for name, cols in models.items():
            linear, base = oof(q, list(cols), y)
            tree = tree_oof(q, cols, y)
            for tag, pred in [("linear", linear), ("trees", tree)]:
                for result in evaluate(
                    q[GROUP].to_numpy(), q[y].to_numpy(float), pred, base
                ):
                    yield {
                        "scope": scope,
                        "panel": panel,
                        "features": name,
                        "algorithm": tag,
                        "y": y,
                        **result,
                    }


def main():
    z, _ = load()
    p, _ = add_proteins(z)
    rows = []
    for i, (label, data, prefix) in enumerate(
        [
            ("RNA", z, ""),
            ("RNA non-blood", z[~z[GROUP].isin(BLOOD)], ""),
            ("protein", p, "P_"),
            ("protein non-blood", p[~p[GROUP].isin(BLOOD)], "P_"),
        ]
    ):
        pairs = list(
            product(
                [prefix + s for s in (*CORE, "B_vs_GCLC")],
                ["DR", "DB", "cost_GCLC", "cost_GSS"],
            )
        )
        rows.extend(
            {"subset": label, **r} for r in cluster_rho(data, pairs, SEED + 953 + i)
        )
    table("component_check", rows)
    results = []
    for scope, data in [("all", z), ("non-blood", z[~z[GROUP].isin(BLOOD)])]:
        results.extend(
            test_set(data, ("DB", "DR", "DS", "GSH_signal"), FEATURES, scope, "RNA")
        )
        results.extend(
            test_set(data, ("DB", "DR"), POOL_FEATURES, scope, "pool matched")
        )
    table("nonlinear_check", results)
    report(
        "nonlinear_design",
        {
            "excluded_for_non_blood": list(BLOOD),
            "model_settings": OPTS,
            "RNA": FEATURES,
            "pool_matched": POOL_FEATURES,
            "units": "Aggregate cell-line results only",
            "interpretation": "Omission removes one evaluation group from the score and does not refit.",
        },
    )
