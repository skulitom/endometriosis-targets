"""Falsification checks in existing human cancer model data. No tissue extrapolation."""

from __future__ import annotations

from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from .io import expect, report, source, table
from .scores import CORE, PRIMARY, WEIGHTS, value_matrix

GROUP = "OncotreeLineage"
SEED = 29122026
BOOT = 3000
SHUFFLES = 19999
ENDS = [
    "DS",
    "DR",
    "DB",
    "DB_with_GCLM",
    "cost_GCLC",
    "cost_GSS",
    "cost_GCLM",
    "cost_EIF3A",
    "cost_PCNA",
    "cost_GPX4",
    "GSH_signal",
    "GSSG_signal",
    "CTD2",
    "PRISM",
]


def load():
    expect(
        "unified_architecture_validation.py",
        "DepMap_Public_26Q1",
        "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
        "CRISPRGeneEffect.csv",
        "dep = -effect[value_cols]",
    )
    expect("summarize_ferroptosis_response.py", "lower median AUC", "PRISM", "CTD2")
    a = pd.read_csv(source("defense_liability_model_coordinates.csv")).set_index(
        "ModelID"
    )
    if not (a.index.is_unique and a.index.str.fullmatch("ACH-[0-9]+").all()):
        raise ValueError("Check model keys")
    for gene in CORE:
        if not np.allclose(-a[gene + "_effect"], a[gene + "_dependency_strength"]):
            raise ValueError("Ambiguous direction of fitness cost")
    x = list(CORE)
    y = [g + "_effect" for g in x]
    z = a.dropna(subset=[GROUP] + x + y).copy()
    if not (
        np.isfinite(z[x + y]).all(axis=None)
        and z[x].min().min() >= 0
        and z[x].max().max() < 30
    ):
        raise ValueError("Check source log scale")
    z[list(WEIGHTS)] = value_matrix(z[x].to_numpy())
    z[["D" + s for s in WEIGHTS]] = value_matrix(-z[y].to_numpy())
    for g in [*x, "EIF3A", "PCNA", "GPX4"]:
        z["cost_" + g] = -z[g + "_effect"]
    if not np.allclose(z.DR, z.cost_GSR):
        raise ValueError("Gene order mismatch")
    m = pd.read_csv(
        source("ccle2019.csv"),
        usecols=["DepMap_ID", "glutathione reduced", "glutathione oxidized"],
    )
    m = m.rename(
        columns={
            "glutathione reduced": "GSH_signal",
            "glutathione oxidized": "GSSG_signal",
        }
    )
    matched = m.dropna(subset=["DepMap_ID"]).set_index("DepMap_ID")
    if (
        not matched.index.is_unique
        or not matched.index.str.fullmatch(r"ACH-[0-9]+").all()
    ):
        raise ValueError("No unambiguous ID join")
    z = z.join(matched, validate="one_to_one")
    d = pd.read_csv(source("ferroptosis_response_long.csv"))
    d = d.loc[(d.drug == "ERASTIN") & (d.metric == "AUC")]
    if (
        d.duplicated(["dataset", "ModelID"]).any()
        or not d.value.between(0, 1).all()
        or set(d.CompoundID) != {"DPC-002562"}
        or set(d.dataset) != {"CTD2", "PRISM"}
    ):
        raise ValueError("Unexpected drug summary")
    j = z[[GROUP]].join(d.set_index("ModelID")[[GROUP]], how="inner", rsuffix="_drug")
    if not j[GROUP].equals(j[GROUP + "_drug"]):
        raise ValueError("Check cross-screen labels")
    z = z.join(
        -d.pivot(index="ModelID", columns="dataset", values="value"),
        validate="one_to_one",
    )
    meta = {
        "coordinates": len(a),
        "complete": len(z),
        "lineages": z[GROUP].nunique(),
        "missing_RNA": a[x].isna().any(axis=1).sum(),
        "missing_effect": a[y].isna().any(axis=1).sum(),
        "missing_group": a[GROUP].isna().sum(),
        "min_reported_log_RNA": z[x].min().min(),
        "max_reported_log_RNA": z[x].max().max(),
        "n_CCLE": len(m),
        "CCLE_with_key": len(matched),
        "CCLE_matched_coordinates": len(matched.index.intersection(a.index)),
        "CCLE_complete": z[["GSH_signal", "GSSG_signal"]].dropna().shape[0],
        "CTD2_all": (d.dataset == "CTD2").sum(),
        "PRISM_all": (d.dataset == "PRISM").sum(),
        "both_complete_screens": z[["CTD2", "PRISM"]].dropna().shape[0],
        "bootstrap_draws": BOOT,
        "permutations": SHUFFLES,
        "seed": SEED,
    }
    return z, meta


def wranks(x, w):
    """Equivalent to reranking each row after replicating each observation w times."""
    x = np.asarray(x, float)
    if (
        w.ndim != 2
        or w.shape[1] != len(x)
        or not np.isfinite(x).all()
        or (w < 0).any()
        or not np.isfinite(w).all()
    ):
        raise ValueError("Invalid rank data")
    order = np.argsort(x, kind="stable")
    starts = np.r_[0, 1 + np.flatnonzero(np.diff(x[order]))]
    v = np.add.reduceat(w[:, order], starts, axis=1)
    groups = np.empty_like(order)
    groups[order] = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, len(x)]))
    return (np.cumsum(v, axis=1) - 0.5 * v - 0.5 * v.sum(axis=1, keepdims=True))[
        :, groups
    ]


def wcorr(u, v, w):
    def dot(x, y):
        return np.einsum("ij,ij,ij->i", w, x, y)

    den = np.sqrt(dot(u, u) * dot(v, v))
    return np.divide(dot(u, v), den, out=np.full(len(w), np.nan), where=den > 0)


def cluster_rho(z, pairs, seed):
    """Resample whole lineage clusters. Rerank ties within each bootstrap sample."""
    features = sorted({x for pair in pairs for x in pair})
    labels, inv = np.unique(z[GROUP], return_inverse=True)
    n = len(labels)
    if n < 3 or not np.isfinite(z[features].values).all():
        raise ValueError("Insufficient model data")
    draws = np.random.default_rng(seed).multinomial(n, np.full(n, 1 / n), size=BOOT)
    draws = np.vstack([np.ones(n, dtype=int), draws])
    vals = []
    for i in range(0, len(draws), 100):
        w = draws[i : i + 100, inv].astype(float)
        ranks = {key: wranks(z[key], w) for key in features}
        vals.append([wcorr(ranks[a], ranks[b], w) for a, b in pairs])
    r = np.concatenate(vals, axis=1)
    out = []
    for k, (a, b) in enumerate(pairs):
        estimate = r[k, 0]
        boot = r[k, 1:]
        if not np.isclose(estimate, spearmanr(z[a], z[b]).statistic, atol=1e-10):
            raise ValueError("Re-ranking failed")
        lo, hi = np.nanquantile(boot, [0.025, 0.975])
        out.append(
            {
                "x": a,
                "y": b,
                "n_lines": len(z),
                "n_lineages": n,
                "spearman": estimate,
                "cluster_low": lo,
                "cluster_high": hi,
                "valid_draws": np.isfinite(boot).sum(),
            }
        )
    return out


def within_groups(z, pairs, seed):
    """Lineage correlations and within-group association. No pooling of unmatched groups."""
    subgroups = [(k, g) for k, g in z.groupby(GROUP) if len(g) >= 10]
    by_group = []
    results = []
    for a, b in pairs:
        values = []
        agg = []
        for key, g in subgroups:
            u = rankdata(g[a])
            v = rankdata(g[b])
            if u.std() == 0 or v.std() == 0:
                continue
            u = (u - u.mean()) / u.std()
            v = (v - v.mean()) / v.std()
            r = (u @ v) / len(u)
            by_group.append({"x": a, "y": b, "lineage": key, "n": len(g), "rho": r})
            values.append(r)
            agg.append((u, v))
        n = sum(len(u) for u, v in agg)
        rho = sum(u @ v for u, v in agg) / n
        p = None
        if a == "B" and b == "DB":
            gen = np.random.default_rng(seed)
            null = np.zeros(SHUFFLES)
            for u, v in agg:
                # Permuting one rank vector retains both marginal distributions in this lineage.
                null += gen.permuted(np.broadcast_to(v, (SHUFFLES, len(v))), axis=1) @ u
            p = (1 + int((np.abs(null / n) >= abs(rho) - 1e-12).sum())) / (SHUFFLES + 1)
        results.append(
            {
                "x": a,
                "y": b,
                "n_lineages": len(agg),
                "n_lines": n,
                "positive": sum(q > 0 for q in values),
                "negative": sum(q < 0 for q in values),
                "median_lineage_rho": np.median(values),
                "equal_lineage_rho": np.mean(values),
                "size_weighted_rho": rho,
                "permutation_p": p,
            }
        )
    return by_group, results


def oof(z, xcols, outcome):
    """A line's whole tissue lineage is withheld from all fitting and centering."""
    x = z[xcols].to_numpy(float)
    y = z[outcome].to_numpy(float)
    group = z[GROUP].to_numpy()
    pred, base = np.full_like(y, np.nan), np.full_like(y, np.nan)
    for k in np.unique(group):
        mask = group != k
        center = x[mask].mean(axis=0)
        sd = x[mask].std(axis=0)
        if (sd <= 0).any():
            raise ValueError("No training variation")
        design = np.column_stack([np.ones(len(y)), (x - center) / sd])
        coef = np.linalg.lstsq(design[mask], y[mask], rcond=None)[0]
        pred[~mask] = design[~mask] @ coef
        base[~mask] = y[mask].mean()
    if not np.isfinite([base, pred]).all():
        raise ValueError("Incomplete splits")
    return pred, base


def predictions(z, endpoint, models=(("B",), ("S", "R"))):
    rows = []
    q = z.dropna(subset=[endpoint])
    for x in models:
        fit, base = oof(q, list(x), endpoint)
        y = q[endpoint].to_numpy()
        losses = pd.DataFrame(
            {
                "model": (y - fit) ** 2,
                "baseline": (y - base) ** 2,
                GROUP: q[GROUP].to_numpy(),
            }
        )
        groups = losses.groupby(GROUP)[["model", "baseline"]].mean()
        for aggregation, frame in [("lines", losses), ("lineages", groups)]:
            mse = frame.model.mean()
            ref = frame.baseline.mean()
            rows.append(
                {
                    "x": "+".join(x),
                    "y": endpoint,
                    "weight": aggregation,
                    "n_lines": len(q),
                    "n_lineages": len(groups),
                    "n_groups_better": (groups.model < groups.baseline).sum(),
                    "mse": mse,
                    "baseline_mse": ref,
                    "one_minus_mse_ratio": 1 - mse / ref,
                }
            )
    return rows


def main():
    z, meta = load()
    report("model_check", meta)
    main_pairs = list(product(PRIMARY, ENDS[:10])) + [
        ("B_with_GCLM", "DB_with_GCLM"),
        ("B_with_GCLM", "DB"),
        ("B", "DB_with_GCLM"),
    ]
    pooled, within, grp, metrics = [], [], [], []
    for i, (subset, pairs, data) in enumerate(
        [
            ("observed fitness", main_pairs, z),
            (
                "non-blood",
                [(s, "D" + s) for s in PRIMARY],
                z[~z[GROUP].isin(["Myeloid", "Lymphoid"])],
            ),
            (
                "CCLE",
                list(product([*PRIMARY, "DS", "DR", "DB"], ENDS[10:12]))
                + [("GSH_signal", "GSSG_signal")],
                z.dropna(subset=ENDS[10:12]),
            ),
            (
                "CTD2",
                list(product([*PRIMARY, "DB"], ["CTD2"])),
                z.dropna(subset=["CTD2"]),
            ),
            (
                "PRISM",
                list(product([*PRIMARY, "DB"], ["PRISM"])),
                z.dropna(subset=["PRISM"]),
            ),
            (
                "paired screens",
                list(product(PRIMARY, ["CTD2", "PRISM"])) + [("CTD2", "PRISM")],
                z.dropna(subset=["CTD2", "PRISM"]),
            ),
        ]
    ):
        pooled.extend(
            {"subset": subset, **r} for r in cluster_rho(data, pairs, SEED + i)
        )
        if subset not in ["non-blood", "paired screens"]:
            raw, total = within_groups(data, pairs, SEED + 7 + i)
            within.extend({"subset": subset, **r} for r in total)
            grp.extend({"subset": subset, **r} for r in raw)
    for outcome in ["DB", "DS", "DR", *ENDS[10:]]:
        metrics.extend(predictions(z, outcome))
    omitted = []
    for label in sorted(z[GROUP].unique()):
        a = z[z[GROUP] != label]
        omitted.append(
            {"omitted": label, "n": len(a), "rho_B_DB": spearmanr(a.B, a.DB).statistic}
        )
    table("model_correlations", pooled)
    table("model_within_lineage", within)
    table("model_lineages", grp)
    table("model_omissions", omitted)
    table("model_prediction", metrics)
