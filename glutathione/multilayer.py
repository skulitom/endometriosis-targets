"""Post hoc protein and small-molecule checks, separate from the tissue analysis."""

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from .io import report, source, table
from .scores import CORE, PRIMARY, WEIGHTS, human_ids, one_to_one, value_matrix
from .validation import GROUP, SEED, cluster_rho, load, predictions

ENDPOINTS = ["DB", "DR", "DS", "GSH_signal", "GSSG_signal", "CTD2", "PRISM"]


def protein_keys():
    prot = human_ids().copy()
    prot["accession"] = prot["SWISS_PROT IDs"].str.split(",")
    return one_to_one(prot.explode("accession"), "Symbol", "accession")


def add_proteins(z):
    keys = protein_keys().loc[list(CORE)]
    f = pd.read_csv(
        source("gygi.csv"), index_col=0, usecols=["Unnamed: 0", *keys.to_list()]
    )
    if (
        not f.index.is_unique
        or not f.index.str.fullmatch("ACH-[0-9]+").all()
        or not np.isfinite(f.values).all()
        or not f.columns.is_unique
    ):
        raise ValueError("Incomplete or ambiguous protein matrix")
    m = f[keys.to_list()].copy()
    m.columns = ["P_" + s for s in CORE]
    m[["P_" + s for s in WEIGHTS]] = value_matrix(m.to_numpy())
    merged = z.join(m, how="inner", validate="one_to_one")
    meta = {
        "protein_ids": keys.to_dict(),
        "n_proteome": len(f),
        "n_complete": len(merged),
        "lineages": merged[GROUP].nunique(),
        "zero_values_by_protein": f.eq(0).sum().to_dict(),
        "matched_pools": merged.GSH_signal.notna().sum(),
        "matched_CTD2": merged.CTD2.notna().sum(),
        "matched_PRISM": merged.PRISM.notna().sum(),
    }
    return merged, meta


def train_rank(x, train):
    """Apply each training empirical CDF to both sets, with half scores for ties."""
    r = []
    for v in np.asarray(x, float).T:
        s = np.sort(v[train])
        r.append(
            (np.searchsorted(s, v, "left") + np.searchsorted(s, v, "right"))
            / (2 * len(s))
        )
    return np.stack(r, axis=1)


def ranked_prediction(z, endpoint):
    d = z.dropna(subset=[endpoint])
    y = d[endpoint].to_numpy(float)
    g = d[GROUP].to_numpy()
    p = d[["P_" + s for s in CORE]].to_numpy()
    k = d[["S", "R"]].to_numpy()
    base = np.zeros_like(y)
    fit = {
        s: np.zeros_like(y)
        for s in ["rankP_B", "rankP_S+rankP_R", "S+R+rankP_S+rankP_R"]
    }
    for lin in np.unique(g):
        train = g != lin
        a = value_matrix(train_rank(p, train))
        base[~train] = y[train].mean()
        for model, features in zip(
            fit, [a[:, [2]], a[:, :2], np.column_stack([k, a[:, :2]])], strict=True
        ):
            x = np.column_stack([np.ones(len(features)), features])
            coef = np.linalg.lstsq(x[train], y[train], rcond=None)[0]
            fit[model][~train] = x[~train] @ coef
    out = []
    for model, v in fit.items():
        frame = pd.DataFrame(
            {"model": (y - v) ** 2, "baseline": (y - base) ** 2, GROUP: g}
        )
        scores = frame.groupby(GROUP)[["model", "baseline"]].mean()
        for w, df in [("lines", frame), ("lineages", scores)]:
            mse = df.model.mean()
            ref = df.baseline.mean()
            out.append(
                {
                    "x": model,
                    "y": endpoint,
                    "weight": w,
                    "n_lines": len(d),
                    "n_lineages": len(scores),
                    "n_groups_better": (scores.model < scores.baseline).sum(),
                    "mse": mse,
                    "baseline_mse": ref,
                    "one_minus_mse_ratio": 1 - mse / ref,
                }
            )
    return out


def metabolite_background(z):
    """Rank all 225 metabolite readouts in the same held-out groups. Do not fit on test data."""
    m = (
        pd.read_csv(source("ccle2019.csv"))
        .dropna(subset=["DepMap_ID"])
        .set_index("DepMap_ID")
        .drop(columns="CCLE_ID")
    )
    d = z.loc[z.index.intersection(m.index)]
    y = m.loc[d.index].to_numpy(float)
    if not np.isfinite(y).all() or not np.allclose(
        y[:, m.columns.get_loc("glutathione reduced")], d.GSH_signal
    ):
        raise ValueError("Metabolite join mismatch")
    group = d[GROUP].to_numpy()
    rows = []
    for features in [["S", "R"], ["S"], ["R"], ["common"], ["B"]]:
        x = np.column_stack([np.ones(len(d)), d[features]])
        pred = np.zeros_like(y)
        baseline = np.zeros_like(y)
        for lab in np.unique(group):
            training = group != lab
            coef = np.linalg.lstsq(x[training], y[training], rcond=None)[0]
            pred[~training] = x[~training] @ coef
            baseline[~training] = y[training].mean(axis=0)
        loss = (y - pred) ** 2
        ref = (y - baseline) ** 2
        ng = len(np.unique(group))
        wts = np.array([1 / np.count_nonzero(group == l) for l in group])
        for label, w in [("lines", np.ones(len(d))), ("lineages", wts)]:
            skill = 1 - (w @ loss) / (w @ ref)
            ranks = rankdata(-skill, method="min")
            for target in ["glutathione reduced", "glutathione oxidized"]:
                j = m.columns.get_loc(target)
                rows.append(
                    {
                        "x": "+".join(features),
                        "target": target,
                        "weight": label,
                        "n": len(d),
                        "n_lineages": ng,
                        "one_minus_mse_ratio": skill[j],
                        "rank_best_first": int(ranks[j]),
                        "n_metabolites": len(skill),
                        "median_skill_all": np.median(skill),
                        "p90_skill_all": np.quantile(skill, 0.9),
                    }
                )
    return rows


def main():
    z, _ = load()
    z["common"] = (z.S + z.R) / 2
    m, meta = add_proteins(z)
    report("protein_check", meta)
    scores = []
    for y in ENDPOINTS:
        scores.extend(
            predictions(
                m,
                y,
                models=[
                    ("B",),
                    ("S", "R"),
                    ("P_B",),
                    ("P_S",),
                    ("P_R",),
                    ("P_S", "P_R"),
                    ("S", "R", "P_S", "P_R"),
                ],
            )
        )
        scores.extend(ranked_prediction(m, y))
    table("protein_prediction", scores)
    table("metabolite_background", metabolite_background(z))
    corr = []
    checks = [
        (
            "protein and RNA",
            m,
            [(s, "P_" + s) for s in [*CORE, *PRIMARY]]
            + [("P_" + s, y) for s in PRIMARY for y in ["DB", "DS", "DR"]]
            + [("B", "DB"), ("P_GCLC", "DB")],
        ),
        (
            "gene cost comparison",
            z,
            [
                ("cost_GCLC", k)
                for k in ["cost_GSS", "DR", "cost_EIF3A", "cost_PCNA", "cost_GCLM"]
            ]
            + [("cost_GSS", k) for k in ["DR", "cost_EIF3A", "cost_PCNA", "cost_GCLM"]]
            + [("DR", "cost_EIF3A"), ("DR", "cost_PCNA"), ("DS", "DR")],
        ),
    ]
    for y in ["GSH_signal", "GSSG_signal", "CTD2", "PRISM"]:
        checks.append(
            (
                "protein matched",
                m.dropna(subset=[y]),
                [
                    (s, y)
                    for s in [
                        "B",
                        "S",
                        "R",
                        "P_B",
                        "P_S",
                        "P_R",
                        "GCLC",
                        "P_GCLC",
                        "GSS",
                        "P_GSS",
                    ]
                ],
            )
        )
        if y in ["CTD2", "PRISM"]:
            checks.append(
                (
                    "pool matched",
                    z.dropna(subset=[y, "GSH_signal", "GSSG_signal"]),
                    [(s, y) for s in ["GSH_signal", "GSSG_signal", "B", "S", "R"]],
                )
            )
    for i, (name, d, pairs) in enumerate(checks):
        corr.extend(
            {"subset": name, **row} for row in cluster_rho(d, pairs, SEED + 70 + i)
        )
    table("protein_correlations", corr)
    # Check the protein join and one RNA–protein coefficient independently.
    vals = pd.read_csv(
        source("ccle2019.csv"), usecols=["DepMap_ID", "glutathione reduced"]
    ).dropna()
    if not np.isclose(
        spearmanr(m.S, m.P_S).statistic,
        next(r["spearman"] for r in corr if r["x"] == "S" and r["y"] == "P_S"),
    ) or len(vals) < len(m):
        raise ValueError("Unexpected overlap")
