"""Exploratory cross-lineage ordering. No mapping to lesion models or treatment response."""

import numpy as np
from scipy.stats import rankdata

from .io import require, table
from .pool_data import GROUP


def centered(x):
    x = np.asarray(x, float)
    require(len(x) >= 2 and np.isfinite(x).all(), "Missing rank")
    return (rankdata(x, method="average", axis=0) - (len(x) + 1) / 2) / (len(x) - 1)


def design(z, genes, minimum=5):
    out = {}
    for label, d in z.groupby(GROUP):
        if len(d) < minimum:
            continue
        x = centered(d[list(genes)].to_numpy())
        y = centered(d.GSH)
        c, m = d.GCLC.to_numpy(), d.GCLM.to_numpy()
        i, j = np.where(c[:, None] < c[None, :])
        require(
            len(i) == len(d) * (len(d) - 1) // 2,
            "Reassess orientation of tied GCLC values",
        )
        out[label] = (x, y, i, j, m[i] > m[j])
    return out


def train(cohorts, withheld):
    """No ranks, proteins or outcomes from the held-out group enter the training fit."""
    xs = []
    ys = []
    for label, (x, y, *_) in cohorts.items():
        if label == withheld:
            continue
        xs.append(x / np.sqrt(len(y)))
        ys.append(y / np.sqrt(len(y)))
    coef, _, rank, _ = np.linalg.lstsq(np.vstack(xs), np.concatenate(ys), rcond=None)
    require(rank == 2 and np.isfinite(coef).all(), "Insufficient independent inputs")
    return coef


def evaluate(data, setting):
    require(len(data) > 2, "Insufficient groups")
    rows = []
    for label, (x, y, i, j, split) in data.items():
        w = train(data, label)
        predictions = {
            "lower C": x[:, 0],
            "lower M": x[:, 1],
            "equal ranks": x.sum(axis=1),
            "fitted ranks": x @ w,
        }
        for model, score in predictions.items():
            delta = score[j] - score[i]
            sign = np.where(np.abs(delta) <= 1e-12, 0, np.sign(delta))
            success = 0.5 + 0.5 * sign * np.sign(y[j] - y[i])
            for s, index in [("all", np.ones(len(i), bool)), ("split protein", split)]:
                if not index.any():
                    continue
                rows.append(
                    {
                        "setting": setting,
                        "comparison": s,
                        "lineage": label,
                        "model": model,
                        "lines": len(y),
                        "pairs": int(index.sum()),
                        "score_ties": int((sign[index] == 0).sum()),
                        "outcome_ties": int((y[j[index]] == y[i[index]]).sum()),
                        "fraction": success[index].mean(),
                        "C_coefficient": w[0] if model == "fitted ranks" else np.nan,
                        "M_coefficient": w[1] if model == "fitted ranks" else np.nan,
                    }
                )
    return rows


def summarize(detail):
    rec = []
    for (setting, s), part in detail.groupby(["setting", "comparison"], sort=True):
        ref = part.loc[part.model.eq("lower C")].set_index("lineage").fraction
        for name, d in part.groupby("model", sort=False):
            score = d.set_index("lineage").fraction
            diff = score - ref
            require(diff.notna().all() and len(score) > 1, "Missing comparable groups")
            omit = (score.sum() - score) / (len(score) - 1)
            rec.append(
                {
                    "setting": setting,
                    "comparison": s,
                    "model": name,
                    "lineages": len(d),
                    "pairs": d.pairs.sum(),
                    "score_ties": d.score_ties.sum(),
                    "equal_lineage_fraction": score.mean(),
                    "pair_weighted_fraction": np.average(d.fraction, weights=d.pairs),
                    "lineages_above_half": int((score > 0.5).sum()),
                    "lineages_below_half": int((score < 0.5).sum()),
                    "lineages_better_than_C": int((diff > 1e-12).sum()),
                    "lineages_worse_than_C": int((diff < -1e-12).sum()),
                    "drop_one_evaluation_min": omit.min(),
                    "drop_one_evaluation_max": omit.max(),
                }
            )
    return rec


def match_expectation(common):
    out = []
    for _, d in common.groupby(GROUP):
        if len(d) < 5:
            continue

        def ordered(c, m):
            return (c[:, None] < c[None, :]) & (m[:, None] > m[None, :])

        r = ordered(d.GCLC_RNA.to_numpy(), d.GCLM_RNA.to_numpy())
        p = ordered(d.GCLC.to_numpy(), d.GCLM.to_numpy())
        if r.any():
            out.append([len(d), r.sum(), (r & p).sum(), p.sum()])
    n, a, b, f = np.asarray(out).T
    return [
        {
            "lineages": len(n),
            "rna_pairs": a.sum(),
            "shared_pairs": b.sum(),
            "observed_equal_lineage": np.mean(b / a),
            "random_alignment_equal_lineage": np.mean(f / (n * (n - 1))),
            "observed_pair_weighted": np.average(b / a, weights=a),
            "random_alignment_pair_weighted": np.average(f / (n * (n - 1)), weights=a),
        }
    ]


def analyze(z):
    protein = ["GCLC", "GCLM"]
    rna = ["GCLC_RNA", "GCLM_RNA"]
    common = z.dropna(subset=rna)
    rows = []
    for name, d, fields, min_n in [
        ("protein", z, protein, 5),
        ("protein min 10", z, protein, 10),
        ("protein common", common, protein, 5),
        ("RNA common", common, rna, 5),
    ]:
        rows.extend(evaluate(design(d, fields, min_n), name))
    results = table("pool_folds", rows)
    table("pool_ranks", summarize(results))
    table("pool_random_alignment", match_expectation(common))
