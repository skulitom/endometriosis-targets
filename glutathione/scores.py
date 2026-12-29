"""Separate expression summaries. These are not estimates of biochemical rates."""

from functools import lru_cache

import numpy as np
import pandas as pd

from .io import source

CORE = ("GCLC", "GSS", "GSR", "GCLM")
GENES = CORE + (
    "SLC7A11",
    "SLC3A2",
    "CBS",
    "CTH",
    "G6PD",
    "PGD",
    "IDH1",
    "ME1",
    "GPX4",
    "AIFM2",
    "GCH1",
    "DHODH",
)
WEIGHTS = {
    "S": [0.5, 0.5, 0, 0],
    "R": [0, 0, 1, 0],
    "B": [-0.5, -0.5, 1, 0],
    "S_with_GCLM": [1 / 3, 1 / 3, 0, 1 / 3],
    "B_with_GCLM": [-1 / 3, -1 / 3, 1, -1 / 3],
    "B_vs_GCLC": [-1, 0, 1, 0],
    "B_vs_GSS": [0, -1, 1, 0],
    "B_vs_GCLM": [0, 0, 1, -1],
}
MATRIX = np.array(list(WEIGHTS.values()), dtype=float)
PRIMARY = ("S", "R", "B")


def value_matrix(x):
    """Last axis must be GCLC, GSS, GSR and GCLM in order."""
    x = np.asarray(x, float)
    if x.shape[-1] != len(CORE) or not np.isfinite(x).all():
        raise ValueError("A complete four-gene panel is needed")
    return x @ MATRIX.T


def summary(mapping):
    """All convex weights give B within the interval of the single-component contrasts."""
    d = {g: float(mapping[g]) for g in CORE}
    d.update(zip(WEIGHTS, value_matrix(list(d.values())), strict=True))
    for n, names in [("two", ("GCLC", "GSS")), ("three", ("GCLC", "GSS", "GCLM"))]:
        v = [d["B_vs_" + g] for g in names]
        d[f"B_{n}_min"], d[f"B_{n}_max"] = min(v), max(v)
        d[f"sign_{n}"] = (
            "positive" if min(v) > 0 else "negative" if max(v) < 0 else "varies or zero"
        )
    d.update({f"ratio_{s}": 2.0 ** d[s] for s in PRIMARY})
    return d


def se_span(w, errors):
    """Attainable SD limits over PSD covariances with the specified marginal SDs."""
    v = np.abs(np.asarray(w, float)) * np.asarray(errors, float)
    if not np.isfinite(v).all() or (np.asarray(errors) < 0).any():
        raise ValueError("Marginal uncertainties must be finite and nonnegative")
    return max(0.0, 2 * v.max() - v.sum()), v.sum()


def one_to_one(m, a, b):
    z = m[[a, b]].replace("", np.nan).dropna().drop_duplicates()
    z = z[~z[a].duplicated(keep=False) & ~z[b].duplicated(keep=False)]
    return z.set_index(a)[b]


@lru_cache(maxsize=1)
def human_ids():
    a = pd.read_csv(
        source("HOM_MouseHumanSequence.rpt"), sep="\t", dtype=str, keep_default_na=False
    )
    return a.loc[
        a["NCBI Taxon ID"] == "9606", ["Symbol", "EntrezGene ID", "SWISS_PROT IDs"]
    ].drop_duplicates()


def median_ratios(x):
    a = np.asarray(x, dtype=float)
    if a.ndim != 2 or not np.isfinite(a).all() or a.min() < 0:
        raise ValueError("Bad count matrix")
    positive = a[(a > 0).all(axis=1)]
    if not len(positive):
        raise ValueError("No genes shared by all groups")
    return np.median(
        positive / np.exp(np.log(positive).mean(axis=1, keepdims=True)), axis=0
    )


def holm(p):
    """Holm family-wise adjustment, preserving input order."""
    p = np.asarray(p, float)
    if p.ndim != 1 or not np.isfinite(p).all() or p.min() < 0 or p.max() > 1:
        raise ValueError("Check probabilities")
    order = np.argsort(p)
    out = np.empty_like(p)
    out[order] = np.minimum(
        1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1))
    )
    return out
