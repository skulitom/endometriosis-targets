"""Decompose observed RNA differences within the pooled GSE179640 export."""

from __future__ import annotations

from zipfile import ZipFile

import numpy as np
import pandas as pd

from glutathione.io import source as reused

from .contrasts import CORE, SUBS
from .io import require, table
from .lesions import data

KNOWN = ["Epithelial", "Stromal", "Endothelial", "Lymphocytes", "Myeloid"]
GROUPS = {"all six classes": KNOWN + ["Unassigned"], "glands and stroma": KNOWN[:2]}
SITES = ["Ctrl", "EuE", "EcP", "EcO", "EcPA"]
METRICS = ["mean_expression", "detection"]


def read():
    with (
        ZipFile(reused("GeneExplorer.zip")) as z,
        z.open("GeneExplorer/GeneExplorer_all_genes.csv") as f,
    ):
        d = pd.read_csv(f, keep_default_na=False)
    d["detection"] = d.percent_expressed / 100
    keys = ["cell_type", "tissue"]
    require(
        d.shape[0] == 831660
        and set(d.cell_type) == set(GROUPS["all six classes"])
        and set(d.tissue) == set(SITES)
        and not d.duplicated(keys + ["gene"]).any()
        and d.groupby(keys).cells.nunique().eq(1).all()
        and (d.cells > 0).all()
        and d.detection.between(0, 1).all()
        and (d.mean_expression >= 0).all()
        and np.isfinite(d.mean_expression).all(),
        "Check cell classes and coverage",
    )
    k = d.cells * d.detection
    require(
        np.allclose(k, k.round(), rtol=0, atol=1e-6), "Unexpected detection precision"
    )
    return d


def split(v0, v1, n0, n1):
    """Symmetric decomposition. Components are additive in observed units."""
    x, y, a, b = (np.asarray(s, float) for s in (v0, v1, n0, n1))
    require(
        x.ndim == 1
        and x.shape == y.shape == a.shape == b.shape
        and len(x) > 0
        and np.isfinite([x, y, a, b]).all()
        and (x >= 0).all()
        and (y >= 0).all()
        and (a > 0).all()
        and (b > 0).all(),
        "Check support before mixing",
    )
    w0, w1 = a / a.sum(), b / b.sum()
    base, end = w0 @ x, w1 @ y
    change = (w0 + w1) @ (y - x) / 2
    mix = (w1 - w0) @ (x + y) / 2
    require(
        abs(end - base - change - mix) < 1e-10 and base > 0 and w1 @ x > 0,
        "Decomposition failed",
    )
    return {
        "reference_pool": base,
        "observed_pool": end,
        "observed_ratio": end / base,
        "fixed_reference_weights_ratio": (w0 @ y) / base,
        "fixed_test_weights_ratio": end / (w1 @ x),
        "mix_only_ratio": (w1 @ x) / base,
        "net_change": end - base,
        "composition_component": mix,
        "within_class_component": change,
        "min_class_ratio": np.min(y / x) if (x > 0).all() else np.nan,
        "max_class_ratio": np.max(y / x) if (x > 0).all() else np.nan,
    }


def decompose(d):
    z = d[d.gene.isin(CORE)].set_index(["gene", "tissue", "cell_type"]).sort_index()
    rows = []
    cell = []
    for ref in ["Ctrl", "EuE"]:
        for site in ["EcO", "EcP"]:
            for gene in CORE:
                a, b = z.loc[gene, ref], z.loc[gene, site]
                for metric in METRICS:
                    info = {
                        "test": site,
                        "reference": ref,
                        "gene": gene,
                        "metric": metric,
                    }
                    for name, types in GROUPS.items():
                        c, v = a.loc[types], b.loc[types]
                        rows.append(
                            {
                                **info,
                                "included": name,
                                "reference_cells": c.cells.sum(),
                                "test_cells": v.cells.sum(),
                                **split(c[metric], v[metric], c.cells, v.cells),
                            }
                        )
                    for name in KNOWN[:2]:
                        num, den = b.at[name, metric], a.at[name, metric]
                        cell.append(
                            {
                                **info,
                                "cell": name,
                                "test_cells": b.at[name, "cells"],
                                "reference_cells": a.at[name, "cells"],
                                "test_value": num,
                                "reference_value": den,
                                "ratio": num / den if den > 0 else None,
                            }
                        )
    table("mixing", rows)
    table("pooled_cells", cell)
    records = []
    for keys, g in pd.DataFrame(cell).groupby(["test", "reference", "metric", "cell"]):
        a = g.set_index("gene").ratio
        records.append(
            dict(zip(["test", "reference", "metric", "cell"], keys, strict=True))
            | {
                "test_cells": g.test_cells.iloc[0],
                "reference_cells": g.reference_cells.iloc[0],
                "C_ratio": a.GCLC,
                "M_ratio": a.GCLM,
                "relative_M_over_C": a.GCLM / a.GCLC,
                "lower_C_higher_M": a.GCLC < 1 < a.GCLM,
            }
        )
    return table("pooled_split", records)


def match_profiles(d):
    """Neighbors use only the external control means. Exclude all core genes."""
    p = data()[0]
    base = d[d.tissue == "Ctrl"]
    rows = []
    for metric in METRICS:
        mat = base.pivot(index="gene", columns="cell_type", values=metric)[KNOWN]
        mat = mat.loc[mat.index.intersection(p.index)].sort_index()
        # Require at least one nonzero observation across the five assigned cell classes.
        mat = mat.loc[mat.sum(axis=1) > 0]
        for mode in ("relative profile", "level and shape"):
            m = mat.div(mat.sum(axis=1), axis=0) if mode == "relative profile" else mat
            other = m.drop(index=CORE)
            for gene in SUBS:
                dist = np.sqrt((other - m.loc[gene]).pow(2).sum(axis=1)).sort_values(
                    kind="stable"
                )
                for k in [50, 200, 500]:
                    keep = dist.index[dist <= dist.iloc[k - 1]]
                    n = p.loc[keep, "log2FC"]
                    obs = p.at[gene, "log2FC"]
                    rows.append(
                        {
                            "gene": gene,
                            "metric": metric,
                            "features": mode,
                            "requested": k,
                            "neighbors": len(n),
                            "comparable": len(other),
                            "distance_cutoff": dist.iloc[k - 1],
                            "target_protein_fold": 2**obs,
                            "neighbor_median_fold": 2 ** n.median(),
                            "neighbor_p25_fold": 2 ** n.quantile(0.25),
                            "neighbor_p75_fold": 2 ** n.quantile(0.75),
                            "lower_than_target": (n < obs).sum(),
                            "fraction_lower_than_target": (n < obs).mean(),
                        }
                    )
    table("RNA_matched_protein", rows)


def main():
    d = read()
    decompose(d)
    match_profiles(d)
