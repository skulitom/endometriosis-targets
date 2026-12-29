"""Post hoc site context and sharp marginal detection bounds, GSE179640."""

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from .io import OUT, expect, source, table
from .scores import CORE, summary

OTHER = ("endothelial", "myeloid_macrophage", "perivascular_mural")


def joint_bounds(n, counts):
    """Range of an intersection given set sizes only, with no independence assumption."""
    k = np.asarray(counts)
    if (
        not isinstance(n, (int, np.integer))
        or n <= 0
        or k.ndim != 1
        or not len(k)
        or k.dtype.kind not in "ui"
        or (k < 0).any()
        or (k > n).any()
    ):
        raise ValueError("Use valid integer detection counts")
    return max(0, int(k.sum()) - (len(k) - 1) * n), int(k.min())


def detection(d):
    out = []
    for (lin, site, n), data in d.groupby(["cell", "tissue", "cells"]):
        k = data.set_index("gene").detected_cells
        c, s, r = k[["GCLC", "GSS", "GSR"]]
        for label, ns in [
            ("GCLC and GSS detected", [c, s]),
            ("GCLC and GSS and GSR detected", [c, s, r]),
            ("GSR detected, GCLC and GSS undetected", [r, n - c, n - s]),
            ("GCLC and GSS detected, GSR undetected", [c, s, n - r]),
        ]:
            low, high = joint_bounds(n, ns)
            out.append(
                {
                    "cell": lin,
                    "site": site,
                    "cells": n,
                    "event": label,
                    "min_count": low,
                    "max_count": high,
                    "min_fraction": low / n,
                    "max_fraction": high / n,
                }
            )
    return out


def site_context():
    expect(
        "discovery_method.txt",
        "*niche_compartments",
        "perivascular_mural",
        "fit_paired_donor_voom",
    )
    z = pd.read_csv(source("GSE179640_pseudobulk_samples.tsv"), sep="\t")
    diag = pd.read_csv(source("m0_GSE179640_samples.tsv"), sep="\t")
    a = diag[diag.condition == "Endometriosis"]
    rows = []
    genes = []
    for lin in OTHER:
        k = z[z.lineage == lin]
        group = []
        for site in ["EcP", "EuE"]:
            m = k[k.site_code == site]
            if not m.donor_id.is_unique or not set(m.donor_id) <= set(
                a.loc[a.site_code == site, "donor_id"]
            ):
                raise ValueError("Check other cell labels")
            group.append(m.set_index("donor_id").n_cells)
        ct = pd.concat(group, axis=1).dropna()
        file = source("GSE179640_DE_" + lin + "_EcP_vs_EuE.tsv")
        f = pd.read_csv(
            file, sep="\t", keep_default_na=False, float_precision="round_trip"
        )
        if not f.ensembl_gene_id.is_unique or not np.allclose(
            false_discovery_control(f.p), f.q_bh, rtol=1e-7, atol=1e-10
        ):
            raise ValueError("Additional cell group mismatch")
        d = f[~f.symbol.duplicated(keep=False)].set_index("symbol").loc[list(CORE)]
        info = {
            "cell": lin,
            "paired_people": len(ct),
            "pairs_50_cell_floor": int((ct.min(axis=1) >= 50).sum()),
            "pairs_100_cell_floor": int((ct.min(axis=1) >= 100).sum()),
        }
        rows.append({**info, **summary(d.logFC_EcP_vs_EuE)})
        for g, r in d.iterrows():
            genes.append(
                {
                    **info,
                    "gene": g,
                    "change": r.logFC_EcP_vs_EuE,
                    "p_source": r.p,
                    "BH_source": r.q_bh,
                }
            )
    table("site_scores", rows)
    table("site_genes", genes)


def main():
    d = pd.read_csv(OUT / "pooled_genes.tsv", sep="\t")
    table("detection_bounds", detection(d))
    site_context()
