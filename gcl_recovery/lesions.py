"""A new whole-tissue lead. Treat secondary transcriptions as such."""

from __future__ import annotations

from functools import cache

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr

from glutathione.cells import study
from glutathione.scores import median_ratios

from .contrasts import CORE, IDENTITY, SUBS, contrast, two, unpaired
from .io import expect, report, require, source, table

MARKERS = {
    "epithelial four": ["EPCAM", "KRT8", "KRT18", "KRT19"],
    "epithelial extended": [
        "EPCAM",
        "KRT8",
        "KRT18",
        "KRT19",
        "CDH1",
        "KRT7",
        "MUC1",
        "PAX8",
    ],
    "matrix": ["DCN", "LUM", "COL1A1", "COL1A2", "COL3A1"],
    "vascular": ["PECAM1", "VWF", "CDH5"],
    "immune": ["CD14", "PTPRC", "LST1", "CD68"],
}
SUPPORT = ["NQO1", "HMOX1", "TXNRD1", "G6PD", "SLC3A2"]


def protein_input():
    expect(
        "s4_method.txt",
        "log2FC_Protein,",
        "log2FC_RNA,",
        "Pvalue_Protein,",
        'method = "BH"',
    )
    expect("s4_readme.txt", "PXD036497", "GSE212787", "12967_2024_5245_MOESM5_ESM.xlsx")
    expect(
        "s4_note.txt",
        "EC_vs_NC (full)",
        "Per-sample protein abundance matrix: NOT AVAILABLE",
        "EC_vs_EU (fibrosis-related only)",
    )
    t = pd.read_csv(source("s4.csv"), keep_default_na=False)
    v = pd.read_csv(source("s8.csv"), keep_default_na=False)
    require(
        len(t) == 7979
        and len(v) == 517
        and np.isfinite(t[["log2FC", "rna_log2FC", "pvalue", "padj"]]).all(axis=None),
        "Unexpected protein contrast",
    )
    t["BH"] = false_discovery_control(t.pvalue)
    require(
        np.allclose(t.BH, t.padj, rtol=1e-8, atol=1e-12),
        "The stored multiple-testing adjustment does not match",
    )
    # Exclude every non-unique gene or protein from matches. Keep the entire BH family above.
    ok = ~t[["gene_symbol", "protein_id", "gene_id"]].apply(
        lambda s: s.duplicated(keep=False) | s.isin(["", "NA", "-"])
    ).any(axis=1)
    sub = t.loc[ok].set_index("gene_symbol")
    for name, pair in IDENTITY.items():
        require(
            tuple(sub.loc[name, ["gene_id", "protein_id"]]) == pair,
            "Subunit identifier mismatch",
        )
    require(
        not set(SUBS) & set(v.gene_symbol)
        and not {IDENTITY[g][0] for g in SUBS} & set(v.gene_id),
        "Review Table S8 coverage",
    )
    info = {
        "protein_rows": len(t),
        "one_to_one_rows": len(sub),
        "S8_rows": len(v),
        "S8_GCL_subunits": 0,
        "BH_max_difference": float((t.BH - t.padj).abs().max()),
        "sample_level_protein": False,
        "p_values": "secondary table, no re-estimation from protein intensities",
        "unavailable": "Original workbook and per-person abundance data not verified here.",
    }
    return sub, info


def rna_input():
    study(
        "geo_endometriosis_01.json",
        "GSE212787",
        20,
        ["ubiquitination", "fibrosis", "6 control", "10 patients"],
    )
    expect("group_note.txt", "6 NC / 7 EU / 7 EC", "6/6/10")
    x = pd.read_csv(source("gse212787.csv"), index_col=0)
    z = pd.read_csv(source("gse212787_groups.csv")).set_index("sample_id")
    require(
        z.index.is_unique
        and x.index.is_unique
        and x.index.notna().all()
        and list(x.columns) == list(z.index)
        and z.index.str.fullmatch(r"(?:NC|EU|EC)[0-9]+[PS]").all()
        and (z.group == z.index.str[:2]).all()
        and z.group.value_counts().to_dict() == {"EC": 7, "EU": 7, "NC": 6}
        and x.shape == (61668, 20)
        and np.isfinite(x.values).all()
        and (x.values >= 0).all()
        and np.equal(np.round(x), x).all(axis=None),
        "Unexpected gene counts, dimensions or study labels",
    )
    z["suffix"] = z.index.str[-1]
    return x, z


@cache
def data():
    prot, info = protein_input()
    x, z = rna_input()
    require(prot.gene_id.isin(x.index).all(), "Failed to join protein and RNA")
    u = x.loc[prot.gene_id].copy()
    u.index = prot.index
    sf = median_ratios(x.to_numpy())
    log = pd.DataFrame(np.log2(u.values / sf + 1), index=u.index, columns=u.columns)
    d = log.loc[:, z.group == "EC"].mean(axis=1) - log.loc[:, z.group == "NC"].mean(
        axis=1
    )
    info.update(
        {
            "RNA_features": len(x),
            "suffix_by_tissue": pd.crosstab(z.group, z.suffix).to_dict(),
            "positive_count_genes": int((x > 0).all(axis=1).sum()),
            "lowest_raw_GCL": int(u.loc[SUBS].min().min()),
            "RNA_vs_table_spearman": spearmanr(prot.rna_log2FC, d).statistic,
            "RNA_vs_table_same_sign": int((prot.rna_log2FC * d > 0).sum()),
            "label_basis": "supplied sample columns, no inferred pairing or phase",
        }
    )
    return prot, x, z, u, log, info


def contrasts():
    p, x, z, u, log, info = data()
    tags = {"EC": "ectopic", "EU": "eutopic", "NC": "control"}
    scale = {
        "log2(count / median ratio + 1)": log,
        "log2(CPM + 0.5)": np.log2(u.div(x.sum(axis=0), axis=1) * 1e6 + 0.5),
        "log2(count / median ratio)": np.log2(
            u.loc[SUBS].div(median_ratios(x.values), axis=1)
        ),
        "log2(CPM)": np.log2(u.loc[SUBS].div(x.sum(axis=0), axis=1) * 1e6),
    }
    rows = []
    for test, ref in [("EC", "NC"), ("EU", "NC"), ("EC", "EU")]:
        for subset in ("all", "P suffix"):
            mask = z.group.isin([test, ref])
            if subset != "all":
                mask &= z.suffix == "P"
            lab = (z.group[mask] == test).to_numpy()
            for method, arr in scale.items():
                y = arr.loc[SUBS, mask].T
                records = unpaired(y, lab)
                for row in records:
                    # Overlapping people are plausible for EC vs EU, so withhold label permutations.
                    if ref == "EU":
                        for k in (
                            "assignments",
                            "absolute_as_extreme",
                            "assignment_fraction",
                        ):
                            row[k] = None
                    rows.append(
                        {
                            "test": tags[test],
                            "reference": tags[ref],
                            "subset": subset,
                            "method": method,
                            **row,
                        }
                    )
    table("bulk_RNA", rows)
    report("bulk_audit", info)
    genes = (
        CORE
        + SUPPORT
        + list(dict.fromkeys(g for group in MARKERS.values() for g in group))
    )
    s = p.loc[genes]
    table(
        "bulk_protein",
        [
            {
                "gene": g,
                "uniprot": r.protein_id,
                "ensembl": r.gene_id,
                "protein_log2": r.log2FC,
                "protein_fold": 2**r.log2FC,
                "source_p": r.pvalue,
                "BH_7979": r.BH,
                "source_RNA_log2": r.rna_log2FC,
                "recomputed_RNA_log2": log.loc[g, z.group == "EC"].mean()
                - log.loc[g, z.group == "NC"].mean(),
            }
            for g, r in s.iterrows()
        ],
    )
    return p


def marker_checks():
    p, _, z, _, log, _ = data()
    sub = z.group.isin(["EC", "NC"])
    lab = z.loc[sub, "group"].eq("EC").values
    rna = log.loc[:, sub]
    effect = pd.Series(contrast(rna.T.values, lab), index=log.index)
    summary = []
    for name, genes in MARKERS.items():
        for analyte, vec in [
            ("protein", p.log2FC),
            ("source RNA", p.rna_log2FC),
            ("count RNA", effect),
        ]:
            checks = vec.loc[genes]
            for subunit in SUBS:
                ref = vec.loc[subunit]
                centered = ref - checks
                loo = ref - (checks.sum() - checks) / (len(genes) - 1)
                obs = ref - checks.mean()
                summary.append(
                    {
                        "panel": name,
                        "analyte": analyte,
                        "gene": subunit,
                        "markers": len(genes),
                        "marker_log2_mean": checks.mean(),
                        "marker_only_fold": 2 ** checks.mean(),
                        "relative_log2": obs,
                        "relative_fold": 2**obs,
                        "single_marker_fold_min": 2 ** centered.min(),
                        "single_marker_fold_max": 2 ** centered.max(),
                        "omit_marker_fold_min": 2 ** loo.min(),
                        "omit_marker_fold_max": 2 ** loo.max(),
                    }
                )
    table("marker_sensitivity", summary)


def main():
    p = contrasts()
    marker_checks()
    report("protein_split", two(*p.loc[SUBS, "log2FC"]))
