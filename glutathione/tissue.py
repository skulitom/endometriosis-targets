"""Design checks and reanalysis of human tissue summaries. No cell-level p values."""

import json
from itertools import product
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, t

from .io import expect, report, source, table
from .scores import CORE, GENES, PRIMARY, WEIGHTS, se_span, summary

LINEAGES = {"Stroma": "stromal_fibroblast", "Epithelium": "epithelial"}
A, B = "GSE179640", "GSE213216"


def designs():
    expect(
        "discovery_method.txt",
        'sub_meta["donor_id"].isin(paired_donors)',
        'fit_paired_donor_voom(c_mat, c_meta, site_case="EcP", site_ref="EuE"',
        "fit = limma_voom_fit(C, X",
    )
    expect(
        "estimation_method.txt",
        "Y = np.log2((counts + 0.5)",
        "t_stat = coef / se",
        "df_tot = float(df_res + d0)",
        "q_val = bh_fdr(p_val)",
    )
    expect(
        "external_method.txt",
        "fit_213_prim = limma_duplicate_correlation_gls(Y_213",
        "Y_213 = np.log2",
        "X_213_prim = np.column_stack([np.ones(len(eue_ecp_m)), is_ecp_213])",
    )
    rows = []
    for study in [A, B]:
        z = pd.read_csv(source(study + "_pseudobulk_samples.tsv"), sep="\t")
        m = pd.read_csv(source("m0_" + study + "_samples.tsv"), sep="\t")
        if study == B:
            m = m.rename(
                columns={
                    "patient_id": "donor_id",
                    "site_class": "site_code",
                    "curated_disease": "condition",
                }
            )
        if (
            not z.sample_id.is_unique
            or z.duplicated(["donor_id", "lineage", "site_code"]).any()
        ):
            raise ValueError("Ambiguous samples")
        keep = m[["donor_id", "site_code", "condition"]].drop_duplicates()
        z = z.merge(
            keep, how="left", on=["donor_id", "site_code"], validate="many_to_one"
        )
        z = z[
            z.lineage.isin(LINEAGES.values())
            & z.site_code.isin(["EcP", "EuE", "Ctrl_EuE"])
        ]
        z["affected"] = z.condition.isin(["Endometriosis", "ENDO"])
        if (
            not z.condition.isin(["Endometriosis", "Control", "ENDO", "non-ENDO"]).all()
            or not z.loc[z.site_code.eq("EcP"), "affected"].all()
        ):
            raise ValueError("Verify tissue site and disease labels")
        for minimum in [1, 50, 100]:
            paired = []
            for lin, code in LINEAGES.items():
                v = z[z.lineage.eq(code) & z.n_cells.ge(minimum)]
                a, b, c = [
                    set(v.loc[v.site_code.eq(k), "donor_id"])
                    for k in ["EcP", "EuE", "Ctrl_EuE"]
                ]
                affected = set(v.loc[v.affected, "donor_id"])
                if affected & c:
                    raise ValueError("Control coding changed")
                paired.append(a & b)
                rows.append(
                    {
                        "study": study,
                        "cell": lin,
                        "min_cells": minimum,
                        "peritoneal": len(a),
                        "EuE_affected": len(b & affected),
                        "EuE_other": len(b - affected),
                        "Ctrl_EuE": len(c),
                        "union_EcP_EuE": len(a | b),
                        "paired_EcP_EuE": len(a & b),
                    }
                )
            for v in rows[-2:]:
                v["paired_both_types"] = len(set.intersection(*paired))
    result = table("tissue_design", rows)
    check = result.query("min_cells==1")
    if list(check.paired_EcP_EuE.iloc[:3]) != [8, 7, 4] or check.EuE_other.tolist() != [
        0,
        0,
        2,
        2,
    ]:
        raise ValueError("Review primary groups")
    return check.set_index(["study", "cell"])


def main_tissue():
    design = designs()
    genes, results, unc = [], [], []
    for study, lin, name in [
        (A, "Stroma", A + "_DE_stromal_fibroblast_EcP_vs_EuE.tsv"),
        (A, "Epithelium", A + "_DE_epithelial_EcP_vs_EuE.tsv"),
        (B, "Stroma", B + "_stromal_DE_EcP_vs_EuE.tsv"),
    ]:
        f = pd.read_csv(
            source(name), sep="\t", keep_default_na=False, float_precision="round_trip"
        )
        if not f.ensembl_gene_id.is_unique or not np.allclose(
            false_discovery_control(f.p), f.q_bh, rtol=1e-7, atol=1e-10
        ):
            raise ValueError("Source multiplicity check failed")
        d = f[~f.symbol.duplicated(keep=False)].set_index("symbol").reindex(GENES)
        d = d.rename(columns={"logFC_EcP_vs_EuE": "coef"})
        value = d.loc[list(CORE)]
        if value.isna().any(axis=None) or not (value.coef * value.t > 0).all():
            raise ValueError("Missing or ambiguous component")
        m = design.loc[(study, lin)]
        g = {
            "study": study,
            "cell": lin,
            "reference": "affected lining"
            if study == A
            else "mixed lining (7 affected, 2 non-ENDO)",
        }
        for gene, r in d.iterrows():
            genes.append(
                {
                    **g,
                    "gene": gene,
                    "ensembl": r.ensembl_gene_id,
                    "log2_change": r.coef,
                    "ratio": 2**r.coef,
                    "t": r.t,
                    "p_source": r.p,
                    "BH_source": r.q_bh,
                    "gene_family_n": len(f),
                }
            )
        vals = summary(value.coef)
        df0 = int(m.paired_EcP_EuE - 1 if study == A else m.union_EcP_EuE - 2)
        results.append(
            {
                **g,
                "n_people_in_model": int(
                    m.paired_EcP_EuE if study == A else m.union_EcP_EuE
                ),
                "n_paired": int(m.paired_EcP_EuE),
                **vals,
            }
        )
        # Log2 estimates and t statistics were rounded to six decimals.
        errs = (value.coef / value.t).to_numpy()
        e = 0.0000005
        upper = (value.coef.abs().to_numpy() + e) / (value.t.abs().to_numpy() - e)
        # Sanity check. The moderated reference df should be at least the residual df.
        if (
            value.p.to_numpy() > 2 * t.sf(value.t.abs().to_numpy() - e, df0) + 1e-7
        ).any():
            raise ValueError("Review the moderated model")
        family = 8 if study == A else 4
        # Bonferroni envelope from marginal t bands. No independence assumption.
        crit = t.ppf(1 - 0.05 / (2 * family), df0)
        for s, w in WEIGHTS.items():
            lo, hi = se_span(w, errs)
            radius = np.abs(w) @ (crit * upper + e)
            unc.append(
                {
                    **g,
                    "score": s,
                    "log2_change": vals[s],
                    "se_min_approx": lo,
                    "se_max_approx": hi,
                    "df_reference": df0,
                    "component_family_n": family,
                    "envelope_low": vals[s] - radius,
                    "envelope_high": vals[s] + radius,
                }
            )
    raw = table("tissue_genes", genes)
    if (raw.groupby("gene").ensembl.nunique() > 1).any():
        raise ValueError("Gene mapping change between studies")
    table("tissue_scores", results)
    table("tissue_uncertainty", unc)
    # A shared direction must fit both subsets of the paired study.
    d = []
    for s in PRIMARY:
        a, b = [z[s] for z in results[:2]]
        d.append(
            {
                "score": s,
                "stroma": a,
                "epithelium": b,
                "smaller_increase": min(a, b),
                "smaller_decrease": min(-a, -b),
                "both_positive": min(a, b) > 0,
                "both_negative": max(a, b) < 0,
            }
        )
    table("tissue_conjunction", d)


def pooled():
    with (
        ZipFile(source("GeneExplorer.zip")) as z,
        z.open("GeneExplorer/GeneExplorer_all_genes.csv") as f,
    ):
        blocks = []
        for block in pd.read_csv(f, keep_default_na=False, chunksize=100000):
            blocks.append(
                block[
                    block.gene.isin(GENES)
                    & block.cell_type.isin(["Stromal", "Epithelial"])
                ]
            )
    data = pd.concat(blocks, ignore_index=True)
    sites = ["EcP", "EcO", "EuE", "Ctrl", "EcPA"]
    data = data.loc[data.tissue.isin(sites)].rename(columns={"cell_type": "cell"})
    data.cell = data.cell.map({"Stromal": "Stroma", "Epithelial": "Epithelium"})
    if (
        data.duplicated(["gene", "cell", "tissue"]).any()
        or data.groupby(["cell", "tissue"]).cells.nunique().max() != 1
        or not data.percent_expressed.between(0, 100).all()
        or not data.mean_expression.ge(0).all()
        or not np.isfinite(data.mean_expression).all()
    ):
        raise ValueError("Source cells do not have consistent denominators")
    n = data.cells * data.percent_expressed / 100
    if not np.allclose(n, n.round(), atol=1e-6, rtol=0):
        raise ValueError("Check detection fractions")
    data["detected_cells"] = n.round().astype(int)
    table(
        "pooled_genes",
        data[
            [
                "cell",
                "tissue",
                "gene",
                "cells",
                "detected_cells",
                "percent_expressed",
                "mean_expression",
            ]
        ].sort_values(["cell", "tissue", "gene"]),
    )
    v = data.set_index(["cell", "tissue", "gene"]).sort_index()
    rows = []
    for lin, (les, ref), metric in product(
        LINEAGES,
        [(a, b) for a in ["EcP", "EcO"] for b in ["Ctrl", "EuE", "EcPA"]]
        + [("EuE", "Ctrl")],
        ["mean_expression", "detection_fraction"],
    ):
        a, b = [v.loc[(lin, site)] for site in (les, ref)]

        def get(d, metric=metric):
            q = (
                d.mean_expression
                if metric == "mean_expression"
                else d.percent_expressed / 100
            )
            return q.loc[list(CORE)]

        u, w = get(a), get(b)
        if (np.minimum(u, w) <= 0).any():
            raise ValueError("Unidentified log ratio due to an observed zero")
        offsets = (
            (0.0, 0.001, 0.01, 0.1, 1.0)
            if metric == "mean_expression"
            else (0.0, 0.001, 0.01, 0.1)
        )
        for offset in offsets:
            vals = summary(np.log2((u + offset) / (w + offset)))
            rows.append(
                dict(
                    cell=lin,
                    test=les,
                    reference=ref,
                    n_test_cells=a.cells.iloc[0],
                    n_ref_cells=b.cells.iloc[0],
                    metric=metric,
                    offset=offset,
                    **vals,
                )
            )
    table("pooled_scores", rows)


def notebook(stem):
    nb = json.loads(source("b35_" + stem + ".ipynb").read_text())
    code = "\n".join(
        "".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code"
    )
    out = "\n".join(
        "".join(o.get("text", [])) for c in nb["cells"] for o in c.get("outputs", [])
    )
    return code, out


def alternate():
    """Do not turn mixed-study controls or a uterine comparison into a matched lesion test."""
    end, oe = notebook("endo_dataset_qc")
    rif, orr = notebook("rif_dataset_qc")
    ann, _ = notebook("annotation")
    d, od = notebook("stromal_DE")
    if not (
        "GSE179640_endo" in end
        and "GSE183837_rif" in rif
        and "endo.obs['Dataset'].astype(str)" in ann
        and "rif.obs['Dataset'].astype(str)" in ann
        and 'design_factors="Diagnosis"' in d
        and '["Diagnosis", "EcP", "Ctrl"]' in d
        and '["Diagnosis", "EuE", "Ctrl"]' in d
        and "Successfully aggregated 24 samples" in od
    ):
        raise ValueError("Check cross-study stroma design")
    for o, groups in [
        (oe, {"EcP": 6, "EuE": 6, "Ctrl": 3}),
        (orr, {"Ctrl": 3, "RIF": 6}),
    ]:
        for prefix, n in groups.items():
            if not all(f"{prefix}_{i}.h5" in o for i in range(1, n + 1)):
                raise ValueError("Verify original samples")
    rows, genes = [], []
    for site in ["EcP", "EuE"]:
        a = pd.read_csv(
            source("b35_stromal_pseudobulk_" + site + "_vs_Control.csv"), index_col=0
        )
        q = a[~a.index.duplicated(keep=False)].reindex(GENES)
        if not np.allclose(q.log2FoldChange, q.lfcSE * q.stat):
            raise ValueError("Check DESeq2 scale")
        tag = {
            "study": "GSE179640 subset",
            "cell": "Stroma",
            "test": site,
            "reference": "3 GSE179640 + 3 GSE183837 Ctrl",
            "test_samples": 6,
            "ref_samples": 6,
        }
        rows.append({**tag, **summary(q.log2FoldChange)})
        for g, r in q.iterrows():
            genes.append(
                {
                    **tag,
                    "gene": g,
                    "log2_change": r.log2FoldChange,
                    "p_source": r.pvalue,
                    "adjusted_source": r.padj,
                }
            )
    expect("b21_S3_group_map.tsv", "GSE214411\tEMS\tN")
    expect("b21_S3_common.R", "n1_sample", "_N1")
    expect(
        "b21_S3_03_scrna_pseudobulk.R",
        'levels = c("REF", "TEST")',
        "exclude_smp = CFG$n1_sample",
        "v <- voom(cnt, design)",
        "eBayes(lmFit(v, design))",
    )
    for arm, lin in product("AB", LINEAGES):
        original = {"Stroma": "Stromal", "Epithelium": "Epithelial"}[lin]
        z = pd.read_csv(
            source(f"S3_pb_GSE214411_{original}_{arm}.csv"), index_col="gene"
        )
        n = 7 if arm == "A" else 6
        if not (
            z.dataset.eq("GSE214411")
            & z.lineage.eq(original)
            & z.arm.eq(arm)
            & z.n_test.eq(6)
            & z.n_ref.eq(n)
        ).all():
            raise ValueError("Check uterine sample comparators")
        q = z[~z.index.duplicated(keep=False)].reindex(GENES)
        tag = {
            "study": "GSE214411",
            "cell": lin,
            "test": "EMS lining",
            "reference": "N lining" if arm == "A" else "N lining excluding N1",
            "test_samples": 6,
            "ref_samples": n,
        }
        rows.append({**tag, **summary(q.logFC)})
        for g, r in q.iterrows():
            genes.append(
                {
                    **tag,
                    "gene": g,
                    "log2_change": r.logFC,
                    "p_source": r["P.Value"],
                    "adjusted_source": r["adj.P.Val"],
                }
            )
    table("additional_genes", genes)
    table("additional_scores", rows)


def spatial():
    expect(
        "spatial_method.txt",
        "log_counts[:, ec].mean(axis=1) - log_counts[:, eu].mean(axis=1)",
    )
    d = pd.read_csv(source("spatial_compartment_atlas.csv.gz"))
    cols = [s for s in d if s.startswith("delta_Q3_donor_")]
    d = d[d.gene.isin(GENES) & d.compartment.isin(LINEAGES)]
    if d.duplicated(["gene", "compartment"]).any() or len(cols) != 5:
        raise ValueError("Check segments")
    out = []
    for g, region in product(GENES, LINEAGES):
        sub = d.loc[(d.gene == g) & (d.compartment == region)]
        k = {"gene": g, "cell": region}
        if sub.empty:
            out.append(
                {**k, "above_limit": None, "total_segments": None, "usable": False}
            )
            continue
        r = sub.iloc[0]
        if not (
            r.n_donors == 5
            and r.segments_total == 20
            and 0 <= r.segments_above_LOQ <= 20
            and np.isclose(r[cols].astype(float).mean(), r.mean_delta_Q3, atol=1e-7)
            and r.QC_status == "INCOMPLETE_NO_CONFIRMATORY_INFERENCE"
        ):
            raise ValueError("Unexpected spatial assay")
        out.append(
            {
                **k,
                "above_limit": r.segments_above_LOQ,
                "total_segments": 20,
                "usable": bool(r.segments_above_LOQ >= 10),
            }
        )
    x = table("spatial_visibility", out)
    valid = x.groupby("gene").usable.all()
    need = list(CORE[:3])
    if valid[need].all():
        raise ValueError("All components passed. Revisit joint estimation.")
    report(
        "spatial_check",
        {
            "study": "GSE263897",
            "people": 5,
            "quality": "incomplete",
            "core_failing_either": valid[need][~valid[need]].index.tolist(),
            "joint_estimate": None,
        },
    )


def main():
    main_tissue()
    pooled()
    alternate()
    spatial()
