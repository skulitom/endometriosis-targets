"""Additional checks on cell state in uterine lining and the reach of ovarian fluid annotations."""

import argparse
import json
import re
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, norm

from glutathione import io as prior

from .io import (
    CONTEXT_PINS,
    expect,
    fetch,
    pin,
    report,
    require,
    source,
    table,
    verify_note,
)
from .masssearch import analyze as check_ions

GENES = {
    "GCLC": "ENSG00000001084",
    "GCLM": "ENSG00000023909",
    "GSS": "ENSG00000100983",
    "GSR": "ENSG00000104687",
    "GPX4": "ENSG00000167468",
}
STUDIES = {"Mareckova_E-MTAB-14039": "E-MTAB-14039", "Huang_GSE214411": "GSE214411"}
STATE = "dStromal_early"
CONTRAST = "Endometriosis - Normal"
DESIGN = "~ cycle_group + disease_group"


def verify(download):
    for stem in ["CONTEXT_CHECKS", "COANNOTATION"]:
        verify_note(stem)
    for key, sha in CONTEXT_PINS["reuse"].items():
        require(prior.validate(key)["sha256"] == sha, "Changed shared input")
        (prior.fetch if download else prior.source)(key)
    for key, sha in CONTEXT_PINS["core"].items():
        require(pin(key)["sha256"] == sha, "Changed fluid input")
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(
            pool.map(
                fetch if download else source,
                [*CONTEXT_PINS["core"], *CONTEXT_PINS["added"]],
            )
        )


def audit_design(samples, summary, model):
    require(
        samples.donor_id.is_unique
        and samples.donor_id.notna().all()
        and samples.included.all()
        and samples.cycle_context.eq("natural_cycle").all()
        and samples.tissue_location.eq("endometrium").all()
        and samples.hormonal_treatment.eq("none").all()
        and samples.n_cells.ge(20).all()
        and set(samples.disease_group) == {"Endometriosis", "Normal"},
        "Check donor samples",
    )
    a = samples.disease_group.eq("Endometriosis")
    require(
        samples.case_control.eq("case").equals(a)
        and summary.target_cell_type == STATE
        and summary.contrast == CONTRAST
        and summary.experimental_unit == "donor"
        and summary.input_layer == "layers[counts]"
        and summary.pydeseq2_version == "0.5.4"
        and summary.minimum_cells_per_donor == 20
        and summary.model_fitted
        and model.model_fitted
        and summary.n_donors == len(samples) == model.n_donors
        and summary.n_endometriosis == a.sum() == model.n_endometriosis
        and summary.n_normal == (len(samples) - a.sum()) == model.n_normal
        and model.n_cells == samples.n_cells.sum()
        and summary.reason == model.design == DESIGN
        and summary.n_genes_tested == model.n_genes_tested,
        "Inconsistent design audit",
    )
    z = pd.get_dummies(samples.cycle_group, dtype=float)
    x = np.column_stack([z.to_numpy(), a.to_numpy(dtype=float)])
    require(
        np.linalg.matrix_rank(x) == x.shape[1] and len(x) > x.shape[1],
        "Nonestimable diagnosis contrast",
    )
    return {
        "affected_profiles": int(a.sum()),
        "control_profiles": len(a) - int(a.sum()),
        "cells": int(samples.n_cells.sum()),
        "minimum_cells": int(samples.n_cells.min()),
        "cycles": z.shape[1],
        "fine_early_secretory_affected": int(
            (a & samples.menstrual_cycle_stage_fine.eq("Secretory Early")).sum()
        ),
        "fine_early_secretory_controls": int(
            (~a & samples.menstrual_cycle_stage_fine.eq("Secretory Early")).sum()
        ),
        "fine_phase_unknown": int(
            samples.menstrual_cycle_stage_fine.eq("Unknown").sum()
        ),
        "profiles_in_phases_with_both_groups": int(
            samples.groupby("cycle_group")
            .disease_group.transform("nunique")
            .eq(2)
            .sum()
        ),
    }


def validate_results(data, summary):
    require(
        len(data) == summary.n_genes_tested
        and data.gene_id.is_unique
        and data.gene_id.notna().all()
        and data.cell_type.eq(STATE).all()
        and data.contrast.eq(CONTRAST).all()
        and data.lfcSE.gt(0).all()
        and np.isfinite(data[["stat", "log2FoldChange", "lfcSE", "baseMean"]]).all(
            axis=None
        ),
        "Check cell state genes",
    )
    obs = data.dropna(subset=["pvalue"])
    adj = obs.dropna(subset=["padj"])
    require(
        data.padj.notna().sum() == len(adj)
        and int((adj.padj <= 0.10).sum()) == summary.n_significant_fdr_0_10,
        "Coverage of adjusted probabilities",
    )
    err1 = (data.log2FoldChange / data.lfcSE - data.stat).abs().max()
    err2 = (obs.pvalue - 2 * norm.sf(obs.stat.abs())).abs().max()
    err3 = (adj.padj - false_discovery_control(adj.pvalue)).abs().max()
    require(max(err1, err2, err3) < 1e-9, "Inconsistent RNA statistics")
    return {
        "genes": len(data),
        "available_p": len(obs),
        "available_adjusted_p": len(adj),
        "max_statistic_error": err1,
        "max_p_error": err2,
        "max_adjustment_error": err3,
    }


def contrast(y, se, w):
    v = np.asarray([y[g] for g in w])
    s = np.asarray([se[g] for g in w])
    weights = np.asarray(list(w.values()))
    require(
        np.isfinite([v, s, weights]).all() and (s >= 0).all(), "Invalid standard errors"
    )
    return float(v @ weights), float(s @ np.abs(weights))


def ratios(d):
    out = []
    y = d.log2FoldChange.to_dict()
    se = d.lfcSE.to_dict()
    for title, w in [
        ("GCLM vs GCLC", {"GCLM": 1, "GCLC": -1}),
        ("GSR vs GSS", {"GSR": 1, "GSS": -1}),
        ("GSR vs GCLC and GSS", {"GSR": 1, "GCLC": -0.5, "GSS": -0.5}),
    ]:
        v, s = contrast(y, se, w)
        half = norm.ppf(1 - 0.05 / (2 * 6)) * s
        out.append(
            {
                "contrast": title,
                "log2_difference": v,
                "relative_fold": 2**v,
                "max_SE_given_marginals": s,
                "sensitivity_low": 2 ** (v - half),
                "sensitivity_high": 2 ** (v + half),
            }
        )
    return out


def lining():
    expect(
        "X7_README.md",
        "natural-cycle, untreated, eutopic samples",
        "~ cycle_group + disease_group",
        "pseudobulk per donor",
    )
    samples = pd.read_csv(source("d_labels.csv"))
    metadata = pd.read_csv(source("x7_dstromal_early_analysis_manifest.csv")).set_index(
        "dataset_id"
    )
    models = pd.read_csv(source("cell_audit.csv"))
    models = models.loc[models.cell_type.eq(STATE)].set_index("dataset_id")
    all_results = pd.read_csv(
        source("x7_dstromal_early_deseq2_all_study_results.csv"), low_memory=False
    )
    require(
        set(samples.dataset_id)
        == set(STUDIES)
        == set(metadata.index)
        == set(models.index)
        == set(all_results.dataset_id),
        "Review study count",
    )
    estimates = []
    methods = []
    balance = []
    for key, name in STUDIES.items():
        subset = samples.loc[samples.dataset_id.eq(key)]
        meta = metadata.loc[key]
        audit = audit_design(subset, meta, models.loc[key])
        data = pd.read_csv(
            source("x7_dstromal_early_deseq2_" + key.replace("-", "_") + ".csv"),
            low_memory=False,
        )

        def select(d):
            return d.set_index("gene_id")[
                [
                    "gene_symbol",
                    "baseMean",
                    "stat",
                    "log2FoldChange",
                    "lfcSE",
                    "pvalue",
                    "padj",
                ]
            ].sort_index()

        require(
            data.dataset_id.eq(key).all()
            and select(data).equals(
                select(all_results.loc[all_results.dataset_id.eq(key)])
            ),
            "Pooled summary disagrees with per-study copy",
        )
        validation = validate_results(data, meta)
        methods.append({"study": name, **audit, **validation})
        selected = data.loc[data.gene_symbol.isin(GENES)].set_index("gene_symbol")
        require(
            len(selected) == len(GENES)
            and selected.gene_id.to_dict() == GENES
            and selected.padj.notna().all(),
            "Check target coverage",
        )
        for gene in GENES:
            row = selected.loc[gene]
            estimate = row.log2FoldChange
            gap = norm.ppf(0.975) * row.lfcSE
            estimates.append(
                {
                    "study": name,
                    "cell": STATE,
                    "gene": gene,
                    "log2": estimate,
                    "fold": 2**estimate,
                    "source_se": row.lfcSE,
                    "low": 2 ** (estimate - gap),
                    "high": 2 ** (estimate + gap),
                    "source_p": row.pvalue,
                    "source_BH": row.padj,
                }
            )
        balance.extend({"study": name, **r} for r in ratios(selected))
    table("state_audit", methods)
    table("state_lining", estimates)
    table("state_balance", balance)
    return estimates


def broad():
    """Use the earlier study-level comparator, with its own sample definitions."""
    prior.expect("b21_S3_group_map.tsv", "GSE214411\tEMS\tN")
    prior.expect("b21_S3_common.R", "n1_sample", "_N1")
    prior.expect(
        "b21_S3_03_scrna_pseudobulk.R",
        'levels = c("REF", "TEST")',
        "exclude_smp = CFG$n1_sample",
        "v <- voom(cnt, design)",
        "eBayes(lmFit(v, design))",
    )
    rows = []
    for arm, cell in product("AB", ["Stromal", "Epithelial"]):
        z = pd.read_csv(
            prior.source(f"S3_pb_GSE214411_{cell}_{arm}.csv"), index_col="gene"
        )
        n = 7 if arm == "A" else 6
        require(
            z.dataset.eq("GSE214411").all()
            and z.lineage.eq(cell).all()
            and z.arm.eq(arm).all()
            and z.n_test.eq(6).all()
            and z.n_ref.eq(n).all(),
            "Confirm broad-lineage comparator",
        )
        q = z[~z.index.duplicated(keep=False)].reindex(GENES)
        require(
            np.isfinite(q[["logFC", "P.Value", "adj.P.Val"]]).all(axis=None),
            "Missing or ambiguous broad-lineage genes",
        )
        for gene, w in q.iterrows():
            rows.append(
                {
                    "study": "GSE214411",
                    "cell": cell,
                    "control_set": arm,
                    "affected_samples": 6,
                    "control_samples": n,
                    "gene": gene,
                    "log2": w.logFC,
                    "fold": 2**w.logFC,
                    "source_p": w["P.Value"],
                    "source_adjusted_p": w["adj.P.Val"],
                }
            )
    return table("state_comparators", rows)


def secondary_leads():
    """Titles and generated summaries only. No inference about study findings."""
    keys = [
        k
        for k, v in CONTEXT_PINS["added"].items()
        if v.get("type") == "secondary_index"
    ]
    records = set()
    hits = []
    gsh = re.compile(
        r"\bGSH\b|glutathione|GSSG|GCLC|GCLM|glutamylcysteine", re.IGNORECASE
    )
    later = re.compile(
        r"washout|wash.out|removal|recover|withdraw|pulse.chase|repleni|resynthe|repleti",
        re.IGNORECASE,
    )
    combined = []
    for k in keys:
        for r in json.loads(source(k).read_text()):
            code = r["pmcid"]
            require(
                code not in records and re.fullmatch(r"PMC[0-9]+", code),
                "Review article index",
            )
            records.add(code)
            text = r["title"] + " " + r["summary"]
            if gsh.search(text):
                hits.append(code)
                if later.search(text):
                    combined.append(code)
    report(
        "secondary_leads",
        {
            "files": len(keys),
            "unique_ids": len(records),
            "GSH_pattern": len(hits),
            "both_patterns": sorted(combined),
            "scope": "Triage only. Generated summaries can contain errors or omit experiments. The index overlaps the earlier archived titles.",
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch", action="store_true", help="Download missing pinned sources"
    )
    args = parser.parse_args()
    verify(args.fetch)
    lining()
    broad()
    check_ions()
    secondary_leads()
    print("Rebuilt stromal cell-state checks and ovarian fluid coverage.")


if __name__ == "__main__":
    main()
