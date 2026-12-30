"""Timed human epithelial organoid RNA. The initial change is hormone withdrawal."""

import re
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from .contrasts import CORE
from .io import expect, report, require, source, table

STAGES = [
    "pre-differentiation",
    "P4 differentiation",
    "withdrawal 24 h",
    "withdrawal 48 h",
    "after breakdown 24 h",
    "E2 differentiation 24 h",
    "E2 differentiation 48 h",
]
CONDITIONS = [
    "tp0_NB_NH",
    "tp1_NB_H",
    "tp2_NB_H",
    "tp3_NB_H",
    "tp4_B_H",
    "tp5_B_H",
    "tp6_B_H",
]


def recover_contrasts(y, reference=1):
    """From each group minus mean of others to each group minus a fixed reference."""
    y = np.asarray(y, float)
    require(
        y.ndim == 2
        and y.shape[0] > 0
        and y.shape[1] > 1
        and np.isfinite(y).all()
        and isinstance(reference, (int, np.integer))
        and 0 <= reference < y.shape[1],
        "Need one contrast per stage",
    )
    k = y.shape[1]
    require(np.max(np.abs(y.sum(axis=1))) < 1e-9, "Incompatible contrast family")
    return (y - y[:, reference, None]) * (k - 1) / k


def study_design():
    expect(
        "IVMC.txt",
        "Nikolakopoulou",
        "epithelial cell transitions",
        "10.1016/j.stem.2026.04.005",
    )
    expect(
        "IVMC_params.txt",
        'tp1 = "P4-diff", tp2 = "Horm Withdr 24h"',
        'tp3 = "Horm Withdr 48h", tp4 = "Post-breakdown 24h"',
    )
    text = source("IVMC_method.txt").read_text()
    expect(
        "IVMC_method.txt",
        "n=6 independent organoid lines",
        "minsamples <- 6",
        "mincpm <- 1",
        "model.matrix(~donor +group, data = counts.all.asDGEList$samples)",
        "model.matrix(~donor +group, data = counts.sel_IVMC.asDGEList$samples)",
        "only one design matrix for Figures: 1F, S3A, S3C, S3F, S3I",
        "glmQLFit(counts.sel_IVMC.asDGEList, design)",
        "fit_all <- glmQLFit(counts.all.asDGEList, design_all)",
        "FDR < 0.05 & logFC > 2.0",
        "FDR < 0.05 & logFC < -2.0",
    )
    # Read the printed sample inventory as inert text. Check every line has the same 19 states.
    html = source("IVMC_design.txt").read_text()
    inventory = re.findall(r"&quot;(B\d+)_(tp\d_N?B_N?H)&quot;", html)[:114]
    donors = {k for k, _ in inventory}
    all_states = ["tp0_NB_NH"] + [
        f"tp{j}_{b}_{h}"
        for j in range(1, 7)
        for b in (["NB"] if j < 4 else ["B", "NB"])
        for h in ["H", "NH"]
    ]
    require(
        len(donors) == 6
        and len(inventory) == len(set(inventory)) == 114
        and set(inventory) == set(product(donors, all_states)),
        "Unbalanced organoid coverage",
    )
    for j in range(7):
        part = text.split(f"contrast_{j} <-", 1)[1].split("\ncontrast_", 1)[0]
        parts = re.findall(r'colnames\(design\) == "(tp\d_N?B_N?H)"', part)
        require(
            sorted(parts) == sorted(CONDITIONS[1:])
            and (j == 0 or parts[0] == CONDITIONS[j])
            and part.count("1/6") == (5 if j else 1),
            "Check time-versus-others contrast",
        )
    checks = {
        "3A": ["tp1_NB_H", "tp1_NB_NH"],
        "3C": ["tp3_NB_H", "tp1_NB_H", "tp3_NB_NH", "tp1_NB_NH"],
        "1F": ["tp4_B_H", "tp4_NB_H"],
        "3F": ["tp4_B_H", "tp4_B_NH"],
        "3I": ["tp6_B_H", "tp6_B_NH"],
    }
    for key, names in checks.items():
        pat = r"qlf_" + key + r"\s*<-\s*glmQLFTest\(fit_all,.*"
        line = re.findall(pat, text)
        require(
            len(line) == 1
            and re.findall(r'colnames\(design_all\) == "(tp\d_N?B_N?H)"', line[0])
            == names
            and line[0].count(" - ") == len(names) - 1,
            "Unexpected comparison definition",
        )
    return len(donors)


def read(key):
    d = pd.read_csv(
        source("IVMC_" + key + ".tsv"), sep="\t", keep_default_na=False
    ).set_index("genes")
    n = 16451 if key.startswith("tp") else 17438
    require(
        len(d) == n
        and d.index.is_unique
        and all(g in d.index for g in CORE)
        and np.isfinite(d[["logFC", "F", "logCPM", "PValue", "FDR"]]).all(axis=None),
        "Unexpected gene or statistic",
    )
    err = (false_discovery_control(d.PValue) - d.FDR).abs().max()
    require(err < 1e-12, "Source adjustment changed")
    if not key.startswith("tp"):
        check = np.where(
            (d.FDR < 0.05) & (d.logFC > 2),
            "Up",
            np.where((d.FDR < 0.05) & (d.logFC < -2), "Down", "Not Sig"),
        )
        require(np.array_equal(d.sig, check), "Review the additional figure thresholds")
    return d, err


def main():
    n = study_design()
    tags = [f"tp{j}" for j in range(7)] + ["3A", "3C", "1F", "3F", "3I"]
    raw = {k: read(k) for k in tags}
    tables = {k: t for k, (t, _) in raw.items()}

    def combine(keys, col):
        z = pd.concat([tables[k][col] for k in keys], axis=1)
        require(z.notna().all(axis=None), "Unaligned genes")
        return z

    for keys in [tags[:7], tags[7:]]:
        means = combine(keys, "logCPM").values
        require(np.ptp(means, axis=1).max() < 1e-9, "Unexpected fit change")
    timed = combine(tags[:7], "logFC")
    shifted = recover_contrasts(timed.values)
    # Reconstruct the original estimands over the entire common gene set.
    predicted = shifted - (shifted.sum(axis=1, keepdims=True) - shifted) / 6
    require(
        np.max(np.abs(predicted - timed.values)) < 1e-10,
        "Contrast reconstruction failed",
    )
    focus = pd.DataFrame(shifted, index=timed.index).loc[CORE]
    times = []
    for gene in CORE:
        for j, label in enumerate(STAGES):
            s = tables[f"tp{j}"].loc[gene]
            times.append(
                {
                    "gene": gene,
                    "organoid_lines": n,
                    "stage": j,
                    "label": label,
                    "withdrawal_hours": {2: 24, 3: 48}.get(j),
                    "additional_stage_after_withdrawal": j > 3,
                    "versus_other_six_log2": s.logFC,
                    "versus_other_six_BH": s.FDR,
                    "relative_to_P4_log2": focus.at[gene, j],
                    "relative_to_P4_fold": 2 ** focus.at[gene, j],
                    "relative_to_P4_BH": None,
                }
            )
    table("organoid_stages", times)
    controlled = []
    for k, label in [
        ("3A", "P4 stage vs parallel no-hormone"),
        ("3C", "change to 48 h vs parallel change"),
        ("derived", "48 h vs parallel no-hormone"),
        ("1F", "additional breakdown vs no breakdown"),
        ("3F", "after breakdown vs parallel no-hormone"),
        ("3I", "E2 48 h vs parallel no-hormone after breakdown"),
    ]:
        for g in CORE:
            r = None if k == "derived" else tables[k].loc[g]
            val = (
                (tables["3A"].at[g, "logFC"] + tables["3C"].at[g, "logFC"])
                if r is None
                else r.logFC
            )
            controlled.append(
                {
                    "gene": g,
                    "organoid_lines": n,
                    "source": k,
                    "contrast": label,
                    "additional_conditions": k in ["1F", "3F", "3I"],
                    "log2": val,
                    "fold": 2**val,
                    "source_p": None if r is None else r.PValue,
                    "source_BH": None if r is None else r.FDR,
                    "source_plot_filter_pass": None
                    if r is None
                    else r.sig != "Not Sig",
                }
            )
    table("organoid_control", controlled)
    report(
        "organoid_check",
        {
            "doi": "10.1016/j.stem.2026.04.005",
            "study": "Nikolakopoulou et al., 2026",
            "setting": "Human endometrial epithelial organoids under a hormone schedule",
            "withdrawal": "Hormonal only. Study timing does not establish a ferroptotic exposure or biochemical washout.",
            "organoid_lines": n,
            "time_model_profiles": 7 * n,
            "full_model_profiles": 19 * n,
            "time_model_genes": len(timed),
            "full_model_genes": len(tables["3C"]),
            "maximum_BH_difference": float(max(err for _, err in raw.values())),
            "maximum_absolute_contrast_sum": float(np.max(np.abs(timed.sum(axis=1)))),
            "maximum_reconstruction_error": float(
                np.max(np.abs(predicted - timed.values))
            ),
            "method": "Time estimates use six-sevenths of differences in time-versus-rest coefficients. The full model adjusts for the parallel no-hormone change to 48 h.",
            "note": "Source 3A prose and code differ. Use the explicit NB_H vs NB_NH coding. Figure labels also require absolute log2 fold greater than 2.",
            "per_line_estimates_available": False,
            "confirmed_healthy_control": False,
            "glutathione_concentration_measured": False,
            "production_rate": None,
            "post_ferroptosis_GSH_recovery": None,
            "extrapolate_to_lesions": False,
        },
    )
