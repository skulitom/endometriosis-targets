"""Stratify uterine comparisons by phase and processing. Study protein ranks for context."""

from __future__ import annotations

import csv
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from glutathione import arrays, reference
from glutathione.io import source

from .contrasts import CORE, IDENTITY, SUBS, two
from .io import report, require, table
from .lesions import data
from .staining import collapse, hpa25, signatures


def shared_array():
    """Reuse validated metadata and align the broader set of annotated S4 genes."""
    control, current, retained = reference.load()
    p = data()[0]
    mapping = {
        k: v
        for k, v in arrays.annotation("GSE7305_family.soft.gz").items()
        if v in p.index
    }
    s = pd.read_csv(
        source("b191_gse51981_scan_dates_20261026.csv"), keep_default_na=False
    ).set_index("gsm")
    rows = {}
    with source("gse51981_matrix.txt").open("rt", encoding="utf8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for line in reader:
            if line and line[0] == "!series_matrix_table_begin":
                break
        first, *names = next(reader)
        require(
            first == "ID_REF"
            and len(names) == len(set(names)) == 148
            and set(names) == set(s.index),
            "Review expression columns",
        )
        for line in reader:
            if not line:
                continue
            if line[0] == "!series_matrix_table_end":
                break
            if line[0] in mapping:
                require(
                    line[0] not in rows and len(line) == 149, "Unexpected platform row"
                )
                rows[line[0]] = np.asarray(line[1:], float)
        else:
            raise ValueError("Missing end of matrix")
    require(set(rows) == set(mapping), "Missing probes")
    x = pd.DataFrame(rows, index=names)
    s = s.loc[names].copy()
    s["date"] = s.scan_date
    s["year"] = s.scan_date.str[:4]
    s["overlap"] = s.index.isin(control.index[control.overlap])
    targets = {k: v for k, v in retained.items() if v in SUBS}
    require(
        len(targets) == 6
        and np.isfinite(x.values).all()
        and (x.loc[control.index, list(targets)] == current[list(targets)]).all(
            axis=None
        )
        and all(targets[k] == mapping[k] for k in targets),
        "Check probe mappings against core analysis",
    )
    genes = x.T.groupby(pd.Series(mapping), sort=True).median().T
    require(
        genes.index.equals(s.index) and set(CORE) <= set(genes),
        "Incomplete profile matrix",
    )
    return s, x, targets, genes


def estimate(m, features, block):
    """Only supported phase × scan strata. Always case minus pathology-negative."""
    require(
        m.index.is_unique
        and m.index.equals(features.index)
        and np.isfinite(features.values).all()
        and set(m.group) == {"endometriosis", "normal"}
        and block in {"date", "year"}
        and m.phase.isin(["PE", "ESE", "MSE"]).all(),
        "Incompatible matched groups",
    )
    differences = []
    sizes = []
    phases = []
    for (_, phase), u in m.groupby([block, "phase"]):
        a = u.group.eq("endometriosis")
        if not a.any() or a.all():
            continue
        x = features.loc[u.index]
        differences.append(x.loc[a].mean(axis=0) - x.loc[~a].mean(axis=0))
        sizes.append((int(a.sum()), int((~a).sum())))
        phases.append(phase)
    require(len(sizes) > 0, "No comparable strata")
    d = np.array(differences)
    nt, nc = np.asarray(sizes).T
    weights = {
        "sample count": nt + nc,
        "equal strata": np.ones(len(nt)),
        "effective information": nt * nc / (nt + nc),
    }
    return (
        {
            k: pd.Series(np.average(d, axis=0, weights=v), index=features.columns)
            for k, v in weights.items()
        },
        nt,
        nc,
        phases,
    )


def by_disease(s, x, targets, genes):
    probes = {k: [q for q, g in targets.items() if g == k] for k in SUBS}
    both = genes[SUBS].join(x[list(targets)])
    result = []
    for overlap in [False, True]:
        for block in ["date", "year"]:
            u = s[
                s.phase.isin(["PE", "ESE", "MSE"])
                & s.group.isin(["normal", "endometriosis"])
                & (~s.overlap | overlap)
            ]
            vals, a, b, phase = estimate(u, both.loc[u.index], block)
            for key, row in vals.items():
                pairs = np.array(
                    [(row[c], row[m]) for c, m in product(*probes.values())]
                )
                ratios = pairs[:, 1] - pairs[:, 0]
                out = two(*row[SUBS])
                result.append(
                    {
                        "include_GSE4888_overlap": overlap,
                        "scan_block": block,
                        "weight": key,
                        "strata": len(a),
                        "phases": ",".join(sorted(set(phase))),
                        "affected": a.sum(),
                        "control": b.sum(),
                        "one_small_arm": int((np.minimum(a, b) == 1).sum()),
                        **out,
                        "probe_pairs": len(pairs),
                        "probe_both_directions": (
                            (pairs[:, 0] < 0) & (pairs[:, 1] > 0)
                        ).sum(),
                        "probe_C_low": 2 ** pairs[:, 0].min(),
                        "probe_C_high": 2 ** pairs[:, 0].max(),
                        "probe_M_low": 2 ** pairs[:, 1].min(),
                        "probe_M_high": 2 ** pairs[:, 1].max(),
                        "probe_relative_low": 2 ** ratios.min(),
                        "probe_relative_high": 2 ** ratios.max(),
                    }
                )
    table("uterine_diagnosis", result)


def phase_changes(s, genes):
    m = s[(s.group == "normal") & ~s.overlap]
    require(len(m) == 27, "Check previously selected controls")
    phase = pd.Series(
        reference.change(reference.prepared(m, genes.loc[m.index], "year")),
        index=genes.columns,
    )
    require(np.isfinite(phase).all(), "Missing phase change")
    return phase


def ranked_background(phase):
    p = data()[0].loc[phase.index]
    hpa = signatures(collapse(hpa25()))
    rows = []
    for name in SUBS:
        require(p.at[name, "gene_id"] == IDENTITY[name][0], "Gene ID")
        z = phase.loc[name]
        obs = p.at[name, "log2FC"]
        for label, subset in [
            ("cycle only", set(p.gene_id)),
            ("same staining", hpa[name, "same staining"]),
            (
                "same staining and reliability",
                hpa[name, "same staining and reliability"],
            ),
        ]:
            pool = p[p.gene_id.isin(subset) & ~p.index.isin(CORE)]
            distance = (phase.loc[pool.index] - z).abs()
            require(len(pool) > 0 and distance.index.is_unique, "Unexpected overlap")
            for kind, radius in [
                ("within log2 distance", k) for k in [0.25, 0.5, 1]
            ] + [("nearest", n) for n in [25, 100, 200] if n <= len(pool)]:
                boundary = (
                    radius
                    if kind == "within log2 distance"
                    else distance.nsmallest(int(radius)).max()
                )
                sel = distance[distance <= boundary].index
                changes = pool.loc[sel, "log2FC"]
                extreme = changes < obs if name == "GCLC" else changes > obs
                rows.append(
                    {
                        "target": name,
                        "matching": label,
                        "available": len(pool),
                        "selection": kind,
                        "requested": radius,
                        "within": len(sel),
                        "target_cycle_log2": z,
                        "max_cycle_distance": distance.loc[sel].max(),
                        "cycle_min": phase.loc[sel].min(),
                        "cycle_max": phase.loc[sel].max(),
                        "target_protein_fold": 2**obs,
                        "median_protein_fold": 2 ** changes.median(),
                        "more_extreme_direction": "lower"
                        if name == "GCLC"
                        else "higher",
                        "more_extreme": extreme.sum(),
                        "fraction_more_extreme": extreme.mean(),
                    }
                )
    table("cycle_matched", rows)
    keep = p.index.difference(CORE)
    report(
        "cycle_match_check",
        {
            "RNA_mapped_S4": len(p),
            "core_genes_removed": len(CORE),
            "matched_by": "exact annotated symbol after the shared probe mapping",
            "phase_model": "secretory minus proliferative in pathology-negative lining, two scan years",
            "cycle_RNA_vs_lesion_protein_spearman_outside_core": float(
                spearmanr(phase.loc[keep], p.loc[keep, "log2FC"]).statistic
            ),
            "meaning": "Descriptive ranks with variable support. Different studies and analytes. No adjustment of protein values for a participant's phase.",
        },
    )


def main():
    s, x, targets, genes = shared_array()
    by_disease(s, x, targets, genes)
    ranked_background(phase_changes(s, genes))
