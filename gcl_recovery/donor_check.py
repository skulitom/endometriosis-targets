"""Assess what pooled RNA and actual contributing cell numbers can determine."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, norm

from glutathione import io as prior

from .allocation import can_all_be_lower, fraction_range, signal_range
from .contrasts import CORE
from .donor_matching import analyze as shared_background
from .donor_sensitivity import ovarian_groups, validate_sites, weighting
from .io import DONOR_PINS, expect, fetch, report, require, source, table, verify_note
from .mixing import read

CLASSES = ["Stromal", "Epithelial"]
LESIONS = ["EcP", "EcO"]
CONTROLS = ["Ctrl", "EuE"]
FLOORS = [1, 10, 50]
DIMS = ["tissue", "cell_type"]
SCALE = 8855


def verify(download):
    for name in ["DONOR_NOTE", "SCALING_NOTE", "MATCHING_NOTE", "WEIGHT_NOTE"]:
        verify_note(name)
    for key, sha in DONOR_PINS["reuse"].items():
        require(prior.validate(key)["sha256"] == sha, "Check RNA input")
        (prior.fetch if download else prior.source)(key)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch if download else source, DONOR_PINS["added"]))


def audit_counts(data):
    expect(
        "ge_method.txt",
        "GSE179640",
        "104,343",
        "nCount_RNA <= 100000",
        "common <- Reduce(intersect, lapply(qc_counts, rownames))",
        "8855 in the original run",
        'normalization.method = "LogNormalize", scale.factor = med_umi',
    )
    expect(
        "ge_readme.txt",
        "Main Dataset: GSE179640",
        "Peritoneal endometriosis / ectopic lesion",
        "A paired pseudobulk comparison of stromal cells between EcP and EuE",
        "eight patients with paired EcP and EuE samples",
    )
    d = pd.read_csv(source("ge_composition.csv"))
    require(
        len(d) == 177
        and not d.isna().any(axis=None)
        and not d.duplicated(["patient_id", *DIMS]).any()
        and d.patient_id.nunique() == 14
        and d.cell_count.sum() == 104343
        and d.cell_count.gt(0).all()
        and pd.api.types.is_integer_dtype(d.cell_count)
        and d.groupby("patient_id").condition.nunique().eq(1).all()
        and set(d.condition) == {"Endometriosis", "Control"}
        and d.tissue.eq("Ctrl").equals(d.condition.eq("Control"))
        and d.groupby(["patient_id", "tissue"])
        .cell_count.transform("sum")
        .equals(d.total_cells)
        and (d.cell_count / d.total_cells - d.proportion).abs().max() < 1e-12
        and (100 * d.proportion - d.percentage).abs().max() < 1e-11,
        "Inconsistent composition table",
    )
    n = d.groupby(DIMS).cell_count.sum()
    reference = data.groupby(DIMS).cells.first()
    require(
        len(n) == 30 and (n - reference).abs().eq(0).all(),
        "Different pooled cell totals",
    )
    paired = pd.read_csv(source("ge_pairing.csv"))
    contributors = set(d.loc[d.tissue.eq("EcP"), "patient_id"])
    correct = d[d.tissue.isin(["EcP", "EuE"]) & d.patient_id.isin(contributors)]

    def tidy(f):
        return f.sort_values(["patient_id", *DIMS]).reset_index(drop=True)

    require(
        len(contributors) == 8 and tidy(correct).equals(tidy(paired)),
        "Mismatched paired subset",
    )
    p = paired.pivot(
        index=["tissue", "patient_id"], columns="cell_type", values="percentage"
    ).fillna(0)
    given = pd.read_csv(source("ge_means.csv")).set_index("cell_type")
    a = p.loc["EcP"].mean()
    b = p.loc["EuE"].mean()
    err = max(
        (given.mean_EcP - a).abs().max(),
        (given.mean_EuE - b).abs().max(),
        (given.mean_difference - (a - b)).abs().max(),
    )
    require(
        len(given) == 6
        and set(given.index) == set(a.index)
        and given.n_patients.eq(8).all()
        and err < 1e-9,
        "Unexpected paired cell composition",
    )
    caps = {
        (t, c): g.set_index("patient_id").cell_count.to_dict()
        for (t, c), g in d.groupby(DIMS)
    }
    audit = {
        "cells": int(d.cell_count.sum()),
        "donor_codes": d.patient_id.nunique(),
        "verified_tissue_class_sums": len(n),
        "sample_groups": len(d[["patient_id", "tissue"]].drop_duplicates()),
        "paired_peritoneal_codes": len(contributors),
        "largest_paired_composition_error_pp": err,
    }
    return caps, audit


def coverage(caps):
    result = []
    mix = []
    for t in LESIONS + CONTROLS:
        a, b = [caps[t, c] for c in CLASSES]
        people = set(a) | set(b)
        both = set(a) & set(b)
        require(
            len(people)
            == len(set().union(*(set(v) for (k, c), v in caps.items() if k == t))),
            "Check donors without both classes",
        )
        fractions = [b.get(i, 0) / (a.get(i, 0) + b.get(i, 0)) for i in sorted(people)]
        mix.append(
            {
                "tissue": t,
                "people_with_either_class": len(people),
                "people_with_both": len(both),
                "stromal_cells": sum(a.values()),
                "epithelial_cells": sum(b.values()),
                "pooled_epithelial_percent": 100
                * sum(b.values())
                / (sum(a.values()) + sum(b.values())),
                "equal_donor_epithelial_percent": 100 * np.mean(fractions),
                "equal_donor_both_classes_only_percent": 100
                * np.mean([b[i] / (a[i] + b[i]) for i in sorted(both)]),
            }
        )
        for cls in CLASSES:
            n = caps[t, cls]
            for floor in FLOORS:
                counts = np.array([x for x in n.values() if x >= floor], dtype=float)
                result.append(
                    {
                        "tissue": t,
                        "class": cls,
                        "at_least_cells": floor,
                        "contributing_codes": len(counts),
                        "cells": int(sum(counts)),
                        "retained_cell_fraction": sum(counts) / sum(n.values()),
                        "inverse_concentration": 1
                        / np.sum((counts / counts.sum()) ** 2)
                        if len(counts)
                        else None,
                    }
                )
    table("donor_mix", mix)
    table("donor_coverage", result)


def stromal():
    d = pd.read_csv(source("ge_stromal.csv"), keep_default_na=False, na_values=["NA"])
    sig = pd.read_csv(source("ge_subset.csv"), keep_default_na=False, na_values=["NA"])
    adj = d.dropna(subset=["padj"])
    keep = d[d.padj.lt(0.05) & d.log2FoldChange.abs().ge(1)]
    require(
        len(d) == 21099
        and d.gene.is_unique
        and d.gene.notna().all()
        and len(sig) == 810
        and keep.set_index("gene")
        .sort_index()
        .equals(sig.set_index("gene").sort_index())
        and sig.log2FoldChange.gt(0).sum() == 614
        and d.lfcSE.gt(0).all()
        and np.isfinite(
            d[["stat", "log2FoldChange", "baseMean", "lfcSE", "pvalue"]]
        ).all(axis=None),
        "Stromal gene summary inconsistent",
    )
    require(
        (d.log2FoldChange / d.lfcSE - d.stat).abs().max() < 1e-9
        and (d.pvalue - 2 * norm.sf(d.stat.abs())).abs().max() < 1e-9
        and (adj.padj - false_discovery_control(adj.pvalue)).abs().max() < 1e-9,
        "Check stromal statistics",
    )
    q = d.set_index("gene").loc[CORE]
    out = []
    for g, v in q.iterrows():
        gap = norm.ppf(0.975) * v.lfcSE
        out.append(
            {
                "study": "GSE179640",
                "contrast": "EcP vs EuE",
                "class": "stromal",
                "source_pairs": 8,
                "gene": g,
                "log2": v.log2FoldChange,
                "fold": 2**v.log2FoldChange,
                "SE": v.lfcSE,
                "pointwise_low": 2 ** (v.log2FoldChange - gap),
                "pointwise_high": 2 ** (v.log2FoldChange + gap),
                "source_p": v.pvalue,
                "source_BH": v.padj,
            }
        )
    table("donor_stromal", out)
    return {
        "stromal_genes": len(d),
        "stromal_adjusted": len(adj),
        "stromal_selected_copy_verified": len(sig),
    }


def calibration(d):
    k = np.rint(d.cells * d.detection).astype(int)
    h = d.mean_expression
    v = h[k > 0] / d.loc[k > 0, "detection"]
    lower, upper = np.log1p(SCALE / 100000), np.log1p(SCALE)
    require(
        k.eq(0).equals(h.eq(0)) and v.between(lower, upper).all(),
        "Detection and mean incompatible with log scale",
    )
    z = d[k == 1]
    out = []
    for scale, kind in product([SCALE, 10000], ["all", "positive only"]):
        y = z.mean_expression * z.cells if kind == "all" else z.mean_expression
        implied = scale / np.expm1(y)
        hits = (implied - implied.round()).abs() <= 1e-6
        out.append(
            {
                "assumed_scale": scale,
                "assumed_mean_over": kind,
                "one_detection_rows": len(z),
                "near_integer": int(hits.sum()),
                "fraction_near_integer": hits.mean(),
                "compatible_with_upper_limit": int((implied <= 100000 + 1e-6).sum()),
            }
        )
    table("donor_scale", out)
    return {
        "all_records": len(d),
        "zero_detections": int((k == 0).sum()),
        "possible_positive_minimum": lower,
        "possible_positive_maximum": upper,
        "observed_minimum_per_detection": v.min(),
        "observed_maximum_per_detection": v.max(),
        "export_code_verified": False,
        "original_individual_counts_refit": False,
    }


def measurements(data):
    out = {}
    for (site, cell), z in data[
        data.cell_type.isin(CLASSES) & data.tissue.isin(LESIONS + CONTROLS + ["EcPA"])
    ].groupby(DIMS):
        frame = (
            z.set_index("gene")[["cells", "detection", "mean_expression"]]
            .copy()
            .sort_index()
        )
        frame["positive"] = np.rint(frame.cells * frame.detection).astype(int)
        frame["fraction"] = frame.positive / frame.cells
        frame["sum"] = frame.mean_expression * frame.cells
        frame["per_detection"] = frame["sum"] / frame.positive.replace(0, np.nan)
        require(
            frame.index.is_unique
            and set(CORE) <= set(frame.index)
            and frame.loc[CORE, "positive"].gt(0).all(),
            "Coverage of gene and cell classes",
        )
        out[site, cell] = frame
    return out


def decompose(x, y):
    require(x.index.equals(y.index), "Reference alignment")
    mean = x.mean_expression / y.mean_expression.replace(0, np.nan)
    detect = x.fraction / y.fraction.replace(0, np.nan)
    intensity = x.per_detection / y.per_detection
    ok = (x.positive > 0) & (y.positive > 0)
    require(
        np.isfinite([mean[ok], detect[ok], intensity[ok]]).all()
        and np.allclose((intensity * detect)[ok], mean[ok], rtol=1e-10, atol=1e-12),
        "Factorization",
    )
    return pd.DataFrame(
        {
            "mean_ratio": mean,
            "detection_ratio": detect,
            "per_detection_ratio": intensity,
        }
    )


def matched(data):
    out = []
    rank = []
    for site, ref, cell in product(LESIONS, CONTROLS, CLASSES):
        x = data[site, cell]
        y = data[ref, cell]
        d = decompose(x, y)
        base = y.drop(index=CORE)
        positive = base[base.positive.gt(0)]
        control = np.log2(positive[["mean_expression", "fraction"]])
        for gene in CORE:
            a = x.loc[gene]
            b = y.loc[gene]
            val = d.loc[gene]
            tag = {"lesion": site, "reference": ref, "class": cell, "gene": gene}
            out.append(
                {
                    **tag,
                    "lesion_cells": int(a.cells),
                    "reference_cells": int(b.cells),
                    "lesion_detections": int(a.positive),
                    "reference_detections": int(b.positive),
                    "lesion_signal_per_detection": a.per_detection,
                    "reference_signal_per_detection": b.per_detection,
                    **val.to_dict(),
                }
            )
            dist = (
                (control - np.log2(b[["mean_expression", "fraction"]]))
                .abs()
                .max(axis=1)
            )
            for tol in [0.1, 0.25, 0.5]:
                match = d.loc[dist.index[dist.le(tol)]]
                paired = match.dropna(subset=["per_detection_ratio"])
                row = {
                    **tag,
                    "log2_tolerance": tol,
                    "reference_matches": len(match),
                    "matches_with_lesion_detection": len(paired),
                    "undetected_in_lesion": int(match.per_detection_ratio.isna().sum()),
                }
                for key in ["mean_ratio", "detection_ratio", "per_detection_ratio"]:
                    v = match[key].dropna()
                    row[key + "_below"] = int(v.lt(val[key]).sum())
                    row[key + "_ties"] = int(v.eq(val[key]).sum())
                    row[key + "_percent_below"] = (
                        100 * v.lt(val[key]).mean() if len(v) else None
                    )
                    row[key + "_median"] = v.median() if len(v) else None
                row["higher_detection_lower_mean"] = int(
                    ((match.detection_ratio > 1) & (match.mean_ratio < 1)).sum()
                )
                rank.append(row)
    table("donor_components", out)
    table("donor_background", rank)


def choose(caps, site, ref, cls, floor, group):
    def at(t, c):
        return {person for person, n in caps[t, c].items() if n >= floor}

    left = at(site, cls)
    right = at(ref, cls)
    if group == "separate groups":
        return left, right
    require(
        ref == "EuE" and group in {"paired class", "paired both classes"},
        "Incorrect paired design",
    )
    ids = left & right
    if group == "paired both classes":
        for c in CLASSES:
            ids &= at(site, c) & at(ref, c)
    return ids, ids


def calc_bounds(cap, selected, record):
    k, total = int(record.positive), record["sum"]
    require(sum(cap.values()) == record.cells, "Incorrect pooled size")
    return {
        "detection": fraction_range(cap, selected, k),
        "signal_relaxed": signal_range(cap, selected, k, total),
        "signal_scale": signal_range(
            cap,
            selected,
            k,
            total,
            lower=np.log1p(SCALE / 100000),
            upper=np.log1p(SCALE),
        ),
    }


def compare(caps, data):
    bounds = []
    paired = []
    joint = []
    for site, ref, floor in product(LESIONS, CONTROLS, FLOORS):
        groups = ["separate groups"] + (
            ["paired class", "paired both classes"] if ref == "EuE" else []
        )
        for group in groups:
            for cls in CLASSES:
                a, b = caps[site, cls], caps[ref, cls]
                l, r = choose(caps, site, ref, cls, floor, group)
                for gene in CORE:
                    tag = {
                        "lesion": site,
                        "reference": ref,
                        "selection": group,
                        "class": cls,
                        "minimum_cells": floor,
                        "gene": gene,
                        "lesion_codes": len(l),
                        "reference_codes": len(r),
                    }
                    x = data[site, cls].loc[gene]
                    y = data[ref, cls].loc[gene]
                    if not l or not r:
                        bounds.extend(
                            {**tag, "measure": w, "direction": "insufficient coverage"}
                            for w in ["detection", "signal_relaxed", "signal_scale"]
                        )
                        continue
                    ex = calc_bounds(a, l, x)
                    ey = calc_bounds(b, r, y)
                    for key in ex:
                        low = ex[key][0] - ey[key][1]
                        high = ex[key][1] - ey[key][0]
                        require(low <= high, "Invalid interval")
                        bounds.append(
                            {
                                **tag,
                                "measure": key,
                                "direction": "lower"
                                if high < 0
                                else "higher"
                                if low > 0
                                else "either sign"
                                if low < 0 < high
                                else "includes zero",
                                "lesion_low": float(ex[key][0]),
                                "lesion_high": float(ex[key][1]),
                                "reference_low": float(ey[key][0]),
                                "reference_high": float(ey[key][1]),
                                "difference_low": float(low),
                                "difference_high": float(high),
                            }
                        )
                    if group == "paired both classes":
                        kx, ky = int(x.positive), int(y.positive)
                        paired.append(
                            {
                                **tag,
                                "all_strictly_lower_possible": can_all_be_lower(
                                    a, b, l, kx, ky
                                ),
                                "all_strictly_higher_possible": can_all_be_lower(
                                    b, a, l, ky, kx
                                ),
                            }
                        )
    df = table("donor_bounds", bounds)
    table("donor_pair_directions", paired)
    for (site, ref, design, floor, measure), group in df[
        df.gene.isin(CORE[:2])
    ].groupby(["lesion", "reference", "selection", "minimum_cells", "measure"]):
        require(len(group) == 4, "Review joint comparison")
        result = {
            "lesion": site,
            "reference": ref,
            "selection": design,
            "minimum_cells": floor,
            "measure": measure,
        }
        if group.direction.eq("insufficient coverage").any():
            joint.append({**result, "class_coverage": False})
            continue
        for title, c, m in [
            ("C_lower_M_higher", -1, 1),
            ("C_higher_M_lower", 1, -1),
            ("both_lower", -1, -1),
            ("both_higher", 1, 1),
        ]:
            direction = dict(zip(CORE[:2], [c, m], strict=True))
            can = []
            must = []
            for z in group.itertuples():
                sign = direction[z.gene]
                edge = [sign * z.difference_low, sign * z.difference_high]
                can.append(max(edge) > 0)
                must.append(min(edge) > 0)
            result[title + "_compatible"] = all(can)
            result[title + "_required"] = all(must)
        joint.append({**result, "class_coverage": True})
    table("donor_joint", joint)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch", action="store_true", help="Get missing pinned sources"
    )
    args = parser.parse_args()
    verify(args.fetch)
    data = read()
    caps, counts = audit_counts(data)
    validate_sites(caps)
    coverage(caps)
    audit = {**counts, **stromal(), **calibration(data)}
    d = measurements(data)
    matched(d)
    compare(caps, d)
    weighting(caps, d)
    ovarian_groups()
    shared_background(d, CLASSES, decompose)
    report(
        "donor_audit",
        {
            **audit,
            "same_study": "GSE179640",
            "independent_replication": False,
            "withdrawal_data": False,
            "kinetic_inference": False,
            "limits": "Donor weighting bounds condition on contributor sizes and pooled marginal signals. They are not confidence intervals or observed patient outcomes.",
        },
    )
    print("Checked donor contributions and marginal compatibility in GSE179640.")


if __name__ == "__main__":
    main()
