"""Ion mass and annotation coverage within processed human follicular-fluid data."""

import re
from itertools import product

import numpy as np
from scipy.stats import false_discovery_control, spearmanr, ttest_ind

from glutathione.scores import median_ratios

from .follicular import FORMULAS, PRODUCT, load, measures
from .io import report, require, table

TARGETS = {
    "glutamate": (
        "C5H9NO4",
        ("DL-Glutamate", "L-Glutamate", "Glutamate", "L-Glutamic acid"),
    ),
    "glycine": ("C2H5NO2", ("Glycine",)),
    "cysteine": ("C3H7NO2S", ("Cysteine", "L-Cysteine", "DL-Cysteine")),
    "cystine": ("C6H12N2O4S2", ("Cystine", "L-Cystine", "DL-Cystine")),
    "GCL product": (FORMULAS["GCL product"], (PRODUCT,)),
    "GSH": (FORMULAS["GSH"], ("Glutathione", "GSH", "Reduced glutathione")),
    "GSSG": (
        FORMULAS["GSSG"],
        ("Glutathione disulfide", "GSSG", "Oxidized glutathione"),
    ),
}
MASS = {
    "C": 12.0,
    "H": 1.00782503223,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "S": 31.9720711744,
}
PROTON = 1.007276466621


def mz(formula, charge):
    parts = re.findall(r"([A-Z])([0-9]*)", formula)
    require(
        charge in [-2, -1, 1, 2]
        and parts
        and "".join(k + n for k, n in parts) == formula
        and len({k for k, _ in parts}) == len(parts)
        and all(k in MASS and n != "0" for k, n in parts),
        "Review formula and charge",
    )
    neutral = sum(MASS[k] * int(n or "1") for k, n in parts)
    return (neutral + charge * PROTON) / abs(charge)


def audit(d, orig):
    require(
        np.isfinite(d.opt_global_mass_to_charge).all()
        and d.opt_global_mass_to_charge.gt(0).all(),
        "Invalid mass",
    )
    for i, a in enumerate(orig):
        require(
            float(a["mass_to_charge"]) == d.at[i, "opt_global_mass_to_charge"]
            and float(a["retention_time"]) == d.at[i, "opt_global_retention_time"]
            and (a["chemical_formula"] or "null") == d.at[i, "chemical_formula"]
            and (
                (a["metabolite_identification"] == d.at[i, "chemical_name"])
                if a["chemical_formula"]
                else d.at[i, "chemical_name"] == "null"
            )
            and all(not a[k] for k in ["charge", "reliability", "fragmentation"])
            and d.at[i, "adduct_ions"] == "null",
            "Review annotation mapping across snapshots",
        )


def scan(data):
    coverage = []
    hits = []
    keep = []
    for mode, (d, orig, _, _) in data.items():
        sign = 1 if mode == "positive" else -1
        audit(d, orig)
        for name, (formula, labels) in TARGETS.items():
            for q in [sign, 2 * sign] if name in {"GSH", "GSSG"} else [sign]:
                expected = mz(formula, q)
                errors = 1e6 * (d.opt_global_mass_to_charge.to_numpy() / expected - 1)
                passed = np.abs(errors) <= 10
                match = d.chemical_formula.eq(formula).to_numpy()
                text = np.array(
                    [
                        v["metabolite_identification"].casefold()
                        in {s.casefold() for s in labels}
                        for v in orig
                    ]
                )
                accepted = passed & match & text
                tag = {
                    "target": name,
                    "formula": formula,
                    "mode": mode,
                    "assumed_charge": q,
                }
                coverage.append(
                    {
                        **tag,
                        "reported_features": len(d),
                        "assumed_mz": expected,
                        "formula_rows": match.sum(),
                        "label_rows": text.sum(),
                        "within_5ppm": (np.abs(errors) <= 5).sum(),
                        "within_10ppm": passed.sum(),
                        "nearest_abs_ppm": np.abs(errors).min(),
                        "label_formula_and_10ppm": accepted.sum(),
                    }
                )
                for idx in np.flatnonzero(passed | match | text):
                    a = orig[idx]
                    hits.append(
                        {
                            **tag,
                            "reported_label": a["metabolite_identification"],
                            "reported_accession": a["database_identifier"],
                            "reported_mz": a["mass_to_charge"],
                            "retention_value": a["retention_time"],
                            "signed_ppm": errors[idx],
                            "formula_matches": match[idx],
                            "label_matches": text[idx],
                            "mass_within_10ppm": passed[idx],
                            "identity_verified": False,
                        }
                    )
                for idx in np.flatnonzero(accepted):
                    keep.append((name, mode, idx))
    require(len({(k, m) for k, m, i in keep}) == len(keep), "Ambiguous named match")
    return coverage, hits, keep


def positive_features(data):
    keys = []
    values = []
    for mode, (_, _, v, _) in data.items():
        ok = np.flatnonzero((v[:, :42] > 0).all(axis=1))
        keys.extend((mode, i) for i in ok)
        values.extend(v[ok, :42])
    z = np.log2(np.stack(values))
    p = ttest_ind(z[:, :19], z[:, 19:], axis=1, equal_var=False).pvalue
    require(np.isfinite(p).all(), "Undefined comparisons")
    adj = false_discovery_control(p)
    return dict(zip(keys, zip(p, adj, strict=True), strict=True))


def adjacent(data, keep):
    stats = positive_features(data)
    rows = []
    for name, mode, i in keep:
        _, _, v, _ = data[mode]
        if (mode, i) not in stats:
            continue
        p, q = stats[mode, i]
        others = np.delete(v[:, :42], i, axis=0)
        qc = v[i, 42:]
        require(qc.mean() > 0, "No QC signal")
        for scale, den in [
            ("unscaled", np.ones(42)),
            ("median ratios", median_ratios(others)),
            ("total", others.sum(axis=0)),
        ]:
            x = v[i, :42] / den
            z = measures(x[:19], x[19:])
            if scale == "unscaled":
                require(abs(z["welch_p"] - p) < 1e-10, "Different raw p values")
            rows.append(
                {
                    "target": name,
                    "mode": mode,
                    "scale": scale,
                    "unscaled_QC_CV": qc.std(ddof=1) / qc.mean(),
                    **z,
                    "BH_over_both_modes": q if scale == "unscaled" else np.nan,
                }
            )
    return rows, len(stats)


def same_formula(data):
    dp, _, v1, keys = data["positive"]
    dn, _, v2, keys2 = data["negative"]
    require(keys == keys2 and len(keys) == 52, "Clinical profile order")
    shared = sorted(set(dp.chemical_formula) & set(dn.chemical_formula) - {"null", ""})
    rows = []
    facts = []
    for f in shared:
        hit1 = dp.chemical_formula.eq(f)
        hit2 = dn.chemical_formula.eq(f)
        first = dp.index[hit1]
        second = dn.index[hit2]
        facts.append((f, len(first), len(second)))
        for i, j in product(first, second):
            first_tag = dp.at[i, "database_identifier"]
            second_tag = dn.at[j, "database_identifier"]
            one = dp.at[i, "chemical_name"]
            two = dn.at[j, "chemical_name"]
            details = {
                "formula": f,
                "positive_label": one,
                "negative_label": two,
                "same_nonempty_accession": first_tag == second_tag
                and first_tag not in {"", "null"},
                "absolute_retention_difference": abs(
                    dp.at[i, "opt_global_retention_time"]
                    - dn.at[j, "opt_global_retention_time"]
                ),
            }
            v = v1[i, :42]
            w = v2[j, :42]
            if min(np.unique(v).size, np.unique(w).size) > 1:
                details["rho_all"] = spearmanr(v, w).statistic
            else:
                details["rho_all"] = np.nan
            if f == TARGETS["glutamate"][0]:
                x = v / median_ratios(v1[~hit1, :42])
                y = w / median_ratios(v2[~hit2, :42])
                details.update(
                    {
                        "rho_cases": spearmanr(v[:19], w[:19]).statistic,
                        "rho_controls": spearmanr(v[19:], w[19:]).statistic,
                        "rho_all_scaled": spearmanr(x, y).statistic,
                        "rho_cases_scaled": spearmanr(x[:19], y[:19]).statistic,
                        "rho_controls_scaled": spearmanr(x[19:], y[19:]).statistic,
                    }
                )
            rows.append(details)
    selected = [r for r in rows if r["formula"] == TARGETS["glutamate"][0]]
    require(len(selected) == 4, "Different number of candidate pairs")
    return selected, {
        "shared_formulas": len(shared),
        "shared_formulas_with_multiple_rows_in_either_mode": sum(
            i > 1 or j > 1 for _, i, j in facts
        ),
        "all_cross_mode_pairs_sharing_formula": len(rows),
        "shared_named_accessions": sum(r["same_nonempty_accession"] for r in rows),
        "same_formula_pairs_absolute_retention_distance_under_one": sum(
            r["absolute_retention_difference"] < 1 for r in rows
        ),
        "same_formula_pairs_with_rho_over_0_8": sum(r["rho_all"] > 0.8 for r in rows),
        "warning": "A shared formula, close retention or rank co-variation cannot determine chemical identity. Correlations use profile codes. Acquisition alignment is unverified.",
    }


def analyze():
    data = {m: load(m) for m in ["positive", "negative"]}
    coverage, hits, keep = scan(data)
    effects, n = adjacent(data, keep)
    pairs, other = same_formula(data)
    summary = {
        "clinical_profiles": 42,
        "scans": ["positive", "negative"],
        "table_features": sum(len(v[0]) for v in data.values()),
        "features_with_nonzero_clinical_signals": n,
        "missing_formula_metadata": sum(
            (v[0].chemical_formula == "null").sum() for v in data.values()
        ),
        "reported_charge_or_fragmentation_fields": 0,
        "assignment_rule": "Exact source formula and accepted name with mass within 10 ppm for a specified assumed ion. No chemical identity is verified.",
        "raw_spectra_checked": False,
        "GSH_concentration": None,
        "GSSG_concentration": None,
        "synthesis_rate": None,
        "ovarian_recovery": None,
        "fertility": None,
        **other,
    }
    table("ion_check", coverage)
    table("ion_matches", hits)
    table("ion_context", effects)
    table("ion_labels", pairs)
    report("ion_audit", summary)
