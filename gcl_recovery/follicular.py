"""An ambiguous, extracellular GCL-product candidate in human IVF follicular fluid."""

from __future__ import annotations

import json
import re
from io import StringIO
from itertools import chain

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, ttest_ind

from glutathione.scores import median_ratios

from .io import expect, report, require, source, table

PRODUCT = "gamma-Glutamylcysteine"
FORMULAS = {"GCL product": "C8H14N2O5S", "GSH": "C10H17N3O6S", "GSSG": "C20H32N6O12S2"}


def assay_groups(meta, mode):
    require(
        meta["mzTab-ID"] == "MTBLS8621"
        and "follicular fluid" in meta["title"]
        and "19 infertile patients with ovarian endometriosis" in meta["description"]
        and "23 age- and BMI-matched controls" in meta["description"]
        and "male or tubal factors" in meta["description"]
        and "at oocyte retrieval" in meta["description"]
        and "Arbitrary quantification unit"
        in meta["small_molecule-quantification_unit"]
        and "mtbls2mztabm, 0.99.1" in meta["software[1]"],
        "Confirm design",
    )
    keys = [f"study_variable[{k}]" for k in (1, 2, 3)]
    require(
        [meta[k] for k in keys] == ["Ovarian Endometriosis", "Control", "NA"],
        "Check study comparison",
    )
    sets = []
    for k in keys:
        refs = meta[k + "-assay_refs"].split("|")
        indices = [int(re.fullmatch(r"assay\[(\d+)\]", j)[1]) for j in refs]
        sets.append(indices)
    require(
        [len(q) for q in sets] == [19, 23, 10]
        and sorted(chain.from_iterable(sets)) == list(range(1, 53)),
        "Unexpected group counts or duplicate assignments",
    )
    samples = []
    for k in chain.from_iterable(sets):
        ref = meta[f"assay[{k}]-sample_ref"]
        mr = meta[f"assay[{k}]-ms_run_ref"]
        require(
            ("Homo sapiens" in meta[ref + "-species[1]"])
            and ("follicular fluid" in meta[ref + "-tissue[1]"])
            and ((k in sets[2]) == meta[ref].startswith("QC"))
            and (mode + " scan" in meta[mr + "-scan_polarity[1]"]),
            "Wrong tissue, modality or QC group",
        )
        samples.append(meta[ref])
    require(len(set(samples)) == 52, "Duplicate fluid sample codes")
    return sets, samples


def load(mode):
    text = source(f"mtbls8621_{mode}.txt").read_text().splitlines()
    metadata = [row.split("\t", 2)[1:] for row in text if row.startswith("MTD\t")]
    meta = dict(metadata)
    require(len(meta) == len(metadata), "Repeated metadata key")
    groups, samples = assay_groups(meta, mode)
    raw = StringIO("\n".join(row for row in text if row.startswith(("SMH\t", "SML\t"))))
    d = pd.read_csv(raw, sep="\t", keep_default_na=False)
    orig = json.loads(source(f"mtbls8621_{mode}.json").read_text())
    require(
        len(d) == len(orig) == (398 if mode == "positive" else 228)
        and d.SML_ID.tolist() == list(range(1, len(d) + 1))
        and d.reliability.eq(4).all()
        and all(
            row["index"] == i and not row["reliability"] for i, row in enumerate(orig)
        ),
        "Check identification fields",
    )
    values = d[[f"abundance_assay[{i}]" for i in chain.from_iterable(groups)]].to_numpy(
        float
    )
    require(
        np.isfinite(values).all() and (values >= 0).all(),
        "Unexpected missing or negative signal",
    )
    for j, q in enumerate(np.split(values, [19, 42], axis=1), 1):
        means = d[f"abundance_study_variable[{j}]"].to_numpy(float)
        require(
            np.allclose(q.mean(axis=1), means, atol=1e-8, rtol=1e-8),
            "Recheck group orientation",
        )
    return d, orig, values, samples


def measures(a, b):
    """Multiplicative effects under an independent-profile approximation."""
    x, y = np.asarray(a, float), np.asarray(b, float)
    require(
        x.ndim == y.ndim == 1
        and min(len(x), len(y)) >= 3
        and all(np.isfinite(z).all() and z.min() > 0 for z in [x, y]),
        "Need positive measurements",
    )
    lx, ly = np.log2(x), np.log2(y)
    result = ttest_ind(lx, ly, equal_var=False)
    ci = result.confidence_interval()
    effect = lx.mean() - ly.mean()
    loo = np.r_[
        (lx.sum() - lx) / (len(lx) - 1) - ly.mean(),
        lx.mean() - (ly.sum() - ly) / (len(ly) - 1),
    ]
    pairs = x[:, None] - y
    return {
        "cases": len(x),
        "controls": len(y),
        "geometric_ratio": 2**effect,
        "welch_low": 2**ci.low,
        "welch_high": 2**ci.high,
        "welch_p": result.pvalue,
        "arithmetic_ratio": x.mean() / y.mean(),
        "median_ratio": np.median(x) / np.median(y),
        "rank_fraction": (pairs > 0).mean() + 0.5 * (pairs == 0).mean(),
        "omit_one_min": 2 ** loo.min(),
        "omit_one_max": 2 ** loo.max(),
        "arithmetic_omit_min": min(
            ((x.sum() - x) / (len(x) - 1) / y.mean()).min(),
            (x.mean() / ((y.sum() - y) / (len(y) - 1))).min(),
        ),
        "arithmetic_omit_max": max(
            ((x.sum() - x) / (len(x) - 1) / y.mean()).max(),
            (x.mean() / ((y.sum() - y) / (len(y) - 1))).max(),
        ),
    }


def annotation(d, orig):
    row = d[d.chemical_name.eq(PRODUCT)]
    require(len(row) == 1, "Need one feature")
    i = row.index[0]
    s = d.loc[i]
    m = orig[i]
    require(
        m["metabolite_identification"] == s.chemical_name == PRODUCT
        and m["chemical_formula"] == s.chemical_formula == FORMULAS["GCL product"]
        and m["database_identifier"] == s.database_identifier == "CHEBI:17515"
        and m["inchi"] == s.inchi
        and m["smiles"] == s.smiles
        and not any(
            m[k]
            for k in ["charge", "reliability", "search_engine_score", "fragmentation"]
        )
        and s.best_id_confidence_value == "null"
        and s.adduct_ions == "null"
        and float(m["mass_to_charge"]) == s.opt_global_mass_to_charge
        and float(m["retention_time"]) == s.opt_global_retention_time,
        "Check annotation",
    )
    expected = (
        8 * 12
        + 14 * 1.00782503223
        + 2 * 14.00307400443
        + 5 * 15.99491461957
        + 31.9720711744
        + 1.007276466621
    )
    return i, {
        "source": "MTBLS8621, positive mode, follicular fluid at IVF retrieval",
        "label": PRODUCT,
        "formula": s.chemical_formula,
        "accession": s.database_identifier,
        "reported_mz": s.opt_global_mass_to_charge,
        "assumed_ion": "[M+H]+, not specified in entry",
        "expected_mz_if_assumed": expected,
        "ppm_if_assumed": 1e6 * (s.opt_global_mass_to_charge / expected - 1),
        "notes": "Mass consistency cannot distinguish isomers or prove ion identity. A second MAF representation has blank reliability and score. A 4 is the converter default.",
        "unambiguous_identification_verified": False,
        "cell_of_origin": None,
        "concentration": None,
        "GCL_activity": None,
        "synthesis": None,
        "recovery": None,
    }


def main():
    expect("convert_version.txt", "Version: 0.99.1")
    expect("convert_mztabm.txt", 'reliability = "4"', "rel[!ok] <- reliability")
    expect(
        "mtbls8621_notes.json",
        "BiotreeDB MS2 database",
        "threshold for annotation was set at 0.3",
    )
    expect("mtbls_tables.txt", "mtbls2mztabm", "0.99.1")
    expect("chemkg.txt", "Metabolights Enriched MAF files")
    modes = {}
    audit = []
    for mode in ["positive", "negative"]:
        d, orig, values, codes = load(mode)
        modes[mode] = (d, orig, values, codes)
        counts = {k: int((d.chemical_formula == f).sum()) for k, f in FORMULAS.items()}
        require(
            counts == {"GCL product": int(mode == "positive"), "GSH": 0, "GSSG": 0}
            and not d.chemical_name.str.contains(
                r"glutathione|\bGSH\b|\bGSSG\b", case=False
            ).any(),
            "Review glutathione coverage",
        )
        audit.append(
            {
                "mode": mode,
                "rows": len(d),
                "clinical_profiles": 42,
                "QC_profiles": 10,
                "positive_all_clinical": (values[:, :42] > 0).all(axis=1).sum(),
                "positive_all_QC": (values[:, 42:] > 0).all(axis=1).sum(),
                "candidate_formula": counts["GCL product"],
                "GSH_formula": counts["GSH"],
                "GSSG_formula": counts["GSSG"],
                "source_reliability_empty": sum(not m["reliability"] for m in orig),
            }
        )
    require(modes["positive"][3] == modes["negative"][3], "Check sample overlap")
    table("fluid_coverage", audit)
    d, orig, all_values, _ = modes["positive"]
    i, notes = annotation(d, orig)
    v = all_values[:, :42]
    qc = all_values[i, 42:]
    require(v[i].min() > 0 and qc.min() > 0, "No imputation planned")
    qc_cv = qc.std(ddof=1) / qc.mean()
    require(
        abs(qc_cv - d.at[i, "abundance_variation_study_variable[3]"]) < 1e-8,
        "Check QC groups",
    )
    other = np.delete(v, i, axis=0)
    rows = []
    for method, den in [
        ("reported signal", np.ones(42)),
        ("median ratios excluding candidate", median_ratios(other)),
        ("total signal excluding candidate", other.sum(axis=0)),
    ]:
        require(np.isfinite(den).all() and den.min() > 0, "Check scaling")
        a = v[i] / den
        row = measures(a[:19], a[19:])
        rows.append({"method": method, **row})
    keep = (v > 0).all(axis=1)
    logs = np.log2(v[keep])
    p = ttest_ind(logs[:, :19], logs[:, 19:], axis=1, equal_var=False).pvalue
    pos = np.flatnonzero(np.flatnonzero(keep) == i).item()
    bh = false_discovery_control(p)
    require(abs(p[pos] - rows[0]["welch_p"]) < 1e-9, "Single-feature result differs")
    notes.update(
        {
            "units": "arbitrary feature signal, not calibrated",
            "positive_mode_all_positive_clinical_features": int(keep.sum()),
            "BH_raw_vs_positive_features": float(bh[pos]),
            "QC_profiles": len(qc),
            "QC_CV": float(qc_cv),
            "case_CV": float(v[i, :19].std(ddof=1) / v[i, :19].mean()),
            "control_CV": float(v[i, 19:].std(ddof=1) / v[i, 19:].mean()),
            "case_share_two_largest": float(
                np.sort(v[i, :19])[-2:].sum() / v[i, :19].sum()
            ),
            "control_share_two_largest": float(
                np.sort(v[i, 19:])[-2:].sum() / v[i, 19:].sum()
            ),
            "controls": "IVF patients with male or tubal factor infertility. Not verified healthy ovarian cells.",
            "interval": "Pointwise 95% Welch on log2 signals, treating profiles as independent. Group matching, processing and diagnosis may affect estimates.",
        }
    )
    table("fluid_product", rows)
    report("fluid_check", notes)
