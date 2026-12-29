"""Tissue mixtures are context only. No cross-assay pooling or cell attribution."""

import csv
import gzip
import json
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

from .arrays import load_arms
from .io import expect, report, source, table
from .scores import CORE, GENES, PRIMARY, summary, value_matrix


def section(stream, end):
    for line in stream:
        if line.rstrip() == end:
            return
        yield line
    raise ValueError("Truncated GEO SOFT")


def read_soft(study):
    labels = {
        "Pathological (ectopic)": "Lesion",
        "Normal (eutopic)": "Affected lining",
        "Normal (control)": "Control lining",
    }
    marker = {}
    rows = []
    with gzip.open(source(study + "_family.soft.gz"), "rt", encoding="utf8") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                for r in csv.DictReader(
                    section(f, "!platform_table_end"),
                    delimiter="\t",
                    quoting=csv.QUOTE_NONE,
                ):
                    if r["ID"] in marker:
                        raise ValueError("Duplicate probe")
                    marker[r["ID"]] = r["Gene Symbol"].strip()
            if line.startswith("^SAMPLE"):
                group = None
                processing = ""
                donor = ""
            if line.startswith("!Sample_data_processing"):
                processing = line
            if line.startswith("!Sample_characteristics_ch1 = "):
                s = line.strip().split(" = ", 1)[1]
                if s.startswith("disease state: "):
                    group = labels[s.split(": ", 1)[1]]
                if s.startswith("donor: "):
                    donor = s.split(": ")[1]
                if s.startswith("Endometrium/Ovary-Disease "):
                    group = "Lesion"
                if s.startswith("Endometrium-Normal "):
                    group = "Source normal"
            if line.startswith("!sample_table_begin"):
                if not group or "RMA" not in processing:
                    raise ValueError("Unexpected source normalization")
                if study == "GSE25628" and (
                    (group == "Control lining") != (donor == "healthy donor")
                ):
                    raise ValueError("Check healthy label")
                values = defaultdict(list)
                for r in csv.DictReader(
                    section(f, "!sample_table_end"), delimiter="\t"
                ):
                    g = marker.get(r["ID_REF"])
                    if g in GENES:
                        values[g].append(float(r["VALUE"]))
                rows.append(
                    {"group": group, **{g: np.median(v) for g, v in values.items()}}
                )
    z = pd.DataFrame(rows).set_index("group")
    want = (
        {"Lesion": 8, "Affected lining": 8, "Control lining": 6}
        if study == "GSE25628"
        else {"Lesion": 10, "Source normal": 10}
    )
    if Counter(z.index) != want or not np.isfinite(z[list(CORE)]).all(axis=None):
        raise ValueError("Sample groups differ from the design")
    if study == "GSE25628" and z.max().max() > 20:
        raise ValueError("Check RMA scale")
    return z.reindex(columns=GENES)


def validate_bulk():
    expect(
        "BIOLOGICAL_ANALYSIS_PLAN.md",
        "8 EC/EU sample pairs",
        "NO lesion-adjacent tissue",
    )
    expect("bulk_method.txt", "log2(cpm + .5)", "log2-like range", "second='NO'")
    u = json.loads(source("acquisition_manifest.json").read_text())
    if not all(
        any(f"/{study}/" in item["url"] for item in u)
        for study in ["GSE105764", "GSE86534"]
    ):
        raise ValueError("Check bulk accessions")
    d = pd.read_csv(source("all_genes.csv.gz"), index_col="gene", keep_default_na=False)
    if not d.index.is_unique or not np.allclose(
        d.array_EC_EU_effect, d.array_EC_NO_effect + d.array_NO_EU_effect, atol=1e-7
    ):
        raise ValueError("Ambiguous tissue contrast")
    return d.reindex(GENES)


def bulk_design():
    expect(
        "external_method.txt",
        "subj_group_cols[subj][grp].append(col_i)",
        'subj_expr[s]["Peritoneal_Lesion"] - subj_expr[s]["PE"]',
        'subj_expr[s]["Peritoneal_Lesion"] - subj_expr[s]["PP"]',
    )
    z = pd.read_csv(source("m0_GSE141549_samples.tsv"), sep="\t")
    v1, v2, v3 = [
        set(z.loc[z.major_group == g, "subject_id"])
        for g in ("Peritoneal_Lesion", "PE", "PP")
    ]
    if (len(z), len(v1 & v2), len(v1 & v3), len(v1 & v2 & v3)) != (408, 41, 20, 18):
        raise ValueError("GSE141549 pair reconstruction")
    return len(v1 & v2 & v3)


def main():
    rows, scores, paired = [], [], []
    meta = {"shared_subjects_GSE141549": bulk_design()}

    def collect(
        study,
        test,
        reference,
        stat,
        unit,
        n_test,
        n_ref,
        n_pair,
        score_ok=False,
        x=None,
        adj=None,
    ):
        label = {
            "study": study,
            "test": test,
            "reference": reference,
            "n_test": n_test,
            "n_reference": n_ref,
            "n_pairs": n_pair,
            "scale": unit,
        }
        for g in GENES:
            a = stat.get(g, np.nan)
            details = {
                "positive_pairs": None,
                "negative_pairs": None,
                "source_BH": None,
            }
            if x is not None and g in x:
                details.update(
                    positive_pairs=int((x[g] > 0).sum()),
                    negative_pairs=int((x[g] < 0).sum()),
                )
            if adj is not None:
                details["source_BH"] = adj.get(g, np.nan)
            rows.append({**label, "gene": g, "effect": a, **details})
        if score_ok:
            s = summary(stat)
            scores.append({**label, **s})
            if x is not None:
                z = value_matrix(x[list(CORE)].to_numpy())
                for j, key in enumerate(PRIMARY):
                    a = z[:, j]
                    loo = (a.sum() - a) / (len(a) - 1)
                    paired.append(
                        {
                            **label,
                            "name": key,
                            "positive": (a > 0).sum(),
                            "negative": (a < 0).sum(),
                            "mean": a.mean(),
                            "median": np.median(a),
                            "omit_one_low": loo.min(),
                            "omit_one_high": loo.max(),
                        }
                    )

    for ovarian in (False, True):
        z, w, p, k = load_arms(ovarian)
        delta = z - w
        key = "GSE37837" if ovarian else "GSE11691"
        meta[key] = k
        strata = [("all", delta)]
        if ovarian:
            strata.extend((h, delta.loc[p == h]) for h in sorted(set(p)))
        for phase, x in strata:
            n = len(x)
            collect(
                key,
                "lesion, " + phase,
                "affected lining",
                x.mean(),
                "source median normalized" if ovarian else "log2(1 + MAS5)",
                n,
                n,
                n,
                not ovarian,
                x,
            )
    matrices = {name: read_soft(name) for name in ("GSE25628", "GSE7305")}
    for study, ref in [
        ("GSE25628", "Affected lining"),
        ("GSE25628", "Control lining"),
        ("GSE7305", "Source normal"),
    ]:
        a = matrices[study]
        u = a.loc["Lesion"]
        v = a.loc[ref]
        collect(
            study,
            "lesion",
            ref,
            u.mean() - v.mean(),
            "RMA log2 signal" if study == "GSE25628" else "source intensity",
            len(u),
            len(v),
            None,
            study == "GSE25628",
        )
    d = validate_bulk()
    for study, ref, tag, n, unit in [
        ("GSE105764", "affected lining", "rna_EC_EU", 8, "log2(CPM + 0.5)"),
        ("GSE86534", "affected lining", "array_EC_EU", 4, "processed array"),
        ("GSE86534", "adjacent ovary", "array_EC_NO", 4, "processed array"),
    ]:
        collect(
            study,
            "ovarian lesion",
            ref,
            d[tag + "_effect"],
            unit,
            n,
            n,
            n,
            study == "GSE105764",
            adj=d[tag + "_q_BH"],
        )
    for tag, ref, n in [
        ("PE", "affected lining", 41),
        ("PP_HostControlled", "patient peritoneum", 20),
    ]:
        f = "GSE141549_Paired_Peritoneal_Lesion_vs_" + tag + ".tsv"
        a = pd.read_csv(source(f), sep="\t", keep_default_na=False)
        z = a[~a.symbol.duplicated(keep=False)].set_index("symbol")
        collect(
            "GSE141549",
            "peritoneal lesion",
            ref,
            z.logFC,
            "source batch-corrected array difference",
            n,
            n,
            n,
            adj=z.q_bh,
        )
    table("bulk_genes", rows)
    table("bulk_scores", scores)
    table("bulk_pairs", paired)
    report("bulk_design", meta)
