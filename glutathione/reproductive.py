"""Reproductive reference observations, without inferring exposure tolerance."""

from __future__ import annotations

import gzip
import json
from itertools import combinations

import numpy as np
import pandas as pd
import pyreadr

from .io import expect, source, table
from .scores import CORE, GENES, WEIGHTS, human_ids, one_to_one, summary, value_matrix

TIMES = (0, 3, 6, 9, 12, 18, 24, 36, 48, 96)
SHARDS = (7, 12, 17, 20, 34, 38, 43, 44, 46, 48, 52, 57, 59, 62)
CORE3 = list(CORE[:3])
PHASES = ("PE", "ESE", "MSE", "LSE")


def timecourse():
    expect("timecourse_app.R", "in vitro decidualisation timecourse")
    expect(
        "timecourse_functions.R",
        "RNA_timecourse_TPM.rds",
        '"Biopsy","Hours"',
        "Transcripts per Million",
    )
    f = pyreadr.read_r(str(source("timecourse_RNA_timecourse_TPM.rds")))[None]
    samples = sorted({k.split("_")[0] for k in f.columns if "_" in k})
    cols = [f"{s}_{t}" for s in samples for t in TIMES]
    if (
        len(samples) != 4
        or set(cols + ["GeneName", "EnsemblID"]) != set(f.columns)
        or not f.EnsemblID.is_unique
        or not f.columns.is_unique
        or len(f) != 60333
        or not f[cols].sum().between(8e5, 1.1e6).all()
    ):
        raise ValueError("Check sample series and times")
    g = f.GeneName.fillna("").str.strip()
    a = f.set_index(g)[cols].loc[~g.duplicated(keep=False).to_numpy()].reindex(GENES)
    if not np.isfinite(a.values).all() or a.min().min() < 0:
        raise ValueError("Ambiguous or absent time series markers")
    x = np.log2(1 + a.to_numpy(float).T.reshape(len(samples), len(TIMES), len(GENES)))
    diff = x - x[:, 0:1, :]
    y = value_matrix(diff[:, :, :4])
    details = []
    for label, arr in [("RNA", diff), ("summary", y)]:
        for j, name in enumerate(GENES if label == "RNA" else WEIGHTS):
            for i, t in enumerate(TIMES):
                v = arr[:, i, j]
                details.append(
                    {
                        "metric": label,
                        "name": name,
                        "hours": t,
                        "series": len(v),
                        "mean": v.mean(),
                        "median": np.median(v),
                        "low": v.min(),
                        "high": v.max(),
                        "n_up": (v > 0).sum(),
                        "n_down": (v < 0).sum(),
                    }
                )
    table("uterine_time", details)
    table(
        "uterine_time_scores",
        [
            {
                "hours": t,
                **summary(dict(zip(CORE, diff[:, i, :4].mean(axis=0), strict=True))),
            }
            for i, t in enumerate(TIMES)
        ],
    )
    return x


def cycle():
    expect(
        "cycle_method.md",
        "log2-transformed MAS5 signal",
        "quantile normalization",
        "most variable probe per gene",
    )
    m = pd.read_csv(
        source("cycle4888_samples.csv"), usecols=["sample", "phase", "volunteer"]
    )
    a = pd.read_csv(
        source("cycle4888_expr_genes.csv"), index_col=0, keep_default_na=False
    )
    if (
        not m["sample"].is_unique
        or set(m["sample"]) != set(a.columns)
        or m.phase.value_counts().to_dict()
        != {"PE": 4, "ESE": 3, "MSE": 8, "LSE": 6, "Ambiguous": 6}
    ):
        raise ValueError("Review biopsy series")
    a = a.loc[~a.index.duplicated(keep=False)].reindex(GENES).T
    if not np.isfinite(a[list(CORE)].values).all():
        raise ValueError("Incomplete phase information")
    rows, genes = [], []
    for subset, groups in [
        ("all phased samples", m),
        ("volunteer label only", m.loc[m.volunteer.eq(True)]),
    ]:
        for ref, test in combinations(PHASES, 2):
            r, u = [a.loc[groups.loc[groups.phase == p, "sample"]] for p in (ref, test)]
            if min(len(r), len(u)) < 2:
                continue
            if not (
                r.notna().all().equals(u.notna().all())
                and r.isna().all().equals(u.isna().all())
            ):
                raise ValueError("Partial phase coverage")
            change = u.mean() - r.mean()
            meta = {
                "subset": subset,
                "test": test,
                "reference": ref,
                "n_test": len(u),
                "n_ref": len(r),
            }
            # Remove one sample at a time. Sample identifiers are not donor identities.
            leave = [
                summary(u.drop(index=i).mean() - r.mean())["B"] for i in u.index
            ] + [summary(u.mean() - r.drop(index=i).mean())["B"] for i in r.index]
            rows.append(
                {
                    **meta,
                    **summary(change),
                    "omit_one_B_low": min(leave),
                    "omit_one_B_high": max(leave),
                }
            )
            for g in GENES:
                genes.append({**meta, "gene": g, "log2_change": change[g]})
    table("cycle_scores", rows)
    table("cycle_genes", genes)


def shard(i, count):
    with gzip.open(source(f"oa_{i:03}.bin"), "rb") as fh:
        block = fh.read(25_000_000)
    n = int.from_bytes(block[:4], "little")
    h = json.loads(block[4 : 4 + n])
    c = h["C"]
    width = 3 * c + 2 * h["S"]
    ids = h["genes"]
    arr = np.frombuffer(block, dtype=np.uint8, offset=4 + n).reshape(len(ids), width)
    if (
        h["v"] != 3
        or count != c
        or not all(r["o"] == k * width for k, r in enumerate(ids))
    ):
        raise ValueError("Ovarian bin format")
    for r, row in zip(ids, arr, strict=True):
        if r["s"] not in GENES:
            continue
        a = row[:c].astype(np.int64) * 256 + row[c : 2 * c]
        b = row[-c:].astype(np.int64)
        if not np.array_equal(a == 65535, b == 255):
            raise ValueError("Missing values differ between planes")
        # Natural log of 1 + CP10k averaged over cells, encoded as scaled unsigned integers.
        mean = np.where(a == 65535, np.nan, a * r["m"] / 65534)
        code = np.where(b == 255, np.nan, b)
        yield r["s"], mean, code


def bound_codes(code, size):
    """Integer detection counts consistent with nearest-step rounding. Include half ties."""
    code = np.asarray(code, float)
    n = np.asarray(size, int)
    low = np.maximum(0, np.ceil((code - 0.5) / 254 * n - 1e-8))
    high = np.minimum(n, np.floor((code + 0.5) / 254 * n + 1e-8))
    if np.any(low > high):
        raise ValueError("Rounding inconsistency")
    return low, high


def ovarian_data():
    expect(
        "b198_build_data.py",
        'get("disease", "normal")',
        '(disease == "normal")',
        "1e4 / totals",
        "Xl.data = np.log1p(Xl.data)",
        "U8_MAX = 254",
        "mean_log=sum_log / denom[:, None]",
        'np.rint(r["frac"][ok] * U8_MAX)',
        "np.rint(v[ok] / scale * U16_MAX)",
    )
    manifest = json.loads(source("oa_manifest.json").read_text())
    config = json.loads(source("b198_config.json").read_text())
    if manifest["min_cells"] != 10 or len(config["studies"]) != len(
        manifest["studies"]
    ):
        raise ValueError("Ovary source changed")
    patients = pd.DataFrame(json.loads(source("oa_donors.json").read_text())).set_index(
        "id"
    )
    d = pd.DataFrame(manifest["combos"], columns=["id", "type", "n"]).join(
        patients[["age_group", "study", "profile", "composition"]],
        on="id",
        validate="many_to_one",
    )
    if (
        d.isna().any(axis=None)
        or d.duplicated(["id", "type"]).any()
        or not all(r.composition[r.type] == r.n for r in d.itertuples())
    ):
        raise ValueError("Inconsistent donor counts")
    names = []
    for i in SHARDS:
        for g, mean, code in shard(i, len(d)):
            names.append(g)
            d[g] = mean / np.log(2)
            d[g + "_q"] = code
    if sorted(names) != sorted(GENES):
        raise ValueError("Incomplete or duplicated RNA markers")
    return d[d.age_group.isin(["12-39", "40-49"]) & (d.n >= 10)].copy()


def ovarian():
    d = ovarian_data()
    q, cov, comp = [], [], []
    for n in (10, 50, 100):
        obs = d.loc[d.n >= n]
        for lineage, data in obs.groupby("type"):
            size = data.n.to_numpy()
            raw = data[CORE3].to_numpy()
            codes = data[[g + "_q" for g in CORE3]].to_numpy()
            lo, hi = bound_codes(codes, size[:, None])
            valid = np.isfinite(raw).all(axis=1)
            if not valid.all():
                raise ValueError("Review missing panel coverage")
            # Frechet bounds for simultaneous detection in the *same* cell, not just a donor.
            joint_lo = np.maximum(0, lo.sum(axis=1) - 2 * size)
            joint_hi = hi.min(axis=1)
            base = {
                "cell": lineage,
                "min_cells": n,
                "donor_codes": len(data),
                "studies": data.study.nunique(),
                "n_nucleus_codes": (data.profile == "nuclei").sum(),
                "total_profiles": int(size.sum()),
            }
            cov.append(
                {
                    **base,
                    "all_three_positive_means": (raw > 0).all(axis=1).sum(),
                    "all_three_nonzero_fraction_codes": (codes > 0).all(axis=1).sum(),
                    "joint_lower_positive": (joint_lo > 0).sum(),
                    "pooled_joint_count_lower": joint_lo.sum(),
                    "pooled_joint_count_upper": joint_hi.sum(),
                    "median_joint_fraction_lower": np.median(joint_lo / size),
                    "median_joint_fraction_upper": np.median(joint_hi / size),
                }
            )
            for g in GENES:
                a = data[g + "_q"].to_numpy() / 254
                q.append(
                    {
                        **base,
                        "gene": g,
                        "measured": np.isfinite(a).sum(),
                        "nonzero_codes": (a > 0).sum(),
                        "median_fraction": np.nanmedian(a)
                        if np.isfinite(a).any()
                        else None,
                    }
                )
        # Per-donor cell class differences only. Average within each study.
        for study, block in obs.groupby("study"):
            st = block.loc[block.type == "stroma"].set_index("id")
            for group, frame in block.loc[block.type != "stroma"].groupby("type"):
                match = frame.set_index("id")
                common = match.index.intersection(st.index)
                if len(common) < 2:
                    continue
                v = match.loc[common, list(CORE)] - st.loc[common, list(CORE)]
                if not np.isfinite(v.values).all():
                    continue
                scores = value_matrix(v.to_numpy())
                for j, key in enumerate(WEIGHTS):
                    a = scores[:, j]
                    comp.append(
                        {
                            "study": study,
                            "test": group,
                            "reference": "stroma",
                            "min_cells": n,
                            "donors": len(a),
                            "score": key,
                            "mean_log2_difference": a.mean(),
                            "median_log2_difference": np.median(a),
                            "positive": int((a > 0).sum()),
                        }
                    )
    table("ovary_coverage", cov)
    table("ovary_genes", q)
    table("ovary_matched", comp)


def oocytes():
    """Joint coverage only. No comparisons of abundance or cross-stage pairing."""
    a = pd.read_csv(source("2022_07_28_Oocyte_ProteinsXcells.csv"), index_col=0)
    m = pd.read_excel(source("Oocyte_paper_sets.xlsx"), dtype=str)
    m["key"] = m.File_name_short + "_" + m.Label + "_" + m.Patient_ID
    if (
        not m.key.is_unique
        or not a.columns.is_unique
        or not set(a.columns) <= set(m.key)
        or not a.index.is_unique
        or np.isinf(a.values).any()
    ):
        raise ValueError("Oocyte identities or intensities")
    h = human_ids().copy()
    h["accession"] = h["SWISS_PROT IDs"].str.split(",")
    keys = one_to_one(h.explode("accession"), "Symbol", "accession").reindex(GENES)
    values = a.reindex(keys)
    values.index = GENES
    if not keys[CORE3].isin(a.index).all():
        raise ValueError("Incomplete protein mapping")
    out, genes = [], []
    for stage, tag in [("GV", "GVYOUNG_GVAMA"), ("IVO-MII", "MIIYOUNG_MIIAMA")]:
        b = pd.read_csv(source(tag + "_WILCOXON.csv"), index_col=0)
        cols = set(
            m.loc[
                (m["Condition 2 (Oocyte Type)"] == stage)
                & (m.Sample_type == "Single cell"),
                "key",
            ]
        ) & set(a.columns)
        if not (
            set(b.columns) <= cols
            and set(b.index) <= set(a.index)
            and np.allclose(
                b.to_numpy(),
                a.loc[b.index, b.columns].to_numpy(),
                equal_nan=True,
                atol=1e-6,
                rtol=0,
            )
        ):
            raise ValueError("Stage mismatch")
        for kind, columns in [
            ("author analysis", b.columns),
            ("all stage-labeled", sorted(cols)),
        ]:
            d = {"stage": stage, "subset": kind, "n_eggs": len(columns)}
            present = values[columns].notna()
            for g in GENES:
                seen = keys[g] in a.index
                genes.append(
                    {
                        **d,
                        "gene": g,
                        "present_in_matrix": seen,
                        "eggs_with_values": present.loc[g].sum() if seen else None,
                    }
                )
            out.append(
                {
                    **d,
                    "all_three_same_egg": present.loc[CORE3].all(axis=0).sum(),
                    "GCLC": present.loc["GCLC"].sum(),
                    "GSS": present.loc["GSS"].sum(),
                    "GSR": present.loc["GSR"].sum(),
                }
            )
    table("egg_coverage", out)
    table("egg_genes", genes)


def uterine_phase():
    """Post hoc consistency checks. The interaction contrasts are not disease main effects."""
    import hashlib

    from scipy.stats import t

    expect(
        "b10_PHASE_POSITIVE_CONTROL_PROTOCOL.md",
        "SEC_minus_PRO",
        "stromal-fibroblast",
        "GSE266265",
        "E-MTAB-14039",
    )
    expect("b10_SECRETORY_PROGRAM_PROTOCOL.md", "SEC_x_ENDO", "interaction")
    names = pd.read_csv(
        source("GSE179640_DE_stromal_fibroblast_EcP_vs_EuE.tsv"),
        sep="\t",
        keep_default_na=False,
    )
    ids = one_to_one(names, "symbol", "ensembl_gene_id").reindex(GENES)
    ans, genes = [], []
    for study, cohort, prefix in [
        ("GSE266265", "discovery", "b10_"),
        ("E-MTAB-14039", "heca", "b10_heca_"),
    ]:
        design = pd.read_csv(source(prefix + "de_design.tsv"), sep="\t")
        info = json.loads(source(prefix + "de_provenance.json").read_text())
        audit = info["audit"]
        if (
            info["cohort"] != cohort
            or info["contrast"] != "SEC_minus_PRO"
            or not design.donor_id.is_unique
            or audit["n_donors"] != len(design)
            or design.SEC_minus_PRO.sum() != audit["secretory"]
            or np.linalg.matrix_rank(design.drop(columns="donor_id")) != audit["rank"]
        ):
            raise ValueError("Phase design mismatch")
        counts = {}
        for status, diag in [(0, "non_ENDO"), (1, "ENDO")]:
            for state, phase in [(0, "proliferative"), (1, "secretory")]:
                counts[phase + "_" + diag] = int(
                    (
                        (design.SEC_minus_PRO == state)
                        & (design.ENDO_minus_non_ENDO == status)
                    ).sum()
                )
        companion = json.loads(source("b10_" + cohort + "_provenance.json").read_text())
        if companion["synthetic"] or companion["cohort"] != cohort:
            raise ValueError("Interaction provenance mismatch")
        terms = [
            ("secretory minus proliferative", prefix + "de_all.tsv.gz", info),
            (
                "phase by diagnosis",
                "b10_" + cohort + "_interaction_de_all.tsv.gz",
                companion,
            ),
        ]
        for label, f, m in terms:
            with gzip.open(source(f), "rb") as stream:
                actual = hashlib.file_digest(stream, "sha256").hexdigest()
            if actual not in m["output_sha256"].values():
                raise ValueError("Result file mismatch")
            df = pd.read_csv(source(f), sep="\t", index_col=0)
            if not df.index.is_unique:
                raise ValueError("Ambiguous Ensembl IDs")
            a = df.reindex(ids)
            a.index = GENES
            c = a.loc[list(CORE)]
            if not c.fit_estimable.eq(True).all() or not np.allclose(
                c.t * c.moderated_SE, c.logFC
            ):
                raise ValueError("Incomplete phase model")
            main = summary(c.logFC)
            rad = t.ppf(1 - 0.05 / 8, c.df_total.to_numpy()) * c.moderated_SE.to_numpy()
            width = np.abs(WEIGHTS["B"]) @ rad
            base = {"study": study, "term": label, "n": len(design)}
            ans.append(
                {
                    **base,
                    **counts,
                    **main,
                    "B_envelope_low": main["B"] - width,
                    "B_envelope_high": main["B"] + width,
                }
            )
            for g, r in a.iterrows():
                genes.append(
                    {
                        **base,
                        "gene": g,
                        "log2_estimate": r.logFC,
                        "source_moderated_SE": r.moderated_SE,
                        "source_p": r["P.Value"],
                        "source_BH": r["adj.P.Val"],
                    }
                )
    table("stromal_phase", ans)
    table("stromal_phase_genes", genes)


def main():
    timecourse()
    cycle()
    uterine_phase()
    ovarian()
    oocytes()
