"""Quantify physiological alternatives and coverage of human reproductive references."""

import gzip
import hashlib
import json
from itertools import product

import numpy as np
import pandas as pd
import pyreadr

from glutathione import cells, reference, reproductive
from glutathione.io import expect, source
from glutathione.scores import holm, median_ratios

from .contrasts import IDENTITY, SUBS, paired, panel, two
from .io import require, table


def biopsy_time():
    expect("timecourse_app.R", "in vitro decidualisation timecourse")
    expect(
        "timecourse_functions.R",
        "RNA_timecourse_TPM.rds",
        '"Biopsy","Hours"',
        "Transcripts per Million",
    )
    f = pyreadr.read_r(str(source("timecourse_RNA_timecourse_TPM.rds")))[None]
    times = reproductive.TIMES
    labels = sorted({k.split("_")[0] for k in f if "_" in k})
    cols = [f"{k}_{t}" for k in labels for t in times]
    require(
        f.EnsemblID.is_unique
        and set(cols + ["GeneName", "EnsemblID"]) == set(f.columns)
        and len(labels) == 4
        and len(f) == 60333
        and f[cols].sum().between(8e5, 1.1e6).all(),
        "Check longitudinal columns",
    )
    y = f.loc[f.GeneName.isin(SUBS)].set_index("GeneName").loc[SUBS]
    require(
        len(y) == 2
        and [v.split(".")[0] for v in y.EnsemblID] == [IDENTITY[k][0] for k in SUBS],
        "Check subunit genes",
    )
    a = y[cols].values.T.reshape(len(labels), len(times), 2)
    require((a > 0).all() and np.isfinite(a).all(), "Nonpositive TPM. Recheck offsets")
    rows = []
    for offset in [0, 0.1, 1]:
        v = np.log2(a + offset)
        d = v - v[:, 0:1, :]
        for i, h in enumerate(times):
            z = panel(d[:, i, :])
            both = (z[:, 0] < 0) & (z[:, 1] > 0)
            lo = np.min(z[:, 2])
            hi = np.max(z[:, 2])
            rows.append(
                {
                    "hours": h,
                    "TPM_offset": offset,
                    "series": len(a),
                    "C_lower": int((z[:, 0] < 0).sum()),
                    "M_higher": int((z[:, 1] > 0).sum()),
                    "both": int(both.sum()),
                    "M_minus_C_higher": int((z[:, 2] > 0).sum()),
                    **two(*z[:, :2].mean(axis=0)),
                    "min_relative": 2**lo,
                    "max_relative": 2**hi,
                }
            )
    table("uterine_series", rows)


def controls():
    """No reported pelvic pathology, excluding cross-study array duplicates."""
    m0, x0, probes = reference.load()
    m = m0.loc[~m0.overlap].copy()
    x = x0.loc[m.index]
    maps = {g: sorted(k for k, v in probes.items() if v == g) for g in SUBS}
    require(
        len(m) == 27 and all(len(v) == 3 for v in maps.values()), "Check control groups"
    )
    g = pd.DataFrame({name: x[p].median(axis=1) for name, p in maps.items()})
    g["M_minus_C"] = g.GCLM - g.GCLC
    groups = reference.prepared(m, g, "year")
    obs = reference.change(groups)
    p, n = reference.exact(groups)
    p_holm = holm(p)
    loo = np.asarray(
        [
            reference.change(
                reference.prepared(m.drop(index=i), g.drop(index=i), "year")
            )
            for i in g.index
        ]
    )
    probe = pd.Series(
        reference.change(reference.prepared(m, x, "year")), index=x.columns
    )
    grid = np.array(
        [[probe[c], probe[u], probe[u] - probe[c]] for c, u in product(*maps.values())]
    )
    out = []
    for j, label in enumerate(g.columns):
        out.append(
            {
                "feature": label,
                "secretory": int(m.phase.ne("PE").sum()),
                "proliferative": int(m.phase.eq("PE").sum()),
                "change": obs[j],
                "fold": 2 ** obs[j],
                "assignments": n,
                "p_abs": p[j],
                "holm_three": p_holm[j],
                "omit_min": loo[:, j].min(),
                "omit_max": loo[:, j].max(),
                "probe_min": grid[:, j].min(),
                "probe_max": grid[:, j].max(),
            }
        )
    table("cycle_controls", out)
    other = []
    for label, d, block in [
        ("primary", m, "year"),
        ("early only", m[m.phase != "MSE"], "year"),
        ("mid only", m[m.phase != "ESE"], "year"),
        ("same scan day", m, "date"),
    ]:
        groups = reference.prepared(d, g.loc[d.index], block)
        u = reference.change(groups)
        other.append(
            {
                "subset": label,
                "strata": len(groups),
                "samples": sum(len(a) for _, a, _ in groups),
                **two(*u[:2]),
            }
        )
    table("cycle_sensitivity", other)


def uterine_stroma():
    """Separate donor-level phase estimates. Phase is unrelated to a cessation clock."""
    out = []
    expect(
        "b10_PHASE_POSITIVE_CONTROL_PROTOCOL.md", "SEC_minus_PRO", "stromal-fibroblast"
    )
    expect("b10_SECRETORY_PROGRAM_PROTOCOL.md", "SEC_x_ENDO", "interaction")
    for study, cohort, prefix in [
        ("GSE266265", "discovery", "b10_"),
        ("E-MTAB-14039", "heca", "b10_heca_"),
    ]:
        design = pd.read_csv(source(prefix + "de_design.tsv"), sep="\t")
        info = json.loads(source(prefix + "de_provenance.json").read_text())
        other = json.loads(source("b10_" + cohort + "_provenance.json").read_text())
        require(
            design.donor_id.is_unique
            and info["cohort"] == other["cohort"] == cohort
            and info["contrast"] == "SEC_minus_PRO"
            and not other["synthetic"]
            and info["audit"]["n_donors"] == len(design)
            and np.linalg.matrix_rank(design.drop(columns="donor_id"))
            == info["audit"]["rank"]
            and design.SEC_minus_PRO.sum() == info["audit"]["secretory"],
            "Phase design differs",
        )
        for term, file, meta in [
            ("phase", prefix + "de_all.tsv.gz", info),
            (
                "phase by diagnosis",
                "b10_" + cohort + "_interaction_de_all.tsv.gz",
                other,
            ),
        ]:
            with gzip.open(source(file), "rb") as stream:
                sig = hashlib.file_digest(stream, "sha256").hexdigest()
            require(sig in meta["output_sha256"].values(), "Phase file mismatch")
            df = pd.read_csv(source(file), sep="\t", index_col=0)
            s = df.loc[[IDENTITY[g][0] for g in SUBS]]
            require(
                df.index.is_unique
                and s.fit_estimable.eq(True).all()
                and np.allclose(s.t * s.moderated_SE, s.logFC),
                "Phase coverage",
            )
            out.append(
                {
                    "study": study,
                    "term": term,
                    "people": len(design),
                    "secretory": design.SEC_minus_PRO.sum(),
                    **two(*s.logFC),
                    "C_SE": s.moderated_SE.iloc[0],
                    "M_SE": s.moderated_SE.iloc[1],
                }
            )
    table("phase_stroma", out)


def uterine_culture():
    a, m = cells.uterus_samples()
    ids = [IDENTITY[g][0] for g in SUBS]
    out = []
    for view, metadata in [
        ("regular", m[m.regular]),
        ("CPM", m[m.regular]),
        ("technical means", m),
    ]:
        vals = a[metadata.index].values
        denom = vals.sum(axis=0) / 1e6 if view == "CPM" else median_ratios(vals)
        y = np.log2(1 + a.loc[ids, metadata.index].values / denom)
        f = pd.DataFrame(y.T, index=metadata.index, columns=SUBS)
        block = (
            f.join(metadata[["donor", "diagnosis", "treatment"]])
            .groupby(["diagnosis", "donor", "treatment"])
            .mean()
        )
        for group in ["control", "PCOS"]:
            z = block.loc[group]
            delta = z.xs("EP", level="treatment") - z.xs("E2", level="treatment")
            require(delta.shape == (6, 2), "Paired schedule check")
            out.extend(
                [
                    {"group": group, "view": view, "contrast": "EP versus E2", **r}
                    for r in paired(delta)
                ]
            )
    table("uterine_schedules", out)


def ovarian():
    f = reproductive.ovarian_data()
    out = []
    for floor in [10, 50, 100]:
        for cell, d in f[f.n >= floor].groupby("type"):
            n = d.n.to_numpy()[:, None]
            val = d[SUBS].values
            q = d[[s + "_q" for s in SUBS]].values
            require(
                np.isfinite(q).all() and np.isfinite(val).all() and d.id.is_unique,
                "Missing ovarian subunits",
            )
            lo, hi = reproductive.bound_codes(q, n)
            j0 = np.maximum(lo.sum(axis=1) - n[:, 0], 0)
            j1 = hi.min(axis=1)
            out.append(
                {
                    "cell": cell,
                    "minimum_profiles": floor,
                    "donor_codes": len(d),
                    "studies": d.study.nunique(),
                    "nucleus_codes": int((d.profile == "nuclei").sum()),
                    "profiles": n.sum(),
                    "C_positive_means": (val[:, 0] > 0).sum(),
                    "M_positive_means": (val[:, 1] > 0).sum(),
                    "both_positive_means": (val > 0).all(axis=1).sum(),
                    "C_nonzero_detection_codes": (q[:, 0] > 0).sum(),
                    "M_nonzero_detection_codes": (q[:, 1] > 0).sum(),
                    "both_min_profiles": j0.sum(),
                    "both_max_profiles": j1.sum(),
                    "donors_with_guaranteed_co_detection": (j0 > 0).sum(),
                }
            )
    table("ovarian_coverage", out)


def main():
    biopsy_time()
    controls()
    uterine_stroma()
    uterine_culture()
    ovarian()
