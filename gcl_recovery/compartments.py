"""Evaluate the GCL split by cell class, site and comparator using shared inputs."""

from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, t

from glutathione import arrays, bulk, cells, cultures
from glutathione.io import expect, source
from glutathione.scores import GENES, median_ratios

from .contrasts import IDENTITY, SUBS, paired, two, unpaired
from .io import require, table

A = "GSE179640"
B = "GSE213216"


def design(study):
    z = pd.read_csv(source(f"{study}_pseudobulk_samples.tsv"), sep="\t")
    m = pd.read_csv(source(f"m0_{study}_samples.tsv"), sep="\t").rename(
        columns={
            "patient_id": "donor_id",
            "site_class": "site_code",
            "curated_disease": "condition",
        }
    )
    keys = ["donor_id", "site_code"]
    z = z[
        z.lineage.isin(["stromal_fibroblast", "epithelial"])
        & z.site_code.isin(["EuE", "EcP"])
    ]
    u = z.merge(
        m[keys + ["condition"]].drop_duplicates(),
        on=keys,
        how="left",
        validate="many_to_one",
    )
    require(
        u.condition.isin(["Endometriosis", "ENDO", "non-ENDO"]).all()
        and not u.duplicated(keys + ["lineage"]).any()
        and u[u.site_code == "EcP"].condition.isin(["Endometriosis", "ENDO"]).all(),
        "Unexpected donor coding",
    )
    return u


def marginal_band(beta, stat, df, family):
    """Use conservative t critical values and allow for six-decimal rounding."""
    e = 0.0000005
    require(
        beta * stat > 0 and abs(stat) > e and df > 0 and family >= 1,
        "Invalid source statistic",
    )
    se_max = (abs(beta) + e) / (abs(stat) - e)
    radius = e + se_max * t.ppf(1 - 0.05 / (2 * family), df)
    return beta - radius, beta + radius


def by_cell():
    expect("discovery_method.txt", "paired_donors", 'site_case="EcP", site_ref="EuE"')
    expect("estimation_method.txt", "t_stat = coef / se", "df_tot = float(df_res + d0)")
    expect(
        "external_method.txt",
        "fit_213_prim = limma_duplicate_correlation_gls(Y_213",
        "X_213_prim = np.column_stack([np.ones(len(eue_ecp_m)), is_ecp_213])",
    )
    rows = []
    details = []
    sets = {}
    for study, lin, name in [
        (A, "stromal_fibroblast", "GSE179640_DE_stromal_fibroblast_EcP_vs_EuE.tsv"),
        (A, "epithelial", "GSE179640_DE_epithelial_EcP_vs_EuE.tsv"),
        (B, "stromal_fibroblast", "GSE213216_stromal_DE_EcP_vs_EuE.tsv"),
    ]:
        d = design(study)
        u = d[d.lineage == lin]
        a = set(u[u.site_code == "EcP"].donor_id)
        b = set(u[u.site_code == "EuE"].donor_id)
        sets[(study, lin)] = a & b
        first = study == A
        n = len(a & b) if first else len(a | b)
        other = (u.loc[u.site_code == "EuE", "condition"] == "non-ENDO").sum()
        require(other == (0 if first else 2), "Reference group changed")
        c = pd.read_csv(
            source(name), sep="\t", keep_default_na=False, float_precision="round_trip"
        )
        require(
            c.ensembl_gene_id.is_unique
            and np.allclose(
                false_discovery_control(c.p), c.q_bh, rtol=1e-7, atol=1e-10
            ),
            "BH mismatch",
        )
        s = c[~c.symbol.duplicated(keep=False)].set_index("symbol").loc[SUBS]
        ref = "affected lining" if first else "uterine, 7 affected and 2 non-ENDO"
        base = {
            "study": study,
            "lineage": lin,
            "reference": ref,
            "people_in_model": n,
            "paired_people": len(a & b),
        }
        lo = []
        hi = []
        for g, r in s.iterrows():
            require(r.ensembl_gene_id == IDENTITY[g][0], "ID mismatch")
            y = r.logFC_EcP_vs_EuE
            df = n - 1 if first else n - 2
            require(
                r.p <= 2 * t.sf(abs(r.t) - 0.0000005, df) + 1e-7,
                "Review effective degrees of freedom",
            )
            bounds = marginal_band(y, r.t, df, 4 if first else 2)
            lo.append(bounds[0])
            hi.append(bounds[1])
            details.append(
                {
                    **base,
                    "gene": g,
                    "log2": y,
                    "fold": 2**y,
                    "source_p": r.p,
                    "source_BH": r.q_bh,
                    "family": 4 if first else 2,
                    "reference_df": df,
                    "low_fold": 2 ** lo[-1],
                    "high_fold": 2 ** hi[-1],
                }
            )
        rows.append(
            {
                **base,
                **two(*s.logFC_EcP_vs_EuE),
                "relative_low": 2 ** (lo[1] - hi[0]),
                "relative_high": 2 ** (hi[1] - lo[0]),
            }
        )
    require(
        [r["paired_people"] for r in rows] == [8, 7, 4]
        and len(sets[(A, "epithelial")] & sets[(A, "stromal_fibroblast")]) == 7,
        "Pairing changed",
    )
    table("cell_subunits", details)
    table("cell_split", rows)


def culture_groups():
    lab, x, panel, fp, _ = cultures.load()
    counts, cg, duplicate, labels = cells.gc_load()
    j = [GENES.index(k) for k in SUBS]
    cases = [
        (
            "GSE87809",
            "ovarian lesion stroma",
            "separate uterine stroma",
            lab,
            x,
            panel[j],
            fp[j],
        ),
        (
            "GSE192636",
            "granulosa, ovarian endometriosis",
            "granulosa, tubal infertility",
            labels,
            counts,
            cg[j],
            None,
        ),
    ]
    result = []
    for key, test, ref, group, total, raw, fpkm in cases:
        views = {
            "log2(median ratio normalized + 1)": np.log2(
                raw / median_ratios(total) + 1
            ),
            "log2(CPM + 0.5)": np.log2(raw / total.sum(axis=0) * 1e6 + 0.5),
        }
        if (raw > 0).all():
            views["log2(CPM)"] = np.log2(raw / total.sum(axis=0) * 1e6)
        if fpkm is not None:
            views["log2(FPKM + 1)"] = np.log2(fpkm + 1)
        else:
            views["log2(unique ID factors + 1)"] = np.log2(
                raw / median_ratios(total[~duplicate]) + 1
            )
        for view, y in views.items():
            for r in unpaired(y.T, group):
                result.append(
                    {"study": key, "test": test, "reference": ref, "scale": view, **r}
                )
    table("primary_cultures", result)


def paired_bulk():
    out = []
    probes = []
    for ovarian in [False, True]:
        probe = {g: [] for g in SUBS}
        a, b, phase, _ = arrays.load_arms(ovarian, probe)
        d = (a[SUBS] - b[SUBS]).to_numpy()
        base = {
            "study": "GSE37837" if ovarian else "GSE11691",
            "unit": "source array difference"
            if ovarian
            else "log2(1 + MAS5) difference",
        }
        for group in ["all"] + (sorted(set(phase)) if ovarian else []):
            mask = phase == group if group != "all" else np.ones(len(d), bool)
            out.extend([{**base, "phase": group, **r} for r in paired(d[mask])])
            splits = np.array(
                [
                    paired(np.column_stack([c[mask], m[mask]]))[-1]["change"]
                    for c, m in product(*[probe[k] for k in SUBS])
                ]
            )
            probes.append(
                {
                    **base,
                    "phase": group,
                    "combinations": len(splits),
                    "min_M_minus_C": splits.min(),
                    "max_M_minus_C": splits.max(),
                    "positive": (splits > 0).sum(),
                }
            )
    table("paired_tissue", out)
    table("paired_probes", probes)
    d = bulk.validate_bulk()
    existing = []
    for key, tag, ref, n in [
        ("GSE105764", "rna_EC_EU", "affected uterine lining", 8),
        ("GSE86534", "array_EC_EU", "affected uterine lining", 4),
        ("GSE86534", "array_EC_NO", "adjacent ovary", 4),
    ]:
        c, m = d.loc[SUBS, tag + "_effect"]
        qc, qm = d.loc[SUBS, tag + "_q_BH"]
        existing.append(
            {
                "study": key,
                "reference": ref,
                "pairs": n,
                "C": c,
                "M": m,
                "M_minus_C": m - c,
                "C_BH": qc,
                "M_BH": qm,
                "scale": "log2(CPM + 0.5)" if n == 8 else "processed array",
            }
        )
    table("ovarian_tissue", existing)


def main():
    by_cell()
    culture_groups()
    paired_bulk()
