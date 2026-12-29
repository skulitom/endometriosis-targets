"""An explicit pathology-negative uterine reference, retaining scan and phase information."""

from __future__ import annotations

import csv
from itertools import combinations, product
from math import comb

import numpy as np
import pandas as pd

from .arrays import annotation
from .io import expect, report, source, table
from .scores import CORE, GENES, PRIMARY, holm, summary, value_matrix


def load():
    expect(
        "b191_pipeline_19_shared_arrays_and_campaign_split.py",
        "INTENSITY_TOLERANCE = 0.051",
    )
    expect(
        "b191_pipeline_5_gse51981_scandates.py", "scan_date", "scan_time", "cel_file"
    )
    scans = pd.read_csv(
        source("b191_gse51981_scan_dates_20261026.csv"), keep_default_na=False
    ).set_index("gsm")
    pairs = pd.read_csv(source("b191_gse4888_gse51981_intensity_identity_20261214.csv"))
    pos = pairs.pair_type.eq("timestamp-matched pair")
    control = pairs.pair_type.eq("mismatched reference pair")
    if not (
        pos.sum() == control.sum() == 7
        and pairs.loc[pos, "fraction_cells_equal_within_tolerance"].eq(1).all()
        and (pairs.loc[control, "fraction_cells_equal_within_tolerance"] < 0.02).all()
        and pairs.loc[pos, "gsm_gse4888"].nunique() == 7
        and pairs.loc[pos, "gsm_gse51981"].nunique() == 7
    ):
        raise ValueError("Review array overlap")
    match = set(pairs.loc[pos, "gsm_gse51981"])
    if not match.issubset(scans.index) or not set(pairs.loc[pos, "gsm_gse4888"]) <= set(
        pd.read_csv(source("cycle4888_samples.csv"))["sample"]
    ):
        raise ValueError("Array overlap keys changed")
    probes = annotation("GSE7305_family.soft.gz")
    retain = {p: g for p, g in probes.items() if g in GENES}
    headers = {}
    values = {}
    with source("gse51981_matrix.txt").open("rt", encoding="utf8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        for r in rows:
            if not r:
                continue
            if r[0] == "!series_matrix_table_begin":
                break
            if r[0].startswith("!Sample_"):
                key = r[0][8:]
                if key == "characteristics_ch1":
                    key = r[1].split(": ")[0]
                    headers[key] = [s.split(": ", 1)[1] for s in r[1:]]
                elif key in (
                    "platform_id",
                    "geo_accession",
                    "organism_ch1",
                    "source_name_ch1",
                    "data_processing",
                    "title",
                ):
                    headers[key] = r[1:]
            if r[0] == "!Series_pubmed_id" and r[1] != "25243856":
                raise ValueError("Review GEO record")
        ids = headers["geo_accession"]
        if (
            len(set(ids)) != 148
            or set(ids) != set(scans.index)
            or len(scans) != 148
            or next(rows) != ["ID_REF", *ids]
            or set(headers["platform_id"]) != {"GPL570"}
            or set(headers["organism_ch1"]) != {"Homo sapiens"}
            or not all("GCRMA" in s for s in headers["data_processing"])
        ):
            raise ValueError("Check donor columns and array platform")
        for r in rows:
            if not r:
                continue
            if r[0] == "!series_matrix_table_end":
                break
            if r[0] in retain:
                if r[0] in values or len(r) != 149:
                    raise ValueError("Probe table changed")
                values[r[0]] = np.asarray(r[1:], float)
        else:
            raise ValueError("Missing end of array matrix")
    a = pd.DataFrame(values, index=ids)
    if (
        not np.isfinite(a.values).all()
        or set(retain) != set(values)
        or a.max().max() > 25
    ):
        raise ValueError("Unexpected probe scale or ambiguity")
    m = pd.DataFrame(headers, index=ids)
    m["phase"] = m.tissue.map(
        {
            "Proliferative Endometrial tissue": "PE",
            "Early Secretory Endometrial tissue": "ESE",
            "Mid-Secretory Endometrial tissue": "MSE",
            "Late Secretory Endometrial tissue": "LSE",
            "Unknown": "",
        }
    )
    m["group"] = m.source_name_ch1.map(
        lambda s: (
            "normal"
            if s == "Non-Endometriosis_No Uterine Pelvic Pathology"
            else "other_pathology"
            if s == "Non-Endometriosis_Uterine Pelvic Pathology"
            else "endometriosis"
            if s.startswith("Endometriosis_")
            else ""
        )
    )
    k = scans.loc[ids]
    diagnosis = np.where(
        m.group == "endometriosis", "Endometriosis", "Non-Endometriosis"
    )
    if not (
        m.group.equals(k.group)
        and m.phase.equals(k.phase)
        and (m["endometriosis/no endometriosis"] == diagnosis).all()
        and (
            m.loc[m.group == "normal", "endometriosis severity"]
            == "No Uterine Pelvic Pathology"
        ).all()
    ):
        raise ValueError("Resolve metadata disagreement")
    m["year"] = k.scan_date.str[:4]
    m["date"] = k.scan_date
    m["overlap"] = m.index.isin(match)
    normal = m[m.group == "normal"].copy()
    if not (
        len(normal) == 34
        and normal.phase.isin(["PE", "ESE", "MSE"]).all()
        and (normal.overlap == normal.year.isin(["2004", "2005"])).all()
        and normal.overlap.sum() == 7
        and set(normal.year) == {"2004", "2005", "2010", "2011"}
    ):
        raise ValueError("No valid independent reference")
    return normal, a.loc[normal.index], retain


def prepared(m, x, stratify):
    if not m.index.equals(x.index):
        raise ValueError("Misaligned profiles")
    groups = []
    for name, d in m.groupby(stratify):
        secretory = d.phase.ne("PE").to_numpy()
        if not secretory.all() and secretory.any():
            groups.append((name, x.loc[d.index].to_numpy(), secretory))
    if not groups:
        raise ValueError("No overlapping group")
    return groups


def change(groups):
    n = sum(len(v) for _, v, _ in groups)
    return (
        sum(len(v) * (v[q].mean(axis=0) - v[~q].mean(axis=0)) for _, v, q in groups) / n
    )


def exact(groups):
    """All assignments in two years. Count tails of the weighted sum by sorted lookup."""
    if len(groups) != 2:
        raise ValueError("Two-year primary design required")
    obs = change(groups)
    denom = sum(len(v) for _, v, _ in groups)
    pieces = []
    for _, v, q in groups:
        n, k = len(v), int(q.sum())
        ids = np.array(list(combinations(range(n), k)))
        if len(ids) != comb(n, k):
            raise ValueError("Incomplete assignments")
        s = v[ids].sum(axis=1)
        pieces.append((n / denom) * (s / k - (v.sum(axis=0) - s) / (n - k)))
    a, b = pieces
    total = len(a) * len(b)
    p = []
    for j, threshold in enumerate(np.abs(obs)):
        if threshold < 1e-10:
            p.append(1.0)
            continue
        ordered = np.sort(b[:, j])
        below = np.searchsorted(ordered, -threshold - a[:, j] + 1e-10, side="right")
        above = len(b) - np.searchsorted(
            ordered, threshold - a[:, j] - 1e-10, side="left"
        )
        p.append((below + above).sum() / total)
    return np.asarray(p), total


def main():
    m_all, x_all, probes = load()
    m = m_all.loc[~m_all.overlap].copy()
    x = x_all.loc[m.index]
    mapped = {g: sorted(k for k, v in probes.items() if v == g) for g in GENES}

    def collapse(d):
        return pd.DataFrame({g: d[p].median(axis=1) for g, p in mapped.items()})

    genes = collapse(x)
    gp = prepared(m, genes, "year")
    gc = change(gp)
    if sum(len(v) for _, v, _ in gp) != 27:
        raise ValueError("Reference coverage")
    table(
        "reference_genes",
        [
            {"gene": g, "n_probes": len(mapped[g]), "change": v}
            for g, v in zip(GENES, gc, strict=True)
        ],
    )
    score = pd.DataFrame(
        value_matrix(genes[list(CORE)])[:, :3], columns=PRIMARY, index=m.index
    )
    groups = prepared(m, score, "year")
    obs = change(groups)
    p, n = exact(groups)
    adjusted = holm(p)
    low_high = []
    for i in m.index:
        low_high.append(change(prepared(m.drop(index=i), score.drop(index=i), "year")))
    diff = pd.Series(change(prepared(m, x, "year")), index=x.columns)
    probe_grid = np.stack(
        [
            value_matrix(diff[list(choice)].to_numpy())[:3]
            for choice in product(*(mapped[k] for k in CORE[:3]), [mapped["GCLM"][0]])
        ]
    )
    table(
        "reference_results",
        [
            {
                "score": s,
                "log2_change": obs[j],
                "ratio": 2 ** obs[j],
                "assignments": n,
                "p_abs": p[j],
                "holm_absolute": adjusted[j],
                "omit_one_low": np.min(low_high, axis=0)[j],
                "omit_one_high": np.max(low_high, axis=0)[j],
                "probe_combinations": len(probe_grid),
                "probe_low": probe_grid[:, j].min(),
                "probe_high": probe_grid[:, j].max(),
                "probe_directions_same": ((probe_grid[:, j] * obs[j]) > 0).sum(),
            }
            for j, s in enumerate(PRIMARY)
        ],
    )
    highest = x[[x[mapped[g]].var().idxmax() for g in GENES]].set_axis(GENES, axis=1)
    m_all["all"] = m["all"] = "all"
    sensitivity = []
    for kind, meta, df, block in [
        ("primary", m, genes, "year"),
        ("early only", m[m.phase != "MSE"], genes, "year"),
        ("mid only", m[m.phase != "ESE"], genes, "year"),
        ("same scan day", m, genes, "date"),
        ("highest variance probe", m, highest, "year"),
        ("unadjusted", m, genes, "all"),
        ("including overlapping samples", m_all, collapse(x_all), "all"),
    ]:
        z = prepared(meta, df.loc[meta.index], block)
        n = sum(len(v) for _, v, _ in z)
        ns = sum(int(y.sum()) for _, v, y in z)
        sensitivity.append(
            dict(
                method=kind,
                n=n,
                n_secretory=ns,
                n_proliferative=n - ns,
                strata=len(z),
                **summary(dict(zip(GENES, change(z), strict=True))),
            )
        )
    table("reference_sensitivity", sensitivity)
    report(
        "reference_design",
        {
            "all_samples": 148,
            "negative_pathology": len(m_all),
            "excluded_overlap": m_all.overlap.sum(),
            "included": len(m),
            "years": {
                k: {"proliferative": (~y).sum(), "secretory": y.sum()}
                for k, v, y in groups
            },
            "probe_counts": {g: len(v) for g, v in mapped.items()},
            "phase_counts": m.phase.value_counts().to_dict(),
        },
    )
