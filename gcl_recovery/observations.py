"""Real human examples that check measurement assumptions, never calibration for lesions."""

from itertools import product

import numpy as np
import pandas as pd
from pypdf import PdfReader

from .io import expect, report, require, source, table


def bands(img, window, threshold, min_width):
    """Extract row midpoints of horizontal strokes in a verified plotting window."""
    x0, x1, y0, y1 = window
    n_dark = (img[y0:y1, x0:x1] < threshold).sum(axis=1)
    rows = np.where(n_dark >= min_width)[0] + y0
    require(len(rows) > 0, "No line detected")
    runs = np.split(rows, np.where(np.diff(rows) > 1)[0] + 1)
    return np.array([(r[0] + r[-1]) / 2 for r in runs if len(r) >= 4])


def centers(image, threshold):
    ticks = bands(image, (255, 285, 201, 750), threshold, 20)
    require(
        ticks.shape == (4,) and np.allclose(np.diff(ticks), 168.5, atol=1),
        "Review axis calibration",
    )
    windows = [(318, 404, 285, 475), (434, 520, 671, 726), (552, 638, 582, 683)]
    means = []
    for window in windows:
        points = bands(image, window, threshold, 65)
        require(points.shape == (1,), "Review mean bar detection")
        means.append(points[0])
    return np.r_[ticks, means]


def read_values(lines):
    """Figure axis is total glutathione in nmol/mg protein."""
    ticks = lines[:4]
    y = lines[4:]
    vals = (ticks[-1] - y) * 150 / (ticks[-1] - ticks[0])
    control, endpoint, after = vals
    require(0 < endpoint < after < control, "Check selected figure groups")
    return np.r_[vals, after / control, (after - endpoint) / (control - endpoint)]


def figure():
    pdf = PdfReader(source("pmid37716594.pdf"))
    s = pdf.pages[7].extract_text()
    t = " ".join(pdf.pages[5].extract_text().split())
    require(
        len(pdf.pages) == 13
        and "Figure 4:" in s
        and "(C) HepG2" in s
        and s.count("total glutathione") >= 3
        and "technical replicates" in s
        and "30% of control glutathione content" in t,
        "Check source and experiment description",
    )
    (im,) = pdf.pages[7].images
    require(im.image.size == (1778, 2285), "Figure resolution changed")
    crop = np.asarray(im.image.convert("L"))[15:815, 900:1570]
    lines = centers(crop, 128)
    estimates = read_values(lines)
    # Independent displacement of each outer tick or mean bar. Middle ticks validate the axis.
    variants = []
    for intensity in (65, 128, 195):
        base = centers(crop, intensity)
        variants.append(read_values(base))
        for offsets in product([-2.0, 2.0], repeat=5):
            variant = base.copy()
            variant[[0, 3, 4, 5, 6]] += offsets
            variants.append(read_values(variant))
    low = np.min(variants, axis=0)
    high = np.max(variants, axis=0)
    records = []
    for i, label in enumerate(
        [
            "parallel vehicle",
            "at removal",
            "vehicle 24 h later",
            "post / parallel vehicle",
            "fraction of group gap closed",
        ]
    ):
        records.append(
            {
                "group_or_quantity": label,
                "units": "nmol/mg protein" if i < 3 else "fraction",
                "approximate": round(estimates[i], 3),
                "pixel_sensitivity_min": round(low[i], 3),
                "pixel_sensitivity_max": round(high[i], 3),
            }
        )
    require(abs(estimates[3] - 0.30) < 0.05, "Compare with paper's coarse description")
    table("human_removal", records)
    report(
        "human_removal_design",
        {
            "source": "Yiew et al., Molecular Metabolism 2023, Fig. 4C, PMID 37716594",
            "doi": "10.1016/j.molmet.2023.101808",
            "cells": "HepG2, human cancer line",
            "post_removal_hours": [24],
            "readout": "total glutathione per mg protein, source definition",
            "own_pre_exposure_baseline": False,
            "simultaneous_48h_control_verified": False,
            "separate_cultures": True,
            "concurrent_post_treatment_arm_included": False,
            "same_cell_trajectory": False,
            "tick_centers": lines[:4].tolist(),
            "mean_centers": lines[4:].tolist(),
            "note": "Group means only. Pixel perturbations are reading sensitivity, not biological intervals.",
            "reduced_GSH_specific": False,
            "direct_production_measured": False,
            "half_return_hours": None,
            "production_rate": None,
            "recovered_fraction_own_deficit": None,
            "transfer_to_endometriosis": False,
        },
    )


METABOLITES = {
    "gamma-L-Glutamyl-L-cysteine": "GCL product",
    "Glutathione": "glutathione",
    "Glutathione disulfide": "glutathione disulfide",
}


def storage():
    expect("storage_ref.txt", "Nemkov", "Data Sheet 1.CSV", "833242")
    expect(
        "storage_units.txt", "Time point of measurement in weeks.", "Data Sheet 1.CSV"
    )
    d = pd.read_csv(
        source("storage.csv"), usecols=["Time", "Sample", "Additive", *METABOLITES]
    )
    d = d.loc[d.Additive.eq("01-Ctrl AS3")].copy()
    # Codes label series, not verified individual donor identities. Use the explicit day token.
    d["code"] = d.Sample.str.extract(r"_(P\d+)-", expand=False)
    d["day"] = d.Sample.str.extract(r"-D(\d+)_", expand=False).astype(int)
    days = [7, 14, 21, 28, 35, 41]
    require(
        len(d) == 36
        and d.code.nunique() == 6
        and d.Sample.is_unique
        and d.groupby(["code", "day"]).size().eq(1).all()
        and d.code.notna().all()
        and d.Time.map(dict(enumerate(days, 1))).equals(d.day)
        and (d[list(METABOLITES)] > 0).all(axis=None)
        and np.isfinite(d[list(METABOLITES)]).all(axis=None),
        "Unrecognized storage series",
    )
    rows = []
    ratios = {}
    for name, label in METABOLITES.items():
        a = d.pivot(index="code", columns="day", values=name)[days]
        require(
            a.shape == (6, 6) and not a.isna().any(axis=None),
            "Unbalanced time coverage",
        )
        rel = a.div(a[7], axis=0)
        ratios[label] = rel
        for day in days:
            q = rel[day]
            rows.append(
                {
                    "metabolite": label,
                    "day": day,
                    "series": len(q),
                    "above_first": (q > 1).sum(),
                    "below_first": (q < 1).sum(),
                    "median_within_code_fold": q.median(),
                    "p25": q.quantile(0.25),
                    "p75": q.quantile(0.75),
                    "ratio_of_medians": a[day].median() / a[7].median(),
                    "omit_one_median_low": min(q.drop(i).median() for i in q.index),
                    "omit_one_median_high": max(q.drop(i).median() for i in q.index),
                }
            )
    table("storage", rows)
    c, h = ratios["GCL product"], ratios["glutathione"]
    table(
        "storage_directions",
        [
            {
                "day": day,
                "series": len(c),
                "product_up_GSH_down": ((c[day] > 1) & (h[day] < 1)).sum(),
                "product_down_GSH_up": ((c[day] < 1) & (h[day] > 1)).sum(),
                "both_up": ((c[day] > 1) & (h[day] > 1)).sum(),
                "both_down": ((c[day] < 1) & (h[day] < 1)).sum(),
                "at_least_one_unchanged": ((c[day] == 1) | (h[day] == 1)).sum(),
            }
            for day in days
        ],
    )


def main():
    figure()
    storage()
