"""Read vector chart geometry from the pinned IVMC figures, without copying artwork.

These readers are deliberately limited to the published panels. The plotted
proportions are rounded and cannot identify rates or track individual cells.
"""

import json
import re
from itertools import product

import numpy as np
from pypdf import PdfReader

from .io import expect, require, source, table

METADATA = "IV_sc_0_html.txt"
PROCESS = "IV_sc_0_qmd.txt"
PLOT = "IV_sc_1_qmd.txt"
PARAM = "IVMC_params.txt"
LABELS = "sc_leiden_res0.125_annot_"
TAG = "leiden_res0.125_annot"
BAR = "IV_barplot_" + TAG

# R's PDF device stored five line segments per six-stage curve.
SHORT = re.compile(r"(?m)^([\d.]+) ([\d.]+) m\n([\d.]+) ([\d.]+) l\nS$")
LABEL = re.compile(r"([\d.]+) ([\d.]+) Tm \(([\d.]+)\) Tj")
CURVE = re.compile(r"(?m)^([\d.]+ [\d.]+ m\n(?:[\d.]+ [\d.]+ l\n){5})S$")
COLOR = re.compile(r"(?m)^([\d.]+ [\d.]+ [\d.]+) SCN$")
BOX = re.compile(
    r"(?m)^([\d.]+ [\d.]+ [\d.]+) scn\n([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) re\n f$"
)


def layout():
    r = source(PARAM).read_text()

    def mapping(tag):
        z = r.split(tag + " <- c(", 1)[1].split("\n)", 1)[0]
        return dict(re.findall(r'"([^"]+)" = "([^"]+)"', z))

    stages = mapping("sc_timepoint_colors")
    colors = mapping(LABELS + "colors")
    labels = mapping(LABELS + "labels")
    paths = re.search(
        r"dat\$timepoint <- c\((.*?)\)\[dat\$timepoint\]",
        source(PROCESS).read_text(),
        re.DOTALL,
    )
    order = dict(re.findall(r'(\w+) = "([^"]+)"', paths[1]))
    require(
        len(order) == len(stages) == 6
        and list(order.values()) == list(stages)
        and list(labels) == list(colors)
        and len(colors) == 16,
        "Check stage and legend order",
    )
    expect(
        PLOT,
        "group_by(timepoint, leiden_res0.125_annot)",
        "group_by(timepoint, donor, leiden_res0.125_annot)",
        "mutate(perc = n / sum(n) * 100)",
        "levels = sc_timepoint_order",
        "levels = sc_leiden_res0.125_annot_order",
        "fct_rev(timepoint)",
        "coord_flip()",
        'linewidth = donor == "overall"',
        "scale_linewidth_manual(values = c(`TRUE` = 2, `FALSE` = 1))",
        'facet_wrap(~ leiden_res0.125_annot, scales = "free_y"',
    )
    return order, labels


def inventory(states, order):
    s = source(METADATA).read_text()
    # Read the printed table only. No script execution or saved cell identifiers.
    raw = re.search(
        r'<script type="application/json"[^>]*>(.*?)</script>', s, re.DOTALL
    )
    payload = json.loads(raw[1])["x"]
    fields = re.findall(r"<th>([^<]+)</th>", payload["container"])
    require(
        fields[4:7] == ["timepoint", "passage", "donor"], "Unexpected sample columns"
    )
    d = payload["data"]
    first = next(iter(order))
    require(
        len(d[5]) == 18
        and all(
            p == ("pre_psg" if code == first else "post_psg")
            for code, p in zip(d[4], d[5], strict=True)
        ),
        "Check passage labels",
    )
    donors = set(d[6])
    design = list(zip(d[6], d[4], strict=True))
    require(
        len(d) == 10
        and len(donors) == 3
        and None not in donors
        and len(design) == 18
        and set(design) == set(product(donors, order)),
        "Check organoid sampling grid",
    )
    sections = re.findall(r"<pre><code>(.*?)</code></pre>", s, re.DOTALL)
    pieces = [k for k in sections if "ciliated stress responsive" in k]
    require(len(pieces) == 1, "Check state counts")
    lines = [v.strip() for v in pieces[0].splitlines() if v.strip()]
    headers = [" ".join(v.split()) for v in lines[::2]]
    cells = [int(s) for row in lines[1::2] for s in row.split()]
    require(
        headers == [" ".join(states[j : j + 2]) for j in range(0, len(states), 2)]
        and len(cells) == len(states)
        and sum(cells) == 85628
        and min(cells) > 0
        and "[1] 20231 85628" in sections,
        "Check organoid cluster totals",
    )
    return dict(zip(states, cells, strict=True)), {
        "donor_codes": len(donors),
        "sample_rows": len(design),
        "pre_passage_rows": d[5].count("pre_psg"),
        "post_passage_rows": d[5].count("post_psg"),
        "passage_label_coincides_with_first_vs_later": True,
        "cells": sum(cells),
    }


def pdf(stem):
    f = PdfReader(source(stem + ".pdf"))
    require(len(f.pages) == 1, "Unexpected figure pagination")
    p = f.pages[0]
    return p.get_contents().get_data().decode("latin1"), p.extract_text().replace(
        "−", "-"
    )


def boxes(s):
    return [
        (clr, float(x), float(y), float(w), float(h))
        for clr, x, y, w, h in BOX.findall(s)
    ]


def legend(labels):
    s, text = pdf(BAR + "_legend")
    names = [re.sub(r"</?sup>", "", v) for v in labels.values()]
    colors = [clr for clr, *_ in boxes(s)]
    require(
        text.splitlines() == names and len(colors) == len(set(colors)) == len(names),
        "Unmatched palette or labels",
    )
    return dict(zip(colors, labels, strict=True))


def bars(stages, palette):
    s, text = pdf(BAR)
    ticks = [a for a, b, c, d in segments(s) if a == c and 3 < d - b < 4]
    labels = [float(v) for _, _, v in LABEL.findall(s)]
    require(
        text.splitlines()[:6] == list(reversed(stages))
        and labels == [0, 25, 50, 75, 100]
        and len(ticks) == 5,
        "Check the orientation of percentages",
    )
    scale, origin = fit_ticks(ticks, labels)
    z = boxes(s)
    levels = sorted({y for _, _, y, _, _ in z}, reverse=True)
    require(len(levels) == 6 and len(z) == 96, "Unexpected stacked bars")
    out = {}
    for y, stage in zip(levels, stages, strict=True):
        elements = [v for v in z if v[2] == y]
        require([v[0] for v in elements] == list(palette), "Check stack colors")
        last = origin + 100 * scale
        for clr, x, _, w, h in elements:
            require(
                w >= 0 and h > 0 and abs(x + w - last) < 0.02, "Discontinuous stack"
            )
            last = x
            out[palette[clr], stage] = w / scale
        require(abs(last - origin) < 0.02, "Check bar origin")
    return out


def segments(s):
    return [tuple(map(float, fields)) for fields in SHORT.findall(s)]


def fit_ticks(x, values):
    require(
        len(x) == len(values) >= 3
        and np.all(np.diff(x) > 0)
        and np.all(np.diff(values) > 0)
        and min(values) == 0,
        "Check ticks",
    )
    slope, origin = np.polyfit(values, x, 1)
    require(
        slope > 0 and np.max(np.abs(x - (np.array(values) * slope + origin))) < 0.012,
        "Nonlinear percentage axis",
    )
    return slope, origin


def axes(s):
    # Match horizontal tick marks to the adjacent printed y labels.
    ticks = [(c, d) for a, b, c, d in segments(s) if b == d and 3 < c - a < 4]
    labels = [tuple(map(float, v)) for v in LABEL.findall(s)]
    require(len(labels) == len(ticks) > 0, "Unmatched tick labels")
    v = []
    for x, y in ticks:
        candidates = [val for a, b, val in labels if 0 < x - a < 42 and 3 < y - b < 7]
        require(len(candidates) == 1, "Ambiguous tick")
        v.append((x, y, candidates[0]))
    return v


def curves(stem, stages, palette, facet):
    s, text = pdf(stem)
    for stage in stages:
        require(stage in text, "Unexpected stage")
    ticks = axes(s)
    stroke = list(COLOR.finditer(s))
    widths = list(re.finditer(r"(?m)^([\d.]+) w$", s))
    boundaries = [
        tuple(map(float, m))
        for m in re.findall(r"Q q ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) re W n", s)
    ]
    out = {}
    for obj in CURVE.finditer(s):
        color = [z[1] for z in stroke if z.start() < obj.start()][-1]
        w = float([z[1] for z in widths if z.start() < obj.start()][-1])
        require(
            w in ([2.13, 4.27] if facet else [2.13]) and color in palette,
            "Unknown trajectory",
        )
        name = palette[color]
        xy = np.array(
            [[float(i) for i in line.split()[:2]] for line in obj[1].splitlines()]
        )
        x, y = xy.T
        require(
            np.max(np.abs(np.diff(x) - np.mean(np.diff(x)))) < 0.015,
            "Check stage positions",
        )
        boxes_here = [
            (a, b, r, t)
            for a, b, r, t in boundaries
            if a > 0
            and a < x.min()
            and a + r > x.max()
            and b < y.min()
            and b + t > y.max()
        ]
        require(len(boxes_here) == 1, "Check panel clipping boundaries")
        a, b, _r, t = boxes_here[0]
        active = [
            (ty, val) for tx, ty, val in ticks if abs(tx - a) < 0.01 and b < ty < b + t
        ]
        scale, origin = fit_ticks(*zip(*sorted(active), strict=True))
        pct = (y - origin) / scale
        require(min(pct) >= -0.012 and max(pct) <= 100.012, "Out-of-range trajectory")
        for stage, num in zip(stages, pct, strict=True):
            key = (name, stage)
            p = out.setdefault(key, {"pooled": [], "other": []})
            p["other" if facet and w == 2.13 else "pooled"].append(max(0, num))
    for v in out.values():
        require(
            len(v["pooled"]) == 1 and len(v["other"]) == (3 if facet else 0),
            "Unexpected donor curves",
        )
    return out


def validate_margins(x, totals):
    """Can some positive mixture of pooled stages reproduce the printed totals?"""
    x = np.asarray(x, dtype=float)
    y = np.asarray(totals, dtype=float)
    require(
        np.all(np.isfinite(x))
        and np.min(x) >= 0
        and x.ndim == 2
        and np.all(np.isfinite(y))
        and len(y) == len(x)
        and np.min(y) > 0,
        "Check state table",
    )
    w, _, rank, _ = np.linalg.lstsq(x / 100, y, rcond=None)
    err = np.abs(x @ w / 100 - y).max()
    require(
        rank == x.shape[1] and np.min(w) > 0 and abs(w.sum() - y.sum()) < 5 and err < 2,
        "Incompatible state and pooled-stage margins",
    )
    return err


def proportions(states):
    order, lab = layout()
    stages = list(order.values())
    totals, audit = inventory(states, order)
    require(set(totals) == set(lab), "Review state-name mapping")
    palette = legend(lab)
    b = bars(stages, palette)
    f = curves("IV_cluster_" + TAG, stages, palette, True)
    c = {}
    for suffix in ["nonciliated", "ciliated"]:
        z = curves("IV_" + TAG + "_" + suffix, stages, palette, False)
        require(
            not set(z) & set(c)
            and all(("ciliated" in k[0]) == (suffix == "ciliated") for k in z),
            "Check separate abundance figures",
        )
        c.update(z)
    require(set(b) == set(f) == set(c) == set(product(lab, stages)), "Chart coverage")
    errors = [max(abs(b[k] - v[k]["pooled"][0]) for k in b) for v in [f, c]]
    require(
        max(errors) < 0.01
        and all(
            min(f[k]["other"]) - 0.01 <= b[k] <= max(f[k]["other"]) + 0.01 for k in b
        ),
        "Recheck independent figure readings or donor ranges",
    )
    x = np.array([[b[name, t] for t in stages] for name in lab])
    max_sum_error = np.max(np.abs(x.sum(axis=0) - 100))
    require(max_sum_error < 0.01, "Check proportion totals")
    residual = validate_margins(x, [totals[n] for n in lab])
    rows = []
    for j, t in enumerate(stages):
        for name in lab:
            k = (name, t)
            v = f[k]["other"]
            rows.append(
                {
                    "index": j,
                    "stage": t,
                    "passage_label": "pre_psg" if j == 0 else "post_psg",
                    "state": name,
                    "cells_across_all_stages": totals[name],
                    "approx_pooled_percent": round(b[k], 2),
                    "approx_min_of_three_percent": round(min(v), 2),
                    "approx_max_of_three_percent": round(max(v), 2),
                }
            )
    table("epi_composition", rows)
    return {
        **audit,
        "stage_count": len(stages),
        "source": "Pooled bar widths, checked against pooled curves and anonymous donor ranges",
        "maximum_bar_facet_difference_pp": errors[0],
        "maximum_bar_grouped_curves_difference_pp": errors[1],
        "maximum_stage_sum_error_pp": max_sum_error,
        "maximum_error_fitting_cell_state_totals_cells": residual,
    }
