"""Recheck a public example of incorporation in two human cancer lines, not a flux fit."""

import json
import re

import numpy as np
import pandas as pd

from .io import expect, source, table


def main():
    expect(
        "b418_readme2.md", "three cancer cell lines", "m+4 cysteine", "m+5 glutamine"
    )
    raw = source("b418_three-cell-lines.json").read_text()
    meta = json.loads(re.sub(r",\s*}", "}", re.sub(r"(?m)^\s*#.*$", "", raw)))
    rows, coverage = [], []
    for mode in ["pos", "neg"]:
        info = {v["name"]: v for k, v in meta.items() if "_" + mode + "_" in k}
        with pd.ExcelFile(
            source("b418_three-cell-lines_cys-gln-tracing_pairs_" + mode + ".xlsx")
        ) as data:
            for label in ["cys", "gln"]:
                sheets = {}
                for k in ["parent_area", "heavy_area", "perc_label"]:
                    a = data.parse(k + "_" + label).set_index("pair_id")
                    if not a.index.is_unique:
                        raise ValueError("Duplicate pair identifiers")
                    sheets[k] = a
                p = sheets["perc_label"]
                for compound in ("GSH", "GSSG"):
                    subset = p.loc[p.known_anno.eq(compound)]
                    coverage.append(
                        {
                            "mode": mode,
                            "label": label,
                            "source_annotation": compound,
                            "pairs": len(subset),
                            "assigned_both": subset.Label_set.eq("cys, gln").sum(),
                        }
                    )
                # Preserve the second negative-mode candidate. Never choose by size of signal.
                g = p[p.known_anno.eq("GSH") & p.name.eq("Glutathione")]
                for ix, r in g.iterrows():
                    if not (
                        r.label == label
                        and r.polarity == mode
                        and 307.07 < r.MW_parent < 307.10
                    ):
                        raise ValueError("Annotation changed")
                    support = (
                        "both tracers"
                        if r.Label_set == "cys, gln"
                        else "one tracer only"
                    )
                    for line in ["HCT116", "HUH7"]:
                        a = []
                        for group, code in [(label.title(), label), ("vec", "None")]:
                            cols = [f"{line}_{group}_{i}" for i in [1, 2]]
                            if not all(
                                info[c]["label"] == code
                                and info[c]["type"] == "sample"
                                and info[c]["group"].startswith(line + ",")
                                for c in cols
                            ):
                                raise ValueError("Tracer sample mismatch")
                            parent = sheets["parent_area"].loc[ix, cols].to_numpy(float)
                            heavy = sheets["heavy_area"].loc[ix, cols].to_numpy(float)
                            if (
                                not np.isfinite([parent, heavy]).all()
                                or np.minimum(parent, heavy).min() < 0
                            ):
                                raise ValueError("Invalid source peak pair")
                            frac = heavy / (parent + heavy)
                            if not np.allclose(
                                frac, r[cols].to_numpy(float), atol=1e-7, rtol=1e-7
                            ):
                                raise ValueError(
                                    "Reported fraction did not match area calculation"
                                )
                            a.append(frac)
                        rows.append(
                            {
                                "line": line,
                                "mode": mode,
                                "precursor": label,
                                "candidate": support,
                                "source_parent_RT": r.RT_parent,
                                "entries_per_group": 2,
                                "mean_pair_fraction": a[0].mean(),
                                "smaller": a[0].min(),
                                "larger": a[0].max(),
                                "background_mean": a[1].mean(),
                                "above_all_background": a[0].min() > a[1].max(),
                            }
                        )
    table("tracer_candidates", coverage)
    table("tracer_pair_fractions", rows)
