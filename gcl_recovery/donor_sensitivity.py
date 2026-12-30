"""Further checks of the composition, reference identity and donor weighting."""

from itertools import product

import pandas as pd

from glutathione import io as prior

from .allocation import erase_threshold, restricted_mean
from .contrasts import CORE
from .io import OUT, require, table

SITES = {"EcP": "EcP", "EcO": "EcO", "Ctrl": "Ctrl_EuE", "EuE": "EuE", "EcPA": "AdjP"}
CLASSES = {"Stromal": "stromal_fibroblast", "Epithelial": "epithelial"}


def validate_sites(caps):
    m = pd.read_csv(prior.source("m0_GSE179640_samples.tsv"), sep="\t")
    d = m[m.included_discovery_scrna].copy()
    parts = d.supplementary_file.str.split("_")
    d["source_site"] = parts.str[2].replace({"EcPA2": "EcPA"})
    require(
        len(d) == 31
        and d.donor_id.nunique() == 14
        and d.method.eq("scRNA-seq").all()
        and parts.str[1].equals(d.donor_id)
        and d.source_site.map(SITES).equals(d.site_code)
        and d.site_code.eq("Ctrl_EuE").equals(d.condition.eq("Control"))
        and d.loc[d.site_code.eq("AdjP"), "sample_location"]
        .eq("Ectopic Adjacent")
        .all()
        and d.loc[d.site_code.eq("AdjP"), "tissue"].eq("Peritoneum").all()
        and d.loc[d.site_code.eq("AdjP"), "condition"].eq("Endometriosis").all(),
        "Check supplementary site mapping",
    )
    samples = pd.read_csv(prior.source("GSE179640_pseudobulk_samples.tsv"), sep="\t")
    require(
        (samples[["n_cells", "library_size"]] > 0).all(axis=None)
        and not samples.duplicated(["donor_id", "site_code", "lineage"]).any(),
        "Check alternate processing",
    )
    rows = []
    for src, site in SITES.items():
        people = set(d.loc[d.source_site.eq(src), "donor_id"])
        union = set().union(*(c for (k, _), c in caps.items() if k == src))
        require(people == union, "Check donor labels")
        for cls, alt in CLASSES.items():
            s = samples[samples.site_code.eq(site) & samples.lineage.eq(alt)]
            require(
                len(s) > 0 and set(s.donor_id) <= people,
                "Check alternate processing labels",
            )
            rows.append(
                {
                    "site": src,
                    "class": cls,
                    "study_donor_codes": len(people),
                    "contributing_codes_pooled": len(caps[src, cls]),
                    "contributing_codes_alternate": len(s),
                    "contributing_codes_shared": len(
                        set(s.donor_id) & set(caps[src, cls])
                    ),
                    "cells_pooled": sum(caps[src, cls].values()),
                    "cells_alternate": s.n_cells.sum(),
                    "alternate_sum_library_per_cell": s.library_size.sum()
                    / s.n_cells.sum()
                    if len(s) >= 2
                    else None,
                }
            )
    table("donor_sources", rows)


def weighting(caps, data):
    rows = []
    for x, y, cell, g in product(["EcP", "EcO"], ["Ctrl", "EuE"], CLASSES, CORE):
        a, b = [list(caps[k, cell].values()) for k in [x, y]]
        m, n = [data[k, cell].at[g, "mean_expression"] for k in [x, y]]
        h = erase_threshold(a, b, m, n)
        record = {
            "lesion": x,
            "reference": y,
            "class": cell,
            "gene": g,
            "pooled_ratio": m / n,
            "allowance_at_first_overlap": h,
        }
        for j in [10, 25, 50, 100]:
            v = restricted_mean(a, m, j / 100)
            z = restricted_mean(b, n, j / 100)
            record[f"min_difference_at_{j}pct"] = v[0] - z[1]
            record[f"max_difference_at_{j}pct"] = v[1] - z[0]
        rows.append(record)
    table("donor_heterogeneity", rows)


def ovarian_groups():
    """List further ovarian safety comparisons, keeping the initial grid unchanged."""
    d = pd.read_csv(OUT / "ovarian_coverage.tsv", sep="\t")
    initial = pd.read_csv(OUT / "estimability.tsv", sep="\t")
    require(
        initial.status.eq("unresolved").all()
        and not initial.reference.str.contains("theca|ovarian epithelium").any(),
        "Review missing ovarian coverage",
    )
    rows = []
    for target, cell in product(
        ["lesion stroma", "lesion epithelium"], ["theca", "epithelial"]
    ):
        z = d[d.cell.eq(cell) & d.minimum_profiles.eq(10)]
        require(len(z) == 1, "Missing ovarian comparator")
        r = z.iloc[0]
        for k in initial.outcome.unique():
            rows.append(
                {
                    "test": target,
                    "additional_ovarian_class": cell,
                    "outcome": k,
                    "baseline_profiles": int(r.profiles),
                    "baseline_donor_codes": int(r.donor_codes),
                    "baseline_nucleus_codes": int(r.nucleus_codes),
                    "both_GCL_positive_means": int(r.both_positive_means),
                    "compatible_follow_up_in_atlas": False,
                    "relative_rate": None,
                    "half_return_hours": None,
                    "status": "unresolved",
                }
            )
    table("donor_ovary", rows)
