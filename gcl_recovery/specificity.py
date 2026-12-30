"""Separate site and reference differences without assigning unverified donor links."""

from itertools import product

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr

from glutathione import arrays
from glutathione.scores import median_ratios

from .contrasts import SUBS, panel
from .io import require, table
from .lesions import MARKERS, data


def linkage_bounds(success, size):
    """Sharp counts in a k-pair match with every cross-group edge possible.

    The maximum number of successes is limited by the smaller of k and the
    maximum number of disjoint success edges. Those edges can always be
    extended on the complete bipartite graph. Repeat for failures.
    """
    a = np.asarray(success)
    require(
        a.ndim == 2
        and a.dtype == bool
        and isinstance(size, (int, np.integer))
        and not isinstance(size, (bool, np.bool_))
        and 1 <= size <= min(a.shape),
        "Expected two groups and a feasible match size",
    )

    def maximum(b):
        rows, cols = linear_sum_assignment(b.astype(int), maximize=True)
        return min(int(b[rows, cols].sum()), int(size))

    return int(size) - maximum(~a), maximum(a)


def bridge(values, labels):
    """Three differences, each computed on exactly the same sample scale."""
    labels = np.asarray(labels)
    y = panel(values)
    require(
        labels.shape == (len(y),) and set(labels) == {"EC", "NC", "EU"}, "Check groups"
    )
    m = {k: y[labels == k].mean(axis=0) for k in ["EC", "EU", "NC"]}
    total, lining, site = m["EC"] - m["NC"], m["EU"] - m["NC"], m["EC"] - m["EU"]
    require(
        np.allclose(total, lining + site, rtol=0, atol=1e-10), "Contrasts inconsistent"
    )
    return total, lining, site


def mechanisms():
    _, x, z, u, log, _ = data()
    factors = median_ratios(x.values)
    c = u.loc[SUBS]
    scale = {
        "log2(normalized + 1)": log.loc[SUBS],
        "log2(CPM + 0.5)": np.log2(c.div(x.sum(axis=0), axis=1) * 1e6 + 0.5),
        "log2(normalized)": np.log2(c.div(factors, axis=1)),
        "log2(CPM)": np.log2(c.div(x.sum(axis=0), axis=1) * 1e6),
    }
    comps, bounds = [], []
    for view, y in scale.items():
        for subset in ("all", "P suffix"):
            labels = z.group if subset == "all" else z.loc[z.suffix == "P", "group"]
            a = y.loc[:, labels.index].T
            total, lining, site = bridge(a, labels)
            base = {"study": "GSE212787", "method": view, "subset": subset}
            for j, gene in enumerate(SUBS + ["M_minus_C"]):
                comps.append(
                    {
                        **base,
                        "feature": gene,
                        "EC_vs_NC_log2": total[j],
                        "EU_vs_NC_log2": lining[j],
                        "EC_vs_EU_log2": site[j],
                        "EC_vs_NC_fold": 2 ** total[j],
                        "EU_vs_NC_fold": 2 ** lining[j],
                        "EC_vs_EU_fold": 2 ** site[j],
                    }
                )
            lesions = panel(a[labels == "EC"])
            uterus = panel(a[labels == "EU"])
            changes = lesions[:, None, :] - uterus[None, :, :]
            flags = {
                "C decreases": changes[:, :, 0] < 0,
                "M increases": changes[:, :, 1] > 0,
                "both directions": (changes[:, :, 0] < 0) & (changes[:, :, 1] > 0),
                "M relative to C increases": changes[:, :, 2] > 0,
            }
            for name, matrix in flags.items():
                for size in range(1, min(matrix.shape) + 1):
                    low, high = linkage_bounds(matrix, size)
                    bounds.append(
                        {
                            **base,
                            "criterion": name,
                            "EC_profiles": len(lesions),
                            "EU_profiles": len(uterus),
                            "assumed_pairs": size,
                            "minimum_pairs": low,
                            "maximum_pairs": high,
                        }
                    )
    table("RNA_references", comps)
    table("RNA_unknown_pairs", bounds)


def joint_probes():
    out = []
    for ovarian in [False, True]:
        probes = {g: [] for g in SUBS}
        a, b, phase, _ = arrays.load_arms(ovarian, probes)
        d = (a[SUBS] - b[SUBS]).values
        support = np.array(
            [np.column_stack([c, m]) for c, m in product(*(probes[k] for k in SUBS))]
        )
        for group in ["all"] + sorted(set(phase)):
            use = np.ones(len(d), bool) if group == "all" else phase == group
            for name, fn in [
                ("C decreases", lambda x: x[..., 0] < 0),
                ("M increases", lambda x: x[..., 1] > 0),
                ("both directions", lambda x: (x[..., 0] < 0) & (x[..., 1] > 0)),
                ("M minus C increases", lambda x: x[..., 1] > x[..., 0]),
            ]:
                hits = fn(support[:, use, :])
                out.append(
                    {
                        "study": "GSE37837" if ovarian else "GSE11691",
                        "phase": group,
                        "criterion": name,
                        "pairs": use.sum(),
                        "combinations": len(support),
                        "median_probe_pairs": fn(d[use]).sum(),
                        "pairs_in_all_combinations": hits.all(axis=0).sum(),
                        "pairs_in_any_combination": hits.any(axis=0).sum(),
                        "smallest_count": hits.sum(axis=1).min(),
                        "largest_count": hits.sum(axis=1).max(),
                    }
                )
        yield "GSE37837" if ovarian else "GSE11691", a, b, True
    table("paired_consistency", out)


def panels(study, a, b, paired):
    require(
        set(a) == set(b) and a.columns.is_unique and b.columns.is_unique,
        "Different panels",
    )
    for key, genes in MARKERS.items():
        if not key.startswith("epithelial"):
            continue
        markers = [g for g in genes if g in a.columns]
        if not markers:
            continue
        x = a[markers].mean(axis=1)
        y = b[markers].mean(axis=1)
        for gene in SUBS:
            mx, my = a[gene], b[gene]
            if paired:
                change = mx - my
                marker = x - y
                delta = change - marker
                omit = (delta.sum() - delta) / (len(delta) - 1)
                rho = spearmanr(change, marker).statistic
            else:
                adjusted_a = mx - x
                adjusted_b = my - y
                omit = np.r_[
                    (adjusted_a.sum() - adjusted_a) / (len(a) - 1) - adjusted_b.mean(),
                    adjusted_a.mean() - (adjusted_b.sum() - adjusted_b) / (len(b) - 1),
                ]
            yield {
                "study": study,
                "reference": "affected uterine lining"
                if study != "GSE212787 EC vs NC"
                else "control lining",
                "verified_paired": paired,
                "test_n": len(a),
                "reference_n": len(b),
                "scale": {
                    "GSE37837": "processed array",
                    "GSE11691": "log2(1 + MAS5)",
                }.get(study, "log2(normalized + 1)"),
                "panel": key,
                "used": ",".join(markers),
                "missing": ",".join(g for g in genes if g not in markers) or "none",
                "gene": gene,
                "gene_difference": mx.mean() - my.mean(),
                "marker_difference": x.mean() - y.mean(),
                "relative_difference": (mx - x).mean() - (my - y).mean(),
                "relative_omit_min": omit.min(),
                "relative_omit_max": omit.max(),
                "within_pair_spearman": rho if paired else None,
                "decreases_raw": int((change < 0).sum()) if paired else None,
                "decreases_relative": int((delta < 0).sum()) if paired else None,
            }


def main():
    mechanisms()
    markers = []
    for group in joint_probes():
        markers.extend(panels(*group))
    _, _, z, _, log, _ = data()
    for ref in ["NC", "EU"]:
        a = log.loc[:, z.group == "EC"].T
        b = log.loc[:, z.group == ref].T
        markers.extend(panels(f"GSE212787 EC vs {ref}", a, b, False))
    table("epithelial_sensitivity", markers)
