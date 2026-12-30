"""Necessary conditions for compensation under explicit simplifying assumptions.

Neither abundance ratio used here is a within-cell protein measurement. No drug
inputs, enzyme kinetics fitted to RNA, or effects on patient outcomes.
"""

from __future__ import annotations

import numpy as np

from .contrasts import SUBS
from .io import expect, report, require, table
from .lesions import data


def activity_ratio(c, boost, control_bound, lesion_bound):
    """Ratio of initial GCL capacities, conditional on equal milieu.

    c is the catalytic protein fold. boost is the unknown specific activity
    of a bound catalytic subunit over an unbound one, same in both samples.
    Both fractions are fractions of C bound to M in the respective samples.
    """
    require(
        np.isfinite([c, boost, control_bound, lesion_bound]).all()
        and c > 0
        and boost >= 1
        and 0 <= control_bound <= 1
        and 0 <= lesion_bound <= 1,
        "Check abundance, activity and binding domains",
    )
    return c * (1 + (boost - 1) * lesion_bound) / (1 + (boost - 1) * control_bound)


def tight(c, m, boost, x):
    """Limiting example, complete 1:1 binding. x is reference M/C on a molar basis."""
    require(
        np.isfinite([c, m, x]).all() and min(c, m) > 0 and x >= 0,
        "Invalid subunit amounts",
    )
    return activity_ratio(c, boost, min(1, x), min(1, x * m / c))


def tight_bounds(c, m, boost):
    """Exact range for x>=0 under complete binding, when the decrease and increase oppose."""
    require(m > 1 > c > 0, "Opposite subunit directions required")
    # On the three ranges x <= c/m, c/m <= x <= 1 and 1 <= x, the
    # ratio increases, decreases, then stays constant (flat for boost=1).
    return c, tight(c, m, boost, c / m)


def thresholds(c, m):
    require(
        np.isfinite([c, m]).all() and m > 1 > c > 0,
        "Need a decrease in C and increase in M",
    )
    return {
        "catalytic_fold": c,
        "modifier_fold": m,
        "necessary_activity_per_C_fold_to_match": 1 / c,
        "strict_bound_for_reference_fraction_at_finite_boost": c,
        "complete_binding_reference_M_over_C_at_peak": c / m,
        "minimal_boost_for_possible_match_under_complete_binding": (m - c)
        / (c * (m - 1)),
    }


def main():
    expect(
        "pmid21657237.txt",
        "10.1021/bi200708w",
        "formation of the GCLM/GCLC heterodimer increased Vmax",
        "modifier subunit enhances the activity of the wild-type subunit",
    )
    c, m = 2 ** data()[0].loc[SUBS, "log2FC"]
    b = thresholds(c, m)
    report(
        "capacity_limits",
        {
            **b,
            "source": "secondary EC/NC protein contrast, Table S4, whole tissue",
            "homogeneous_concentration_folds_assumed_for_arithmetic_only": True,
            "activity_boost_measured": None,
            "fraction_bound_measured": None,
            "lesion_flux_ratio": None,
            "recovery_time": None,
        },
    )
    rows = []
    for boost in [1, 2, 3, 4, 6, 8, 10]:
        low, high = tight_bounds(c, m, boost)
        rows.append(
            {
                "hypothetical_boost": boost,
                "unrestricted_fraction_min_ratio": c / boost,
                "unrestricted_fraction_max_ratio": c * boost,
                "complete_binding_min_ratio": low,
                "complete_binding_max_ratio": high,
                "complete_binding_can_match": high >= 1,
            }
        )
    table("capacity_examples", rows)
