"""Artificial witnesses for what a recovery curve can and cannot establish."""

from __future__ import annotations

from math import isinf, log

import numpy as np

from .io import report, require, table
from .kinetics import (
    describe,
    equivalents,
    label_bounds,
    population,
    production,
    reference_adjusted,
)


def relaxation(v, k, deficit, times):
    """Toy steady supply with linear removal. No units from human experiments."""
    t = np.asarray(times, float)
    require(
        np.isfinite(t).all()
        and (t >= 0).all()
        and np.isfinite([v, k, deficit]).all()
        and v > 0
        and k > 0
        and 0 < deficit < 1,
        "Positive supply and turnover, partial deficit",
    )
    return (v / k) * (1 - deficit * np.exp(-k * t))


def toy():
    times = [0, 0.25, 0.5, 1, 1.5, 2, 3, 4]
    summary = []
    rows = []
    for mode, v, k in [
        ("reference", 1, 1),
        ("lower supply, equal turnover", 0.5, 1),
        ("lower supply, faster turnover", 0.5, 2),
        ("lower supply, slower turnover", 0.5, 0.5),
    ]:
        y = relaxation(v, k, 0.6, times)
        result = describe(times, v / k, y, 0)
        require(
            np.allclose(result["fraction"], 1 - np.exp(-k * np.array(times))),
            "Analytic fraction",
        )
        summary.append(
            {
                "example": mode,
                "constant_supply": v,
                "turnover": k,
                "baseline": v / k,
                "at_removal": y[0],
                "initial_net_slope": 0.6 * v,
                "exact_half_time": log(2) / k,
                "observed_lower": result["half"].lower,
                "observed_upper": result["half"].upper,
            }
        )
        for h, x, f in zip(times, y, result["fraction"], strict=True):
            rows.append({"example": mode, "time": h, "amount": x, "fraction": f})
    table("artificial_clocks", summary)
    table("artificial_curves", rows)


def witness():
    """Identical complete H and D paths, different gross production in each group."""
    rows = []
    for story, true_rates in [
        ("test makes less", (3, 7)),
        ("equal production", (4, 4)),
        ("test makes more", (7, 3)),
    ]:
        for group, v in zip(("test", "reference"), true_rates, strict=True):
            # Over t in [0,1], H=2+4t, D=2-t. Loss is reduced H and there is no entry.
            loss = v - 2
            for t in [0, 0.25, 0.5, 0.75, 1]:
                h = 2 + (v + 2 - loss) * t
                d = 2 - t
                total = float(equivalents(h, d))
                require(
                    h == 2 + 4 * t and total == 6 + 2 * t,
                    "Witness must agree at every time",
                )
                rows.append(
                    {
                        "story": story,
                        "group": group,
                        "time": t,
                        "H": h,
                        "D": d,
                        "T": total,
                        "synthesis": v,
                        "net_reduction_disulfide": 1,
                        "loss_H": loss,
                        "entry": 0,
                        "net_T_rate": v - loss,
                    }
                )
    table("artificial_indistinguishable", rows)
    bounds = []
    for label, limits in [
        ("only pool observed", production(6, 8, 1)),
        ("no entry, loss unknown", production(6, 8, 1, entry=(0, 0))),
        (
            "no entry, loss bounded 1 to 5",
            production(6, 8, 1, entry=(0, 0), loss=(1, 5)),
        ),
        ("closed, no loss", production(6, 8, 1, entry=(0, 0), loss=(0, 0))),
        (
            "label only, retention unknown",
            label_bounds(
                1, 1, effective_enrichment=(0.5, 0.5), retained_fraction=(0, 1)
            ),
        ),
        (
            "label and bounded retention",
            label_bounds(
                1, 1, effective_enrichment=(0.5, 0.5), retained_fraction=(0.4, 0.8)
            ),
        ),
    ]:
        a, b = limits
        bounds.append(
            {
                "example": label,
                "lower": a,
                "upper": None if isinf(b) else b,
                "unbounded": isinf(b),
            }
        )
    table("artificial_limits", bounds)


def denominators():
    times = [0, 1, 2, 3]
    survivor = np.array([4, 6, 8, 10.0])
    v = np.array([1, 0.75, 0.6, 0.5])
    total = population(survivor, v)
    vehicle = np.array([10, 11, 12, 13])
    result = describe(times, 10, survivor, 0)
    other = describe(times, 10, total, 0)
    drift = reference_adjusted(times, 10, survivor, 10, vehicle, 0)
    table(
        "artificial_denominators",
        [
            {
                "time": t,
                "viable_fraction": v[i],
                "amount_per_survivor": survivor[i],
                "amount_per_original": total[i],
                "fraction_per_survivor": result["fraction"][i],
                "fraction_per_original": other["fraction"][i],
                "relative_to_drifting_reference": drift["fraction"][i],
            }
            for i, t in enumerate(times)
        ],
    )


def main():
    toy()
    witness()
    denominators()
    report(
        "artificial_metadata",
        {
            "artificial": True,
            "units": "arbitrary",
            "independent_of_all_human_values": True,
            "uses": "Identifiability, time grid, retention, depletion and denominator checks only.",
            "label_example": "One label equivalent appears in one unit of time, effective enrichment one half.",
            "clinical_predictions": False,
        },
    )
