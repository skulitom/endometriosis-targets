"""Retrospective analysis of observations with an explicit time of removal.

Times can use any common unit. Amounts must be commensurate across time.
Nothing here turns a transcript, mass-spec peak area or staining into a rate.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import inf

import numpy as np

from .io import require


@dataclass(frozen=True)
class Crossing:
    """A bracket around a sampled transition. No guarantee about intervening excursions."""

    status: str
    lower: float | None
    upper: float | None
    later_below: bool
    nondecreasing: bool
    supported_through_end: float | None


def bracket(time, values, target):
    """First observed transition from below, and any end run with >=2 observations."""
    t, y = np.asarray(time, float), np.asarray(values, float)
    require(
        t.ndim == 1
        and y.shape == t.shape
        and len(t) >= 2
        and t[0] == 0
        and np.isfinite([t, y]).all()
        and np.all(np.diff(t) > 0)
        and np.isfinite(target)
        and target > y[0],
        "Need increasing observations from a deficit at removal",
    )
    rising = bool((np.diff(y) >= 0).all())
    above = y >= target
    idx = np.flatnonzero(above)
    if not len(idx):
        return Crossing(
            "not observed through last sample", float(t[-1]), None, False, rising, None
        )
    first = idx[0]
    last_run = np.flatnonzero(~above)[-1] + 1
    sustained = float(t[last_run]) if last_run < len(t) - 1 else None
    return Crossing(
        "observed",
        float(t[first - 1]),
        float(t[first]),
        bool((~above[first:]).any()),
        rising,
        sustained,
    )


def fractions(pre, observations, min_gap):
    """Fractional return from withdrawal, preserving continued decline and overshoot.

    min_gap is the smallest absolute depletion considered meaningful, e.g. based on
    independent assay precision. Supplied by the analyst, never estimated from these data.
    """
    v = np.asarray(observations, float)
    require(
        v.ndim == 1
        and len(v) >= 2
        and np.isfinite(v).all()
        and v.min() >= 0
        and np.isfinite([pre, min_gap]).all()
        and pre > 0
        and min_gap >= 0
        and pre - v[0] > min_gap,
        "No sufficiently resolved starting deficit or invalid values",
    )
    return (v - v[0]) / (pre - v[0])


def describe(time, pre, observations, min_gap):
    """A single time series. No half-time interpolation or survivor extrapolation."""
    f = fractions(pre, observations, min_gap)
    return {
        "fraction": f,
        "half": bracket(time, f, 0.5),
        "full": bracket(time, f, 1),
        "net_change": np.asarray(observations, float) - observations[0],
    }


def reference_adjusted(time, pre, test, ref_pre, reference, min_gap_ratio):
    """Time-matched reference sensitivity analysis, on a test/reference ratio scale."""
    a, b = np.asarray(test, float), np.asarray(reference, float)
    require(
        a.shape == b.shape
        and np.isfinite(b).all()
        and (b > 0).all()
        and np.isfinite(ref_pre)
        and ref_pre > 0,
        "Reference required at every time",
    )
    return describe(time, pre / ref_pre, a / b, min_gap_ratio)


def population(per_survivor, viable_relative_to_original):
    """Convert comparable per-survivor amounts into retained amounts per original unit."""
    x, v = (
        np.asarray(per_survivor, float),
        np.asarray(viable_relative_to_original, float),
    )
    require(
        x.ndim == 1
        and len(x) > 0
        and v.shape == x.shape
        and np.isfinite([v, x]).all()
        and (v > 0).all()
        and (x >= 0).all(),
        "Missing living population, negative amounts or unknown denominator",
    )
    return x * v


def equivalents(reduced, disulfide):
    """H + 2D in GSH-equivalent amounts. D counts disulfide molecules only."""
    h, d = np.asarray(reduced, float), np.asarray(disulfide, float)
    require(
        h.shape == d.shape
        and h.size > 0
        and np.isfinite([h, d]).all()
        and (h >= 0).all()
        and (d >= 0).all(),
        "Incompatible amounts",
    )
    return h + 2 * d


def order(test, ref, *, monotone=False, comparable=False):
    """Conservative ordering only for qualified monotone sampled trajectories.

    Comparability (same clock, common observation window, biological status,
    perturbation, residual action and baseline definition) is an external audit.
    """
    if not (comparable and monotone):
        return "unresolved"
    if (
        test.later_below
        or ref.later_below
        or not (test.nondecreasing and ref.nondecreasing)
    ):
        return "unresolved"
    if test.lower is None or ref.lower is None:
        return "unresolved"
    if ref.upper is not None and test.lower >= ref.upper:
        return "test later"
    if test.upper is not None and ref.lower >= test.upper:
        return "test earlier"
    return "unresolved"


def check_range(pair, *, fraction=False):
    a, b = map(float, pair)
    require(
        np.isfinite(a) and 0 <= a <= b and (not fraction or b <= 1),
        "Check nonnegative bounds",
    )
    return a, b


def production(total_start, total_end, duration, *, loss=(0, inf), entry=(0, inf)):
    """Possible *average* gross production rates, mass balance over the same boundary.

    Loss and entry are independent interval totals in equivalents. Include export,
    dead-cell loss, conjugation and reversible transfers to untracked pools as applicable.
    Omitted terms are unknown, never defaulted to zero.
    """
    require(
        np.isfinite([total_start, total_end, duration]).all()
        and min(total_start, total_end) >= 0
        and duration > 0,
        "Use finite totals and an interval",
    )
    low, high = check_range(loss)
    i, j = check_range(entry)
    delta = total_end - total_start
    a = max(0.0, delta + low - j)
    b = delta + high - i
    require(a <= b, "Totals incompatible with boundary assumptions")
    return a / duration, b / duration


def label_bounds(new_label, duration, *, effective_enrichment, retained_fraction):
    """Average production using a clear label boundary and bounded retention.

    Assumes the initial pool and external entries contribute no counted label,
    isotope-corrected label in *all* intracellular glutathione equivalents is
    measured in amount units, and new_label = integrated production times
    effective incorporation fraction times retention of incorporated label.
    Precursor availability is not assumed to be effective incorporation.
    """
    require(
        np.isfinite([new_label, duration]).all() and duration > 0 and new_label >= 0,
        "Need a nonnegative amount over a positive interval",
    )
    a, b = check_range(effective_enrichment, fraction=True)
    c, d = check_range(retained_fraction, fraction=True)
    require(b * d > 0 or new_label == 0, "Nonzero label incompatible with input")
    lower = 0 if new_label == 0 else new_label / (duration * b * d)
    upper = inf if a * c == 0 else new_label / (duration * a * c)
    return lower, upper


def shared_order(pairs, required):
    """Complete comparison set needed. Overlap is indeterminate, never equivalent."""
    expected = set(required)
    require(
        len(expected) > 0
        and set(pairs) <= expected
        and all(
            v in {"test earlier", "test later", "unresolved"} for v in pairs.values()
        ),
        "Invalid comparison set",
    )
    if any(v == "test earlier" for v in pairs.values()):
        return "contradicted in at least one comparison"
    if set(pairs) != expected or any(v != "test later" for v in pairs.values()):
        return "unresolved"
    return "all required trajectories later under stated assumptions"


def fraction_bounds(pre, stop, after, min_gap):
    """Exact range over a rectangular measurement-error set at a single time.

    With the denominator strictly positive the extrema of this linear fractional
    function on the box occur at corners. These bounds are not confidence intervals.
    """
    from itertools import product

    a, b, c = [check_range(x) for x in (pre, stop, after)]
    require(
        np.isfinite([*a, *b, *c, min_gap]).all()
        and min_gap >= 0
        and a[0] - b[1] > min_gap,
        "Deficit unresolved within error",
    )
    v = [(t - w) / (u - w) for u, w, t in product(a, b, c)]
    return min(v), max(v)
