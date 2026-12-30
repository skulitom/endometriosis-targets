"""Partial identification from pooled expression and donor cell counts.

Use only capacities and totals. No individual values or fitted labels are
recovered. Bounds are deterministic and do not quantify sampling error.
"""

from fractions import Fraction
from math import inf
from numbers import Integral

import numpy as np

from .io import require


def validate(capacity, chosen, k):
    require(
        bool(chosen)
        and set(chosen) <= set(capacity)
        and all(isinstance(n, Integral) and n > 0 for n in capacity.values())
        and isinstance(k, Integral)
        and 0 <= k <= sum(capacity.values()),
        "Inconsistent donor capacities or empty selection",
    )


def ordered_bins(capacity, chosen, reverse):
    # The objective is the mean of the within-person averages in chosen.
    bins = [
        (Fraction(1, n * len(chosen)) if tag in chosen else Fraction(0), int(n))
        for tag, n in capacity.items()
    ]
    return sorted(bins, reverse=reverse)


def fraction_range(capacity, chosen, k):
    """Sharp bounds for an equal-weight average of observed detection fractions."""
    validate(capacity, chosen, k)

    def take(reverse):
        need = int(k)
        result = Fraction(0)
        for coef, n in ordered_bins(capacity, chosen, reverse):
            used = min(n, need)
            result += coef * used
            need -= used
        require(need == 0, "Unallocated count")
        return result

    return take(False), take(True)


def signal_range(capacity, chosen, k, total, *, lower=0, upper=inf):
    """Outer bounds for a mean with k positive observations and a fixed sum.

    Sort the available slots by objective coefficient. Assign k detections to
    the first k slots and distribute the signal above the floor in the same
    order. This is a continuous relaxation of normalized count data.
    """
    validate(capacity, chosen, k)
    require(
        np.isfinite([total, lower]).all()
        and 0 <= lower <= upper
        and total >= 0
        and (
            (k > 0 and total > 0 and lower * k <= total <= upper * k)
            or (k == 0 and total == 0)
        ),
        "Inconsistent signal and detection",
    )
    if not k:
        return 0.0, 0.0

    def take(reverse):
        need = int(k)
        extra = total - lower * k
        result = 0.0
        for coef, n in ordered_bins(capacity, chosen, reverse):
            if not need:
                break
            used = min(n, need)
            here = min(extra, used * (upper - lower))
            result += float(coef) * (lower * used + here)
            extra -= here
            need -= used
        require(need == 0 and abs(extra) <= 1e-10 * max(1, total), "Unallocated signal")
        return result

    return take(False), take(True)


def minimum_opposite(a, b, required):
    """Fewest detections on side B compatible with A_i/a_i < B_i/b_i for all i.

    The argument required is a total number of detections on side A within
    these pairs. For each allocation j to one contributor, at least
    1 + floor(b_i*j/a_i) are necessary on side B. Min-plus convolution across
    pairs gives the exact integer minimum. None denotes infeasibility.
    """
    require(
        len(a) == len(b) > 0
        and all(isinstance(n, Integral) and n > 0 for n in [*a, *b])
        and isinstance(required, Integral)
        and 0 <= required <= sum(a),
        "Invalid paired capacities",
    )
    if required > sum(a) - len(a):
        return None
    impossible = int(sum(b)) + 1
    target = int(required)
    cost = np.full(target + 1, impossible, dtype=np.int64)
    cost[0] = 0
    reached = 0
    for u, v in zip(a, b, strict=True):
        prev = cost
        cost = np.full(target + 1, impossible, dtype=np.int64)
        for j in range(min(int(u) - 1, target) + 1):
            length = min(reached, target - j) + 1
            dest = cost[j : j + length]
            np.minimum(dest, prev[:length] + 1 + j * int(v) // int(u), out=dest)
        reached = min(target, reached + int(u) - 1)
    require(cost[-1] <= sum(b), "Paired integer calculation failed")
    return int(cost[-1])


def can_all_be_lower(x, y, shared, kx, ky):
    """Test strict inequalities for a specified set of paired contributors.

    Extra detections outside the selected set can be anywhere. Minimize
    the low side's inside count and maximize the high side's inside count.
    Adding detections to B or removing them from A preserves a strict order.
    """
    validate(x, shared, kx)
    validate(y, shared, ky)
    a, b = zip(*[(x[i], y[i]) for i in sorted(shared)], strict=True)
    need = max(0, int(kx) - (sum(x.values()) - sum(a)))
    available = min(int(ky), sum(b))
    required = minimum_opposite(a, b, need)
    return required is not None and required <= available


def restricted_mean(sizes, mean, h):
    """Mean bounds if all contributors differ by at most h times the pooled mean."""
    require(
        len(sizes) > 0
        and all(isinstance(n, Integral) and n > 0 for n in sizes)
        and np.isfinite([mean, h]).all()
        and mean >= 0
        and h >= 0,
        "Invalid size or heterogeneity constraint",
    )
    low = mean * max(0, 1 - h)
    high = mean * (1 + h)

    def take(maximize):
        rest = sum(sizes) * (mean - low)
        total = 0.0
        for n in sorted(sizes, reverse=not maximize):
            added = min(rest, n * (high - low))
            total += low + added / n
            rest -= added
        require(abs(rest) < 1e-9 * max(1, mean * sum(sizes)), "Mean accounting failed")
        return total / len(sizes)

    return take(False), take(True)


def erase_threshold(a, b, x, y):
    """Smallest symmetric allowance at which the mean-only intervals overlap."""
    require(min(x, y) > 0, "Positive means required for relative sensitivity")
    if x > y:
        a, b, x, y = b, a, y, x
    if x == y:
        return 0.0

    def possible(h):
        return restricted_mean(a, x, h)[1] >= restricted_mean(b, y, h)[0]

    # With this bound any contributor can hold the entire observed sum.
    right = max(sum(a) / min(a), sum(b) / min(b))
    if not possible(right):
        return None
    left = 0.0
    for _ in range(55):
        mid = (left + right) * 0.5
        if possible(mid):
            right = mid
        else:
            left = mid
    return right
