"""Second implementation of median extrema using integer coordinates.

Inputs here are the actual stored binary floating-point expression scores.
This checks the optimization, not the expression measurement or its precision.
"""

from fractions import Fraction
from itertools import combinations

from .io import require


def exact_extrema(tested, reference, added, catalytic_only):
    """Compare medians at intersections of homogeneous rank constraints."""
    a, b = len(tested), len(reference)
    require(0 <= added < a and b, "Invalid median comparison")
    numbers = [
        [float(q).as_integer_ratio() for q in row]
        for block in (tested, reference)
        for row in block
    ]
    # Every denominator is a power of two. Scale the log scores to integers.
    factor = max(d for row in numbers for _, d in row)
    rows = [tuple(n * (factor // d) for n, d in row) for row in numbers]
    require(all(len(r) == 3 for r in rows), "Need three weights")
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    planes = list(axes)
    for group in (rows[:a], rows[a:]):
        for i, j in combinations(group, 2):
            planes.append(tuple(p - q for p, q in zip(i, j, strict=True)))

    def candidates():
        pairs = (
            ((axes[2], p) for p in planes)
            if catalytic_only
            else combinations(planes, 2)
        )
        for (i, j, k), (l, m, n) in pairs:
            # Choose the nonnegative direction on each intersection line.
            w = (j * n - k * m, k * l - i * n, i * m - j * l)
            if max(w) <= 0:
                w = tuple(-v for v in w)
            if min(w) >= 0 and sum(w) > 0:
                yield w

    low = []
    high = []
    count = a + added
    for u, v, w in candidates():
        dots = [u * x + v * y + w * z for x, y, z in rows]
        x = sorted(dots[:a])
        y = sorted(dots[a:])
        reference_sum = y[(b - 1) // 2] + y[b // 2]
        for output, start in ((low, added), (high, 0)):
            med_sum = x[(count - 1) // 2 - start] + x[count // 2 - start]
            output.append(Fraction(med_sum - reference_sum, 2 * factor * (u + v + w)))
    return min(low), max(high)
