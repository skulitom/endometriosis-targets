"""Check a baseline GCL ordering assumption in human cancer lines, without estimating kinetics."""

from __future__ import annotations

import argparse
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from . import pool_detail, pool_ranks
from .io import report, require, table, verify_note
from .pool_data import GROUP, load, verify

SEED = 30122026
BOOT = 10_000
SHUFFLES = 19_999


@dataclass(frozen=True)
class Comparisons:
    lineage: str
    signals: np.ndarray
    low: np.ndarray
    high: np.ndarray

    def __post_init__(self):
        n = len(self.signals)
        require(
            self.low.shape == self.high.shape
            and self.low.ndim == 1
            and n > 1
            and np.isfinite(self.signals).all()
            and (
                (self.low >= 0) & (self.low < n) & (self.high >= 0) & (self.high < n)
            ).all()
            and (self.low != self.high).all(),
            "Invalid comparison",
        )
        key = np.minimum(self.low, self.high) * n + np.maximum(self.low, self.high)
        require(
            len(np.unique(key)) == len(key), "Overlapping orientation or duplicate pair"
        )

    @property
    def count(self):
        return len(self.low)

    @property
    def involved(self):
        return len(np.unique(np.r_[self.low, self.high]))

    @property
    def outcome(self):
        return np.sign(self.signals[self.high] - self.signals[self.low])

    @property
    def fraction(self):
        return float((1 + self.outcome.mean()) / 2) if self.count else np.nan

    def summarize(self):
        x = self.outcome
        return {
            "lineage": self.lineage,
            "eligible_lines": len(self.signals),
            "participating_lines": self.involved,
            "qualifying_pairs": self.count,
            "lower": int((x > 0).sum()),
            "equal": int((x == 0).sum()),
            "higher": int((x < 0).sum()),
            "fraction_lower_with_half_ties": self.fraction,
        }

    def permutation_variance(self):
        """Exact variance of this fraction for all equally likely tie-free permutations."""
        require(
            self.count > 0 and len(np.unique(self.signals)) == len(self.signals),
            "Permutation variance requires distinct signals",
        )
        degree = np.bincount(self.low, minlength=len(self.signals)) - np.bincount(
            self.high, minlength=len(self.signals)
        )
        return (self.count + degree @ degree) / (12 * self.count**2)


def comparisons(c, m, y, lineage="test", pattern="split", min_gap=0, stratum=None):
    """Return edges from lower C to higher C. Evaluate the modifier in that order."""
    c, m, y = (np.asarray(v, dtype=float) for v in (c, m, y))
    n = len(c)
    require(
        c.shape == m.shape == y.shape == (n,)
        and n >= 2
        and np.isfinite([c, m, y]).all()
        and 0 <= min_gap <= 1
        and pattern in {"split", "both", "C"},
        "Invalid orders",
    )
    low, high = np.where(c[:, None] < c[None, :])
    if pattern != "C":
        use = m[low] > m[high] if pattern == "split" else m[low] < m[high]
        low, high = low[use], high[use]
    if min_gap > 0:
        # Midranks from 0 to 1 when the observations are distinct.
        a, b = [(rankdata(x, method="average") - 1) / (n - 1) for x in (c, m)]
        use = a[high] - a[low] >= min_gap - 1e-12
        if pattern != "C":
            use &= np.abs(b[high] - b[low]) >= min_gap - 1e-12
        low, high = low[use], high[use]
    if stratum is not None:
        require(len(stratum) == n, "Stratum size")
        group, _ = pd.factorize(np.asarray(stratum))
        use = (group[low] >= 0) & (group[low] == group[high])
        low, high = low[use], high[use]
    return Comparisons(lineage, y, low, high)


def groups(
    z, min_n=5, pattern="split", suffix="", target="GSH", stratum=None, min_gap=0
):
    keys = ["GCLC" + suffix, "GCLM" + suffix, target]
    require(z.index.is_unique and min_n >= 2, "Ambiguous lines")
    out = []
    complete = z.dropna(subset=[*keys, GROUP])
    for name, d in complete.groupby(GROUP, sort=True):
        if len(d) < min_n:
            continue
        out.append(
            comparisons(
                *(d[k].to_numpy() for k in keys),
                lineage=name,
                pattern=pattern,
                min_gap=min_gap,
                stratum=None if stratum is None else d[stratum].to_numpy(),
            )
        )
    return out


def summary(label, sets):
    used = [s for s in sets if s.count]
    pairs = np.array([s.count for s in used])
    fractions = np.array([s.fraction for s in used])
    n = len(used)
    leave = (fractions.sum() - fractions) / (n - 1) if n > 1 else []
    return {
        "check": label,
        "eligible_lines": sum(len(s.signals) for s in sets),
        "lineages_considered": len(sets),
        "lineages_used": len(used),
        "lineages_above_half": int((fractions > 0.5).sum()),
        "lineages_below_half": int((fractions < 0.5).sum()),
        "lineages_at_half": int((fractions == 0.5).sum()),
        "lines_in_pairs": sum(s.involved for s in used),
        "pairs": int(pairs.sum()),
        "lower": sum(int((s.outcome > 0).sum()) for s in used),
        "equal": sum(int((s.outcome == 0).sum()) for s in used),
        "higher": sum(int((s.outcome < 0).sum()) for s in used),
        "equal_lineage_fraction": fractions.mean() if n else np.nan,
        "median_lineage_fraction": np.median(fractions) if n else np.nan,
        "pair_weighted_fraction": np.average(fractions, weights=pairs) if n else np.nan,
        "drop_one_lineage_min": min(leave, default=np.nan),
        "drop_one_lineage_max": max(leave, default=np.nan),
    }


def uncertainty(sets, boot=BOOT, shuffles=SHUFFLES):
    used = [d for d in sets if d.count]
    require(len(used) > 1, "No lineage comparison")
    sampling, perm = [
        np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(2)
    ]
    frac = np.array([d.fraction for d in used])
    n = len(used)
    bs = sampling.choice(frac, size=(boot, n), replace=True).mean(axis=1)
    obs = frac.mean()
    scores = np.zeros(shuffles)
    for d in used:
        # Shuffle entire outcomes once per line, preserving all dependencies among pairs.
        for start in range(0, shuffles, 512):
            stop = min(start + 512, shuffles)
            permuted = perm.permuted(
                np.broadcast_to(d.signals, (stop - start, len(d.signals))), axis=1
            )
            signs = np.sign(permuted[:, d.high] - permuted[:, d.low])
            scores[start:stop] += (1 + signs.mean(axis=1)) / 2
    scores /= n
    extreme = (np.abs(scores - 0.5) >= abs(obs - 0.5) - 1e-13).sum()
    exact_sd = None
    if all(len(np.unique(d.signals)) == len(d.signals) for d in used):
        exact_sd = np.sqrt(sum(d.permutation_variance() for d in used)) / n
    return {
        "estimate": obs,
        "units": "fraction of lower-GSH comparisons averaged over contributing lineages",
        "bootstrap_025": np.quantile(bs, 0.025),
        "bootstrap_975": np.quantile(bs, 0.975),
        "bootstrap_draws": boot,
        "permutations": shuffles,
        "permutation_extreme": int(extreme),
        "shuffle_p_two_sided": (1 + extreme) / (1 + shuffles),
        "null_mean_simulated": scores.mean(),
        "null_sd_simulated": scores.std(ddof=1),
        "null_sd_exact_if_distinct": exact_sd,
        "seed": SEED,
        "primary_rule": "At least five matched lines per lineage. Orient by lower GCLC and strictly higher GCLM. Lower GSH counts one, ties count half.",
        "limit": "Exploratory. Permutations require exchangeability of line-level GSH within a cancer lineage. Pairs are dependent. Bootstrap varies lineages, not patients or assay processing.",
    }


def analyze(z):
    base = groups(z)
    alt = z.loc[z.GCLC_RNA.notna() & z.GCLM_RNA.notna()]
    checks = [
        ("protein split", base),
        ("lower GCLC irrespective of GCLM", groups(z, pattern="C")),
        ("both proteins lower", groups(z, pattern="both")),
        ("at least two lines", groups(z, min_n=2)),
        ("at least ten lines", groups(z, min_n=10)),
        ("at least ten split pairs", [v for v in base if v.count >= 10]),
        ("at least 25 percentile points on each axis", groups(z, min_gap=0.25)),
        (
            "excluding blood lineages",
            groups(z.loc[~z[GROUP].isin(["Lymphoid", "Myeloid"])]),
        ),
        ("unique origin subset", groups(z.loc[~z.repeated_origin])),
        ("same recorded formulation", groups(z, stratum="FormulationID")),
        ("same protein plex", groups(z, stratum="plex")),
        ("first S2 protein measurements", groups(z, suffix="_first")),
        ("mean S2 protein measurements", groups(z, suffix="_mean")),
        ("exclude repeat protein measurements", groups(z.loc[z.copies.eq(1)])),
        ("GSSG outcome", groups(z, target="GSSG")),
        ("protein on common RNA set", groups(alt)),
        ("RNA on common RNA set", groups(alt, suffix="_RNA")),
    ]
    d = [summary(*x) for x in checks]
    require(d[0]["pairs"] + d[2]["pairs"] <= d[1]["pairs"], "Protein partition")
    obj = uncertainty(base)
    require(
        abs(obj["estimate"] - d[0]["equal_lineage_fraction"]) < 1e-12,
        "Primary estimate mismatch",
    )
    table("pool_pairs", [v.summarize() for v in base])
    table("pool_checks", d)
    report("pool_uncertainty", obj)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--fetch",
        action="store_true",
        help="Fetch only missing, pinned inputs for the auxiliary check",
    )
    args = ap.parse_args()
    verify_note("POOL_DETAIL")
    verify_note("POOL_RANKS")
    verify(args.fetch)
    z, metadata = load()
    report("pool_coverage", metadata)
    analyze(z)
    pool_detail.analyze(z)
    pool_ranks.analyze(z)
    print("Completed the baseline assumption check. No kinetic estimates were made.")


if __name__ == "__main__":
    main()
