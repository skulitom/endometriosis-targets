"""Small independent checks of statistical and biochemical identities. No downloads."""

import unittest
from itertools import combinations, product
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from . import balance, cultures, io, reference, reproductive, scores, validation
from .multilayer import train_rank


class BalanceTests(unittest.TestCase):
    def test_redox_does_not_create_glutathione(self):
        rng = np.random.default_rng(8)
        for v in rng.uniform(size=(25, 6)):
            s, _r, _p, h, d, i = v
            u, w = balance.MASS @ v
            self.assertAlmostEqual(u + 2 * w, s + i - h - 2 * d)
            np.testing.assert_allclose(
                balance.MASS @ (v + [0, 7, 7, 0, 0, 0]), [u, w], atol=1e-12
            )

    def test_identical_observations_distinct_rates(self):
        d = pd.DataFrame(balance.witnesses())
        self.assertEqual(d.example.nunique(), 4)
        self.assertTrue(d.artificial.all())
        for col in ("GSH", "GSSG", "total"):
            self.assertTrue(d.groupby("t")[col].nunique().eq(1).all())
        self.assertEqual(d.synthesis.nunique(), 3)
        self.assertEqual(d.recycling.nunique(), 2)

    def test_fixed_boundaries_cannot_identify_recycling(self):
        v = np.asarray([5.0, 2.0, 3.0, 0.8, 0.1, 0.5])
        bds = [(0, None)] * 3 + [(t, t) for t in v[3:]]
        for frac in [(), (0.25, 0.25, 0.4), (0.25, 0.1, 0.4)]:
            a = balance.MASS
            if frac:
                a = np.vstack((a, balance.isotope_rows(*frac)))
            out = balance.ranges(a, a @ v, bounds=bds)
            np.testing.assert_allclose(out["synthesis"], [5.0, 5.0])
            if not frac or frac[0] == frac[1]:
                self.assertTrue(np.isinf(out["recycling"][1]))
            else:
                np.testing.assert_allclose(out["recycling"], [2.0, 2.0])

    def test_label_noise_amplification(self):
        a = pd.DataFrame(balance.example_rows()).query('quantity=="recycling"')
        self.assertTrue(a.artificial.all())
        z = a[a.derivative_error > 0]
        widths = (z.upper - z.lower).to_numpy()
        self.assertGreater(widths[1], 10 * widths[0])

    def test_bad_rates_rejected(self):
        with self.assertRaises(ValueError):
            balance.isotope_rows(1.001, 0.3, 0.7)
        with self.assertRaisesRegex(ValueError, "Inconsistent"):
            balance.ranges(np.eye(6), [-1.0] * 6)
        with self.assertRaises(ValueError):
            balance.ranges(np.eye(6), [0.0] * 6, error=-1)


class StatisticalTests(unittest.TestCase):
    def test_complete_panel_required(self):
        for x in [[1, 2, 3], [1, None, 1, 1]]:
            with self.assertRaises(ValueError):
                scores.value_matrix(x)
        with self.assertRaises(ValueError):
            scores.median_ratios(np.eye(3))

    def test_convex_bound_and_scale(self):
        rng = np.random.default_rng(2)
        for _ in range(100):
            x = rng.normal(size=4)
            d = scores.summary(dict(zip(scores.CORE, x, strict=True)))
            weights = rng.dirichlet([1, 1, 1])
            b = x[2] - weights @ x[[0, 1, 3]]
            self.assertLessEqual(d["B_three_min"], b)
            self.assertGreaterEqual(d["B_three_max"], b)
            self.assertAlmostEqual(d["ratio_R"] / d["ratio_S"], d["ratio_B"])
            self.assertAlmostEqual(d["B"], scores.value_matrix(x + 3.124)[2])

    def test_missing_covariance_envelope(self):
        self.assertEqual(scores.se_span([0.5, 0.5, -1], [2, 2, 5]), (3, 7))
        self.assertEqual(scores.se_span([0.5, 0.5, -1], [2, 2, 1]), (0, 3))
        rng = np.random.default_rng(7)
        for _ in range(40):
            a = rng.normal(size=(4, 4))
            w = rng.normal(size=4)
            low, high = scores.se_span(w, np.linalg.norm(a, axis=1))
            self.assertTrue(low <= np.linalg.norm(a.T @ w) <= high)

    def test_weighted_rank_matches_literal_resampling(self):
        a = np.array([0.2, 0.3, 1.0, 1.0, 0.2, 0.7])
        b = np.array([1.0, 0.9, 0.3, 0.9, 0.5, 0.6])
        w = np.array([[1, 2, 3, 0, 1, 0], [3, 0, 2, 1, 0, 3], [1] * 6])
        rho = validation.wcorr(validation.wranks(a, w), validation.wranks(b, w), w)
        for r, freq in zip(rho, w, strict=True):
            self.assertAlmostEqual(
                r, spearmanr(a.repeat(freq), b.repeat(freq)).statistic
            )

    def test_holdout_cannot_affect_own_fit(self):
        rng = np.random.default_rng(6)
        df = pd.DataFrame(
            {
                "x": rng.normal(size=24),
                "y": rng.normal(size=24),
                validation.GROUP: np.repeat(["a", "b", "c"], 8),
            }
        )
        pred, base = validation.oof(df, ["x"], "y")
        df.loc[:7, "y"] += 4e5
        new, ref = validation.oof(df, ["x"], "y")
        np.testing.assert_allclose(pred[:8], new[:8])
        np.testing.assert_allclose(base[:8], ref[:8])
        self.assertFalse(np.allclose(pred[8:], new[8:]))
        r = train_rank(
            np.array([[1], [1], [3], [8]]), np.array([True, True, True, False])
        )
        np.testing.assert_allclose(r.ravel(), [1 / 3, 1 / 3, 5 / 6, 1])

    def test_small_permutation_and_holm(self):
        x = np.column_stack([range(6), [2, 2, 2, 1, 1, 1]])
        label = np.arange(6) < 3
        p, q, n = cultures.enumerate_labels(rankdata(x, axis=0), label)
        self.assertEqual(n, 20)
        np.testing.assert_allclose(p, [0.1, 0.1])
        np.testing.assert_allclose(p, q)
        np.testing.assert_allclose(
            scores.holm([0.04, 0.01, 0.03, 0.7]), [0.09, 0.04, 0.09, 0.7]
        )

    def test_exact_stratified_matches_all_assignments(self):
        rng = np.random.default_rng(8)
        sizes = [(5, 2), (4, 1)]
        x = [rng.normal(size=(n, 3)) for n, _ in sizes]
        groups = [(j, x[j], np.arange(n) < k) for j, (n, k) in enumerate(sizes)]
        p, n = reference.exact(groups)
        v = []
        for pair in product(*(combinations(range(n), k) for n, k in sizes)):
            diffs = []
            for d, idx in zip(x, pair, strict=True):
                diffs.append(
                    len(d)
                    * (
                        d[list(idx)].mean(axis=0)
                        - np.delete(d, idx, axis=0).mean(axis=0)
                    )
                )
            v.append(sum(diffs) / 9)
        self.assertEqual(n, 40)
        np.testing.assert_allclose(p, (np.abs(v) >= abs(v[0]) - 1e-12).mean(axis=0))

    def test_detection_code_bounds(self):
        for n in (10, 127, 255, 993):
            k = np.arange(n + 1)
            code = np.rint(254 * k / n)
            low, high = reproductive.bound_codes(code, n)
            self.assertTrue(((low <= k) & (k <= high)).all())

    def test_pinned_manifest_and_bad_url(self):
        self.assertTrue(all(io.validate(k) for k in io.SNAP))
        with (
            patch.dict(io.SNAP, {"dummy": {"url": "https://example.org/escape"}}),
            self.assertRaises(ValueError),
        ):
            io.validate("dummy")


class PostHocTests(unittest.TestCase):
    def test_exact_detection_bounds(self):
        from .site import joint_bounds

        for n in range(1, 5):
            actual = {}
            for a, b, c in product(range(2**n), repeat=3):
                key = (a.bit_count(), b.bit_count(), c.bit_count())
                actual.setdefault(key, []).append((a & b & c).bit_count())
            for key, vals in actual.items():
                self.assertEqual(joint_bounds(n, key), (min(vals), max(vals)))
        with self.assertRaises(ValueError):
            joint_bounds(2, [3])

    def test_tree_holdout(self):
        from .stress import tree_oof

        rng = np.random.default_rng(808)
        frame = pd.DataFrame(
            {
                "GSR": rng.normal(size=99),
                "DR": rng.normal(size=99),
                validation.GROUP: np.repeat(["a", "b", "c"], 33),
            }
        )
        p = tree_oof(frame, ["GSR"], "DR")
        frame.loc[:32, "DR"] += 9876
        q = tree_oof(frame, ["GSR"], "DR")
        np.testing.assert_allclose(p[:33], q[:33])
        self.assertFalse(np.allclose(p[33:], q[33:]))
        with self.assertRaises(ValueError):
            tree_oof(frame, ["DR"], "DR")
        with self.assertRaises(ValueError):
            tree_oof(frame, ["GSH_signal"], "GSH_signal")
