"""Synthetic method and failure-mode tests. No source downloads required."""

import unittest
from math import inf, log

import numpy as np
from numpy.testing import assert_allclose

from .capacity import activity_ratio, thresholds, tight, tight_bounds
from .compartments import marginal_band
from .contrasts import assignments, contrast, paired, panel, unpaired
from .examples import relaxation
from .io import SNAP, pin
from .kinetics import (
    bracket,
    describe,
    equivalents,
    fraction_bounds,
    fractions,
    label_bounds,
    order,
    population,
    production,
    reference_adjusted,
    shared_order,
)
from .mixing import split
from .observations import bands
from .screen import flags


class Recovery(unittest.TestCase):
    def test_scale_and_overshoot(self):
        x = [4, 2, 7, 11]
        f = fractions(10, x, 0.1)
        assert_allclose(f, [0, -1 / 3, 0.5, 7 / 6])
        assert_allclose(f, fractions(20, np.array(x) * 2, 0.2))

    def test_unresolved_depletion(self):
        for b, w, g in [(1, 1, 0), (1, 2, 0), (2, 1, 1), (2, 0, -1), (np.nan, 1, 0)]:
            with self.assertRaises(ValueError):
                fractions(b, [w, 1], g)

    def test_missing_and_bad_inputs(self):
        for seq in [[0], [0, inf], [0, np.nan], [0, -1]]:
            with self.assertRaises(ValueError):
                fractions(10, seq, 0)
        for time in [[1, 2, 3], [0, 1, 1], [0, 2, 1], [0, inf, 3], [0, 1]]:
            with self.assertRaises(ValueError):
                bracket(time, [0, 0.3, 0.6], 0.5)

    def test_last_time_censored(self):
        r = describe([0, 2, 9], 10, [2, 4, 5], 0)
        self.assertEqual((r["half"].lower, r["half"].upper), (9, None))
        self.assertIsNone(r["half"].supported_through_end)

    def test_transient_return(self):
        y = bracket([0, 1, 2, 9, 10], [0, 1.1, 0.3, 1.0, 1.4], 1)
        self.assertEqual((y.lower, y.upper), (0, 1))
        self.assertTrue(y.later_below)
        self.assertEqual(y.supported_through_end, 9)
        self.assertFalse(y.nondecreasing)

    def test_last_return_not_sustained(self):
        y = bracket([0, 1, 2], [0, 0.1, 1], 1)
        self.assertEqual(y.upper, 2)
        self.assertIsNone(y.supported_through_end)

    def test_common_support(self):
        t = [0, 1, 2, 3]
        early = bracket(t, [0, 0.5, 0.55, 0.6], 0.5)
        late = bracket(t, [0, 0.3, 0.5, 0.8], 0.5)
        self.assertEqual(order(early, late), "unresolved")
        self.assertEqual(order(early, late, monotone=True), "unresolved")
        self.assertEqual(
            order(early, late, monotone=True, comparable=True), "test earlier"
        )
        self.assertEqual(
            order(late, early, monotone=True, comparable=True), "test later"
        )
        wide = bracket([0, 2, 3], [0, 0.6, 0.7], 0.5)
        self.assertEqual(
            order(wide, early, monotone=True, comparable=True), "unresolved"
        )

    def test_decline_blocks_monotone_reading(self):
        a = bracket([0, 1, 2, 3], [0, 0.3, 0.1, 0.7], 0.5)
        b = bracket([0, 1, 2, 3], [0, 0.6, 0.7, 0.8], 0.5)
        self.assertEqual(order(a, b, monotone=True, comparable=True), "unresolved")

    def test_safety_conjunction(self):
        x = {"stroma": "test later"}
        self.assertEqual(shared_order(x, ["stroma", "glands"]), "unresolved")
        x["glands"] = "test earlier"
        self.assertIn("contradicted", shared_order(x, list(x)))
        x["glands"] = "test later"
        self.assertIn("all required", shared_order(x, list(x)))
        with self.assertRaises(ValueError):
            shared_order({}, [])

    def test_survivors_and_reference_drift(self):
        assert_allclose(population([4, 10], [1, 0.5]), [4, 5])
        y = reference_adjusted([0, 5], 10, [4, 10], 10, [10, 20], 0)
        self.assertAlmostEqual(y["fraction"][-1], 1 / 6)
        with self.assertRaises(ValueError):
            population([4, 0], [1, 0])
        with self.assertRaises(ValueError):
            reference_adjusted([0, 1], 10, [4, 10], 10, [10, 0], 0)

    def test_error_boxes(self):
        rng = np.random.default_rng(34938)
        for after in [(0, 1), (3, 8), (12, 15)]:
            a, b = fraction_bounds((9, 11), (2, 3), after, 0.25)
            w = rng.uniform(2, 3, 1000)
            x = (rng.uniform(*after, 1000) - w) / (rng.uniform(9, 11, 1000) - w)
            self.assertTrue(a <= min(x) <= max(x) <= b)
        with self.assertRaises(ValueError):
            fraction_bounds((3, 5), (2, 3), (4, 5), 0)


class Chemistry(unittest.TestCase):
    def test_recycling_conserves_equivalents(self):
        assert_allclose(equivalents([0, 2, 4], [2, 1, 0]), [4, 4, 4])
        with self.assertRaises(ValueError):
            equivalents([0, 1], [0])
        with self.assertRaises(ValueError):
            equivalents(1, -1)

    def test_production_missing_boundaries(self):
        self.assertEqual(production(6, 8, 1), (0.0, inf))
        self.assertEqual(production(6, 8, 2, entry=(0, 0)), (1.0, inf))
        self.assertEqual(production(6, 8, 2, loss=(0, 0), entry=(0, 0)), (1.0, 1.0))
        self.assertEqual(production(6, 8, 1, loss=(1, 5), entry=(0, 0)), (3.0, 7.0))

    def test_contradictory_observations(self):
        with self.assertRaises(ValueError):
            production(8, 6, 1, loss=(0, 1))
        with self.assertRaises(ValueError):
            production(1, 2, 0)
        with self.assertRaises(ValueError):
            production(1, 2, 1, entry=(4, 1))

    def test_label_retention(self):
        self.assertEqual(
            label_bounds(
                1, 1, effective_enrichment=(0.5, 0.5), retained_fraction=(0.4, 0.8)
            ),
            (2.5, 5.0),
        )
        self.assertEqual(
            label_bounds(
                0, 1, effective_enrichment=(0, 1), retained_fraction=(0.4, 0.8)
            ),
            (0, inf),
        )
        self.assertEqual(
            label_bounds(
                0, 1, effective_enrichment=(0.2, 1), retained_fraction=(0.4, 0.8)
            ),
            (0, 0),
        )
        with self.assertRaises(ValueError):
            label_bounds(1, 1, effective_enrichment=(0, 0), retained_fraction=(0, 1))
        with self.assertRaises(ValueError):
            label_bounds(1, 1, effective_enrichment=(0, 2), retained_fraction=(0, 1))

    def test_full_series_witness(self):
        for v in [2, 3, 7, 20]:
            t = np.linspace(0, 1, 91)
            h = 2 + v * t + 2 * t - (v - 2) * t
            d = 2 - t
            assert_allclose(equivalents(h, d), 6 + 2 * t)
            assert_allclose(h, 2 + 4 * t)

    def test_relative_clock(self):
        for k in [0.5, 1, 2]:
            a = [0, log(2) / k, 1.6]
            for v in [0.3, 0.6, 1.0]:
                h = relaxation(v, k, 0.45, a)
                f = fractions(v / k, h, 0)
                self.assertAlmostEqual(f[1], 0.5)

    def test_capacity_envelope(self):
        rng = np.random.default_rng(102)
        for _ in range(40):
            c, m = rng.uniform(0.05, 0.95), rng.uniform(1.05, 5)
            boost = rng.uniform(1, 10)
            lo, hi = tight_bounds(c, m, boost)
            y = np.array(
                [tight(c, m, boost, x) for x in [*np.linspace(0, 2, 63), c / m]]
            )
            assert_allclose([lo, hi], [min(y), max(y)])
            crit = thresholds(c, m)[
                "minimal_boost_for_possible_match_under_complete_binding"
            ]
            self.assertAlmostEqual(tight_bounds(c, m, crit)[1], 1.0)

    def test_equal_occupancies(self):
        self.assertAlmostEqual(activity_ratio(0.3, 9, 0.2, 0.2), 0.3)
        with self.assertRaises(ValueError):
            activity_ratio(0.3, 9, -0.2, 1)
        with self.assertRaises(ValueError):
            tight(1, -0.2, 2, 1)
        with self.assertRaises(ValueError):
            thresholds(2, 3)


class Design(unittest.TestCase):
    def test_no_within_change(self):
        v = split([2, 1], [2, 1], [1, 9], [9, 1])
        self.assertAlmostEqual(v["within_class_component"], 0.0)
        self.assertAlmostEqual(v["fixed_reference_weights_ratio"], 1.0)
        self.assertGreater(v["observed_ratio"], 1.0)

    def test_composition_symmetry(self):
        values = ([3, 2], [1, 4], [1, 7], [8, 2])
        a = split(*values)
        b = split(*[values[k] for k in (1, 0, 3, 2)])
        for term in ["composition_component", "within_class_component", "net_change"]:
            self.assertAlmostEqual(a[term], -b[term])
        with self.assertRaises(ValueError):
            split([3, 2], [1, 4], [0, 1], [1, 2])

    def test_joint_events(self):
        a = paired([[-1, 1], [1, 2], [-1, -2], [0, 0]])
        self.assertEqual(a[0]["both_directions"], 1)
        self.assertEqual(a[2]["M_minus_C_positive"], 2)
        self.assertEqual(a[0]["pairs"], 4)

    def test_assignments_are_sample_based(self):
        y = np.array([[1, 2], [1, 2], [3, 1], [3, 1]])
        mask = np.array([False, False, True, True])
        n, m = assignments(panel(y), mask)
        self.assertEqual(n, 6)
        assert_allclose(m, [2, 2, 2])
        self.assertAlmostEqual(unpaired(y, mask)[0]["assignment_fraction"], 1 / 3)
        with self.assertRaises(ValueError):
            contrast(y, ~np.array([True] * 4))

    def test_unknown_intergene_correlation(self):
        lo, hi = marginal_band(-0.000269, -0.001445, 6, 4)
        a, b = marginal_band(0.095434, 0.332361, 6, 4)
        self.assertLess(a - hi, 0)
        self.assertGreater(b - lo, 0)

    def test_strokes_reject_single_dark_pixels(self):
        img = np.ones((25, 45)) * 255
        img[2, 5] = 0
        img[8:13, 6:40] = 0
        assert_allclose(bands(img, (0, 45, 0, 25), 128, 28), [10])
        with self.assertRaises(ValueError):
            bands(img, (0, 3, 0, 6), 128, 2)

    def test_negative_control_keyword(self):
        a = flags("Loss of stromal and epithelial GSH after wash-out in endometriosis.")
        self.assertTrue(a["GSH_lesion_stop_both_cell_terms"])
        self.assertFalse(flags("Cell survival after drug withdrawal.")["GSH_and_stop"])

    def test_sources_locked(self):
        for key in list(SNAP):
            pin(key)
        bad = "bad.txt"
        SNAP[bad] = {**pin("s4.csv"), "url": "https://example.org/branch/filename.txt"}
        try:
            with self.assertRaises(ValueError):
                pin(bad)
        finally:
            del SNAP[bad]


if __name__ == "__main__":
    unittest.main()
