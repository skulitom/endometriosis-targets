"""Exhaustive tiny examples and checks of the public aggregate results."""

import unittest
from fractions import Fraction
from itertools import product

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

from .allocation import (
    can_all_be_lower,
    erase_threshold,
    fraction_range,
    minimum_opposite,
    restricted_mean,
    signal_range,
)
from .donor_check import choose, decompose
from .donor_matching import changes, frontier, select_pairs
from .io import DONOR_PINS, pin, verify_note
from .test_results import meta, result
from .verify_donors import feasible, linear_threshold


def allocations(caps):
    for values in product(*(range(n + 1) for n in caps.values())):
        yield dict(zip(caps, values, strict=True))


class Bounds(unittest.TestCase):
    def test_fraction_with_and_without_omitted_people(self):
        caps = {"p": 3, "q": 1, "r": 2}
        for selected in [set(caps), {"p", "r"}, {"q"}]:
            for k in range(7):
                actual = []
                for v in allocations(caps):
                    if sum(v.values()) == k:
                        actual.append(
                            sum(Fraction(v[i], caps[i]) for i in selected)
                            / len(selected)
                        )
                self.assertEqual(
                    fraction_range(caps, selected, k), (min(actual), max(actual))
                )

    def test_positive_signal_all_placements_and_allocations(self):
        caps = {1: 2, 2: 1, 3: 1}
        for selected in [{1, 2}, {2}, {1, 2, 3}]:
            values = {}
            for v in product(range(4), repeat=4):
                by_person = {1: (v[0] + v[1]) / 2, 2: v[2], 3: v[3]}
                avg = sum(by_person[i] for i in selected) / len(selected)
                key = (sum(x > 0 for x in v), sum(v))
                values.setdefault(key, []).append(avg)
            for (k, total), candidates in values.items():
                assert_allclose(
                    signal_range(caps, selected, k, total, lower=1, upper=3),
                    [min(candidates), max(candidates)],
                )
        # Relaxed intervals are infimum/supremum when the floor is zero.
        assert_allclose(signal_range(caps, {1}, 4, 5), [0, 2.5])

    def test_strict_order_with_unused_capacity_outside_pairs(self):
        a = {1: 2, 2: 3, 3: 1}
        b = {1: 4, 2: 1, 4: 2}
        selected = {1, 2}
        valid = {
            (sum(x.values()), sum(y.values()))
            for x in allocations(a)
            for y in allocations(b)
            if all(x[i] * b[i] < y[i] * a[i] for i in selected)
        }
        for k, l in product(range(7), range(8)):
            self.assertEqual(can_all_be_lower(a, b, selected, k, l), (k, l) in valid)
            self.assertEqual(feasible(a, b, selected, k, l), (k, l) in valid)
        self.assertEqual(minimum_opposite([2, 3], [4, 1], 0), 2)
        self.assertIsNone(minimum_opposite([2, 3], [4, 1], 4))
        self.assertFalse(can_all_be_lower({1: 2}, {1: 4}, {1}, 1, 2))

    def test_selection_requires_observations_in_each_class(self):
        caps = {
            ("EcP", "Stromal"): {1: 7, 2: 12, 3: 18},
            ("EuE", "Stromal"): {1: 21, 2: 12, 3: 12},
            ("EcP", "Epithelial"): {1: 2, 2: 12},
            ("EuE", "Epithelial"): {2: 12, 3: 13},
        }

        def paired(design):
            return choose(caps, "EcP", "EuE", "Stromal", 10, design)

        self.assertEqual(paired("separate groups"), ({2, 3}, {1, 2, 3}))
        self.assertEqual(paired("paired class"), ({2, 3}, {2, 3}))
        self.assertEqual(paired("paired both classes"), ({2}, {2}))

    def test_threshold_and_lp(self):
        for a, b, x, y in [
            ([2, 4], [4, 1, 5], 0.12, 0.09),
            ([3, 4, 2], [1, 10], 2, 2),
            ([2, 2], [4, 4], 2, 1),
            ([1, 20], [1, 8], 0.2, 2.5),
        ]:
            h = erase_threshold(a, b, x, y)
            self.assertEqual(h, erase_threshold(b, a, y, x))
            self.assertAlmostEqual(h, linear_threshold(a, b, x, y))
            if h is not None:
                low, high = restricted_mean(a, x, h)
                self.assertLessEqual(low, x + 1e-12)
                self.assertGreaterEqual(high, x - 1e-12)
        self.assertIsNone(erase_threshold([3, 3], [4, 4], 1, 2))
        self.assertEqual(restricted_mean([3, 8, 5], 0, 1), (0, 0))

    def test_invalid(self):
        for f in [
            lambda: fraction_range({1: 0}, {1}, 0),
            lambda: fraction_range({1: 2}, set(), 1),
            lambda: fraction_range({1: 2}, {1}, 3),
            lambda: signal_range({1: 2}, {1}, 0, 1),
            lambda: signal_range({1: 2}, {1}, 2, 4, lower=1, upper=1.5),
            lambda: minimum_opposite([0], [2], 0),
            lambda: minimum_opposite([1], [2, 3], 0),
            lambda: restricted_mean([0], 1, 0.2),
            lambda: erase_threshold([1], [2], 0, 2),
        ]:
            with self.assertRaises(ValueError):
                f()


class Matching(unittest.TestCase):
    def test_strict_two_axis_ranking_with_ties(self):
        z = np.random.default_rng(7).integers(0, 8, size=(65, 2))
        expected = [not ((z < obs).all(axis=1)).any() for obs in z]
        np.testing.assert_array_equal(frontier(z), expected)
        d = pd.DataFrame([[2, 2], [np.nan, 3], [2, 1], [3, 1], [1, 1]])
        r = changes(d, pd.Series([2, 2]))
        self.assertEqual((r["available"], r["below_both"], r["ties_either"]), (4, 1, 2))
        self.assertEqual(r["points_without_any_strictly_lower_in_both"], 3)
        with self.assertRaises(ValueError):
            frontier([[1, np.nan]])

    def test_reference_ties_and_zeros(self):
        z = pd.DataFrame(np.ones((62, 2)), index=["GCLC", "GCLM"] + list(range(60)))
        z.loc[0, 0] = 0
        hits = list(select_pairs(z, "GCLC", [0, 1]))
        self.assertEqual(len(hits), 4)
        for _, keys in hits:
            self.assertEqual(set(keys), set(range(1, 60)))

    def test_zero_detection_has_no_conditional_value(self):
        cols = ["mean_expression", "fraction", "positive", "per_detection"]
        a = pd.DataFrame([[0, 0, 0, np.nan], [0.2, 0.5, 2, 0.4]], columns=cols)
        b = pd.DataFrame([[0.1, 0.25, 1, 0.4], [0.12, 0.4, 2, 0.3]], columns=cols)
        d = decompose(a, b)
        self.assertTrue(np.isnan(d.per_detection_ratio[0]))
        self.assertEqual(d.detection_ratio[0], 0)
        self.assertAlmostEqual(d.per_detection_ratio[1], 4 / 3)
        with self.assertRaises(ValueError):
            decompose(a, b.iloc[::-1])
        a.at[1, "mean_expression"] = 0.4
        with self.assertRaises(ValueError):
            decompose(a, b)


class PublicDonorResults(unittest.TestCase):
    def test_inputs_and_coverage(self):
        for note in ["DONOR_NOTE", "SCALING_NOTE", "MATCHING_NOTE", "WEIGHT_NOTE"]:
            verify_note(note)
        for name in DONOR_PINS["added"]:
            self.assertEqual(pin(name)["group"], "donor")
        d = meta("donor_audit")
        self.assertEqual(
            (d["cells"], d["donor_codes"], d["sample_groups"]), (104343, 14, 30)
        )
        self.assertEqual(d["verified_tissue_class_sums"], 30)
        self.assertEqual(d["all_records"], 27722 * 30)
        for key in [
            "withdrawal_data",
            "kinetic_inference",
            "independent_replication",
            "export_code_verified",
            "original_individual_counts_refit",
        ]:
            self.assertFalse(d[key])
        mix = result("donor_mix")
        self.assertEqual(mix.people_with_both.tolist(), [7, 3, 3, 9])
        assert_allclose(
            mix.equal_donor_epithelial_percent,
            [23.275, 0.480, 73.989, 46.011],
            atol=0.0005,
        )
        n = result("donor_sources")
        self.assertEqual(
            n.contributing_codes_pooled.tolist(), [8, 7, 4, 3, 3, 3, 9, 9, 6, 5]
        )
        self.assertEqual(
            n.loc[
                n.site.eq("EcO") & n["class"].eq("Epithelial"), "cells_pooled"
            ].item(),
            30,
        )
        self.assertTrue(n.cells_pooled.ne(n.cells_alternate).all())
        z = result("donor_coverage")
        self.assertTrue(
            (z.inverse_concentration <= z.contributing_codes + 1e-7)
            .where(z.contributing_codes > 0, True)
            .all()
        )

    def test_scale_and_ratios(self):
        s = result("donor_scale")
        self.assertEqual(s.near_integer.tolist(), [54833, 0, 17, 0])
        self.assertTrue(s.one_detection_rows.eq(55761).all())
        z = result("donor_site")
        self.assertEqual(len(z), 80)
        assert_allclose(z.test_mean / z.reference_mean, z.mean_ratio)
        assert_allclose(z.detection_ratio * z.per_detection_ratio, z.mean_ratio)
        assert_allclose(
            z.test_mean / z.test_detected_fraction, z.test_signal_per_detection
        )
        g = z[z.gene.eq("GCLC") & z.test.eq("EcP")]
        assert_allclose(
            g.per_detection_ratio,
            [0.62772, 0.79507, 0.96767, 0.83643, 0.84452, 0.99889],
            atol=0.00001,
        )
        ctrl = g[g.reference.eq("Ctrl")]
        self.assertTrue(
            ctrl.detection_ratio.gt(1).all() and ctrl.mean_ratio.lt(1).all()
        )
        for col in ["per_detection_ratio", "detection_ratio", "mean_ratio"]:
            d = z.pivot(
                index=["class", "gene"], columns=["test", "reference"], values=col
            )
            for lesion, other in product(["EcP", "EcO"], ["EuE", "EcPA"]):
                assert_allclose(d[lesion, "Ctrl"], d[lesion, other] * d[other, "Ctrl"])

    def test_detection_bounds(self):
        z = result("donor_bounds")
        self.assertEqual(len(z), 720)
        a = z[z.measure.eq("detection")]
        self.assertEqual(
            a.direction.value_counts().to_dict(),
            {"either sign": 214, "higher": 1, "insufficient coverage": 25},
        )
        forced = a[a.direction.eq("higher")].iloc[0]
        self.assertEqual(
            (
                forced.lesion,
                forced["class"],
                forced.gene,
                forced.minimum_cells,
                forced.lesion_codes,
            ),
            ("EcO", "Epithelial", "GCLM", 10, 2),
        )
        p = a[
            a.gene.eq("GCLC")
            & a.lesion.eq("EcP")
            & a.reference.eq("Ctrl")
            & a.minimum_cells.eq(1)
        ]
        assert_allclose(p.difference_low, [-0.306, -0.259], atol=0.001)
        assert_allclose(p.difference_high, [0.433, 0.377], atol=0.001)
        for key in ["signal_scale", "signal_relaxed"]:
            v = z[z.measure.eq(key)]
            self.assertEqual(v.direction.eq("either sign").sum(), 215)
        j = result("donor_joint")
        self.assertEqual(len(j), 72)
        self.assertTrue(
            j.filter(regex="_required$").loc[j.class_coverage].eq(False).all(axis=None)
        )
        self.assertTrue(
            j.filter(regex="_compatible$").loc[~j.class_coverage].isna().all(axis=None)
        )

    def test_paired_constraints(self):
        p = result("donor_pair_directions")
        self.assertEqual(len(p), 50)
        self.assertTrue(p.lesion_codes.equals(p.reference_codes))
        g = p[p.gene.eq("GCLC") & p.minimum_cells.eq(1)]
        self.assertEqual(g.lesion_codes.tolist(), [7, 7, 2, 2])
        self.assertTrue(
            g.all_strictly_lower_possible.all() and g.all_strictly_higher_possible.all()
        )
        self.assertTrue(p.all_strictly_higher_possible.all())
        self.assertEqual(
            p[~p.all_strictly_lower_possible].gene.tolist(), ["GPX4", "GPX4"]
        )

    def test_weighting_sensitivity(self):
        e = result("donor_heterogeneity")
        self.assertEqual(len(e), 40)
        c = e[e.lesion.eq("EcP") & e.reference.eq("Ctrl") & e.gene.eq("GCLC")]
        assert_allclose(c.allowance_at_first_overlap, [0.222, 0.256], atol=0.0005)
        for i in [10, 25, 50, 100]:
            can = e[f"min_difference_at_{i}pct"].le(0) & e[
                f"max_difference_at_{i}pct"
            ].ge(0)
            self.assertTrue(can.equals(e.allowance_at_first_overlap.le(i / 100)))

    def test_context(self):
        d = result("donor_common")
        self.assertEqual(len(d), 720)
        self.assertTrue(
            d.available.eq(d.below_both + d.below_exactly_one + d.below_neither).all()
        )
        self.assertTrue(d.points_including_target.eq(d.available + 1).all())
        g = d[
            d.gene.eq("GCLC")
            & d.matching.eq("reference")
            & d.selection.eq("nearest")
            & d.width.eq(200)
        ]
        p = g[g.test.eq("EcP")]
        self.assertEqual(p.reference.tolist(), ["Ctrl", "EuE", "EcPA"])
        self.assertEqual(p.below_both.tolist(), [0, 4, 53])
        self.assertEqual(p.available.tolist(), [200] * 3)
        self.assertEqual(p.points_without_any_strictly_lower_in_both.iloc[0], 6)
        self.assertEqual(g.loc[g.test.eq("EcPA"), "below_both"].item(), 0)
        m = result("donor_background")
        b = m[
            m.gene.eq("GCLC")
            & m.lesion.eq("EcP")
            & m.reference.eq("Ctrl")
            & m.log2_tolerance.eq(0.25)
        ]
        self.assertEqual(b.reference_matches.tolist(), [955, 994])
        self.assertEqual(b.per_detection_ratio_below.tolist(), [20, 21])

    def test_stromal_and_ovarian_follow_up_limits(self):
        d = result("donor_stromal")
        self.assertTrue(d.source_pairs.eq(8).all())
        assert_allclose(d.fold, 2**d.log2)
        self.assertTrue(
            (
                d.pointwise_low.lt(1) & d.pointwise_high.gt(1) & d.source_BH.gt(0.46)
            ).all()
        )
        v = result("donor_ovary")
        self.assertEqual(len(v), 12)
        self.assertTrue(v.status.eq("unresolved").all())
        self.assertFalse(v.compatible_follow_up_in_atlas.any())
        self.assertTrue(v[["relative_rate", "half_return_hours"]].isna().all(axis=None))
        self.assertEqual(set(v.both_GCL_positive_means), {4, 5})
