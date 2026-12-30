"""Independent arithmetic and consistency tests using public aggregates or toy arrays."""

import unittest
from itertools import combinations, permutations, product

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

from .follicular import measures
from .io import HERE, OUT
from .metabolites import evaluate
from .phase import estimate
from .specificity import bridge, linkage_bounds
from .test_results import meta, result
from .withdrawal import recover_contrasts


class Methods(unittest.TestCase):
    def test_matching_against_enumeration(self):
        for values in product((False, True), repeat=6):
            a = np.array(values).reshape(2, 3)
            for k in [1, 2]:
                observed = [
                    sum(a[i, j] for i, j in zip(left, right, strict=True))
                    for left in combinations(range(2), k)
                    for right in permutations(range(3), k)
                ]
                for graph in [a, a.T]:
                    self.assertEqual(
                        linkage_bounds(graph, k), (min(observed), max(observed))
                    )

    def test_invalid_matching(self):
        for m, k in [
            ([[True]], 0),
            ([[True]], 2),
            ([[1]], 1),
            ([True, False], 1),
            ([[True]], True),
        ]:
            with self.assertRaises(ValueError):
                linkage_bounds(m, k)

    def test_contrast_arithmetic(self):
        a = np.array([[3, 1], [6, 2], [4, 4], [3, 3]])
        x, y, z = bridge(a, ["EC", "NC", "EC", "EU"])
        assert_allclose(x, [-2.5, 0.5, 3])
        assert_allclose(x, y + z)
        with self.assertRaises(ValueError):
            bridge(a, ["EU", "EU", "EC", "EU"])

    def test_exclude_unsupported_strata(self):
        m = pd.DataFrame(
            {
                "date": [1, 1, 1, 2, 2, 2, 2],
                "phase": ["PE", "PE", "ESE", "PE", "PE", "PE", "MSE"],
                "group": [
                    "endometriosis",
                    "normal",
                    "normal",
                    "endometriosis",
                    "normal",
                    "normal",
                    "endometriosis",
                ],
            }
        )
        v = pd.DataFrame({"value": [3, 1, 200, 7, 1, 3, 500]})
        out, nt, nc, _ = estimate(m, v, "date")
        assert_allclose(nt, [1, 1])
        assert_allclose(nc, [1, 2])
        self.assertAlmostEqual(out["sample count"].value, 19 / 5)
        self.assertAlmostEqual(out["equal strata"].value, 3.5)
        self.assertAlmostEqual(
            out["effective information"].value, (0.5 * 2 + 2 / 3 * 5) / (0.5 + 2 / 3)
        )

    def test_mismatched_strata(self):
        m = pd.DataFrame(
            {
                "date": [1, 2],
                "phase": ["PE", "ESE"],
                "group": ["normal", "endometriosis"],
            }
        )
        with self.assertRaises(ValueError):
            estimate(m, pd.DataFrame({"value": [3, 4]}), "date")

    def test_reconstruct_any_active_stage(self):
        rng = np.random.default_rng(101)
        for k in [2, 3, 7, 11]:
            means = rng.normal(size=(17, k))
            obs = np.column_stack(
                [
                    means[:, j] - np.delete(means, j, axis=1).mean(axis=1)
                    for j in range(k)
                ]
            )
            for ref in range(k):
                assert_allclose(
                    recover_contrasts(obs, ref), means - means[:, [ref]], atol=1e-13
                )

    def test_reject_unbalanced_source(self):
        for v in [np.ones(5), np.ones((1, 7)), [[np.nan, 2]], [[0]]]:
            with self.assertRaises(ValueError):
                recover_contrasts(v)

    def test_fluid_ratios_reverse(self):
        a, b = np.array([2, 3, 8, 13]), np.array([3, 4, 10, 50, 51])
        x, y = measures(a, b), measures(b, a)
        for k in ["geometric_ratio", "median_ratio", "arithmetic_ratio"]:
            self.assertAlmostEqual(x[k] * y[k], 1)
        for low, hi in [
            ("welch_low", "welch_high"),
            ("omit_one_min", "omit_one_max"),
            ("arithmetic_omit_min", "arithmetic_omit_max"),
        ]:
            self.assertAlmostEqual(x[low] * y[hi], 1)
        self.assertAlmostEqual(x["rank_fraction"] + y["rank_fraction"], 1)
        with self.assertRaises(ValueError):
            measures([0, 1, 2], a)

    def test_catalog_names_can_add_a_lead(self):
        docs = {
            "x": "Human granulosa cells during recovery",
            "y": "Endometriosis",
            "z": "unrelated",
        }
        counts, leads = evaluate("test", docs, {"x": {"glutathione"}})
        self.assertEqual(counts["reproductive_metabolite_and_stop"], 1)
        self.assertEqual([v["accession"] for v in leads], ["x", "y"])


class Findings(unittest.TestCase):
    def test_reference_decomposition(self):
        d = result("RNA_references")
        self.assertEqual(len(d), 24)
        assert_allclose(d.EC_vs_NC_fold, d.EU_vs_NC_fold * d.EC_vs_EU_fold, rtol=1e-7)
        v = d.query("subset=='all' and method=='log2(normalized + 1)'")
        assert_allclose(
            v.EU_vs_NC_fold, [0.319766215, 1.73006834, 5.41041628], rtol=1e-6
        )
        assert_allclose(
            v.EC_vs_EU_fold, [0.220900218, 1.08393597, 4.90690313], rtol=1e-6
        )

    def test_bounds_allow_partial_linkage(self):
        d = result("RNA_unknown_pairs")
        self.assertTrue((d.minimum_pairs <= d.maximum_pairs).all())
        self.assertTrue((d.maximum_pairs <= d.assumed_pairs).all())
        q = d[(d.criterion == "both directions") & (d.subset == "all")]
        x = q[q.assumed_pairs == 7]
        self.assertEqual((x.minimum_pairs.min(), x.maximum_pairs.max()), (3, 5))
        self.assertEqual(q.loc[q.assumed_pairs == 4, "minimum_pairs"].min(), 0)

    def test_probes(self):
        d = result("paired_consistency")
        x = d[(d.criterion == "both directions") & (d.phase == "all")]
        self.assertEqual(x.median_probe_pairs.tolist(), [0, 4])
        self.assertEqual(x.pairs_in_all_combinations.tolist(), [0, 2])
        self.assertEqual(x.pairs_in_any_combination.tolist(), [0, 7])
        self.assertTrue((d.pairs_in_all_combinations <= d.smallest_count).all())
        self.assertTrue((d.pairs_in_any_combination >= d.largest_count).all())
        a = result("epithelial_sensitivity")
        assert_allclose(
            a.relative_difference, a.gene_difference - a.marker_difference, atol=1e-7
        )
        self.assertTrue(a.loc[~a.verified_paired, "within_pair_spearman"].isna().all())

    def test_same_phase_comparison(self):
        d = result("uterine_diagnosis")
        self.assertTrue((d.probe_both_directions == 0).all())
        v = d[(~d.include_GSE4888_overlap) & (d.weight == "sample count")]
        self.assertEqual(v.affected.tolist(), [4, 10])
        self.assertEqual(v.control.tolist(), [8, 19])
        self.assertEqual(v.one_small_arm.tolist(), [3, 3])
        assert_allclose(v.C_fold, [0.402989774, 0.654579826])
        assert_allclose(v.M_fold, [0.568795495, 0.762446413])

    def test_support_is_sparse(self):
        d = result("cycle_matched")
        x = d[(d.target == "GCLC") & (d.requested == 0.25)]
        self.assertEqual(x.within.tolist(), [49, 2, 1])
        self.assertEqual(x.more_extreme.tolist(), [3, 0, 0])
        c = result("cycle_controls")
        self.assertAlmostEqual(x.target_cycle_log2.iat[0], c.change.iat[0])

    def test_withdrawal_clock_is_hormonal(self):
        d = result("organoid_stages")
        self.assertEqual(len(d), 35)
        self.assertTrue(d.relative_to_P4_BH.isna().all())
        self.assertTrue(
            d.loc[d.additional_stage_after_withdrawal, "withdrawal_hours"].isna().all()
        )
        x = d[(d.gene == "GCLC") & d.withdrawal_hours.notna()]
        self.assertEqual(x.withdrawal_hours.tolist(), [24, 48])
        assert_allclose(x.relative_to_P4_fold, [0.488, 0.472], atol=0.001)
        z = meta("organoid_check")
        self.assertEqual(z["organoid_lines"], 6)
        self.assertLess(z["maximum_reconstruction_error"], 1e-10)
        self.assertLess(z["maximum_BH_difference"], 1e-10)
        self.assertIsNone(z["post_ferroptosis_GSH_recovery"])

    def test_separate_control_contrast(self):
        a = result("organoid_control")
        q = a.pivot(index="gene", columns="source", values="fold")
        assert_allclose(q["3A"] * q["3C"], q["derived"], rtol=1e-7)
        self.assertTrue(a.loc[a.source == "derived", "source_BH"].isna().all())
        x = a[a.source == "3C"].set_index("gene")
        self.assertFalse(x.at["GCLC", "source_plot_filter_pass"])
        self.assertLess(x.at["GCLC", "source_BH"], 0.003)
        self.assertGreater(x.at["GCLM", "source_BH"], 0.2)
        self.assertGreater(q.loc["GCLC", "derived"], 1)

    def test_fluid_and_limits(self):
        d = result("fluid_product")
        self.assertTrue((d.welch_low < 1).all() and (d.welch_high > 1).all())
        self.assertGreater(d.arithmetic_ratio.iloc[0], 1.6)
        self.assertLess(d.median_ratio.iloc[0], 0.8)
        assert_allclose(d.geometric_ratio, [0.969342956, 1.00579692, 0.994760299])
        m = meta("fluid_check")
        self.assertFalse(m["unambiguous_identification_verified"])
        self.assertLess(abs(m["ppm_if_assumed"]), 0.1)
        self.assertEqual(m["QC_profiles"], 10)
        self.assertIsNone(m["synthesis"])
        self.assertIsNone(m["GCL_activity"])
        self.assertIsNone(m["recovery"])
        c = result("fluid_coverage")
        self.assertEqual(c.candidate_formula.sum(), 1)
        self.assertEqual(c.GSH_formula.sum() + c.GSSG_formula.sum(), 0)

    def test_coverage(self):
        h = pd.read_csv(HERE / "header_sources.tsv", sep="\t")
        self.assertEqual(h.accession.nunique(), 352)
        self.assertTrue(h.bytes.eq(8192).all())
        if (OUT / "metabolite_catalogs.tsv").exists():
            c = result("metabolite_catalogs")
            self.assertEqual(c.records.tolist(), [2560, 352, 1890])
            self.assertEqual(c.lesion.sum(), 6)
            self.assertEqual(c.reproductive_metabolite_and_stop.sum(), 0)
            self.assertEqual(c.named_all_three.sum(), 60)


if __name__ == "__main__":
    unittest.main()
