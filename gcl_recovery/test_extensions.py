"""Checks of archive review, sample labels, median sensitivity and RNA scores."""

import unittest
from fractions import Fraction
from itertools import product

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

from .balance import crossing, extrema
from .exact_ranks import exact_extrema
from .io import HERE, SDRF_PINS, verify_note
from .label_limits import compare, extended_median
from .rescreen import identify, pooled, url
from .sdrf import classify
from .test_results import meta, result


class AdditionalReview(unittest.TestCase):
    def test_frozen_questions(self):
        for note in [
            "SEARCH_NOTE",
            "OMISSION_NOTE",
            "PROTEOME_NOTE",
            "LABEL_NOTE",
            "BALANCE_NOTE",
            "WEIGHT_REGION",
        ]:
            verify_note(note)

    def test_screening_scope(self):
        for term in ["glutathionylation", "GSH", "GSSG", "γ-Glu-Cys", "GCLM", "GSR"]:
            self.assertTrue(identify(term, True)["direct_rule"])
            self.assertFalse(identify(term, False)["direct_rule"])
            self.assertTrue(identify("granulosa " + term, False)["direct_rule"])
        for term in ["thawing", "wash-out", "reoxygenation", "drug free", "recovery"]:
            r = identify("oocytes under oxidative stress during " + term, True)
            self.assertTrue(r["indirect_rule"])
            self.assertFalse(r["direct_rule"])
        self.assertTrue(
            identify("ferroptosis in endometriotic stromal cells", False)["cell_rule"]
        )
        self.assertFalse(
            identify("endometrial cells stained by histology", True)["selected"]
        )

    def test_url_link_types(self):
        for record, host in [
            ("12860343", "pubmed.ncbi.nlm.nih.gov"),
            ("GSE247695", "www.ncbi.nlm.nih.gov"),
            ("PMC12", "pmc.ncbi.nlm.nih.gov"),
            ("ST0123", "www.metabolomicsworkbench.org"),
            ("10.0001/example", "doi.org"),
        ]:
            self.assertTrue(url(record).startswith("https://" + host + "/"))
        with self.assertRaises(ValueError):
            url("../other")

    def test_partitions(self):
        totals = result("search_counts")
        self.assertEqual(totals.n.tolist(), [29548, 424, 2493, 10000, 10742, 607, 155])
        reviewed = result("search_reviewed")
        follow = result("search_omissions")
        self.assertTrue((reviewed.direct_rule | reviewed.indirect_rule).all())
        self.assertTrue(
            (follow.cell_rule & ~follow.direct_rule & ~follow.indirect_rule).all()
        )
        full = pd.concat([reviewed, follow])
        self.assertFalse(full.duplicated(["archive", "record"]).any())
        self.assertEqual(len(full), totals.selected.sum())
        self.assertEqual(len(follow), totals.secondary_only.sum())
        self.assertEqual(
            set(reviewed.loc[reviewed.in_initial_flags, "record"]),
            set(result("archive_flags").record),
        )
        self.assertTrue({"19498006", "33378529"} <= set(follow.record))
        a = meta("search_audit")
        self.assertEqual(a["unique_ids_in_selection"], full.record.nunique())
        self.assertEqual(a["rows_in_main_ledger"], full.in_main_ledger.sum())
        self.assertEqual(
            a["first_stage_primary_reasons"], reviewed.category.value_counts().to_dict()
        )
        q = pd.read_csv(HERE / "expanded_queries.tsv", sep="\t")
        self.assertEqual(a["queries"], len(q))
        self.assertEqual(a["at_limit"], int((q["returned"] == q["limit"]).sum()))

    def test_pooled_variability_includes_between_group(self):
        values = [[1, 2, 1, 4], [8, 9, 13], [4, 4]]
        joined = np.concatenate(values)
        stats = [(len(x), np.mean(x), np.std(x, ddof=1)) for x in values]
        assert_allclose(
            pooled(stats), (len(joined), np.mean(joined), np.std(joined, ddof=1))
        )
        with self.assertRaises(ValueError):
            pooled([(1, 1, 0)])

    def test_corrected_fluid_identifier_and_rounding(self):
        raw = result("search_fluid")
        self.assertEqual(set(raw.PMID), {12860343})
        reviewed = result("search_reviewed").set_index("record")
        self.assertEqual(reviewed.loc["12860343", "setting"], "Peritoneal fluid")
        self.assertNotEqual(reviewed.loc["12875700", "category"], "extracellular")
        self.assertEqual(raw.n.tolist(), [11, 10, 17, 12, 21, 29])
        s = meta("search_audit")["PMID_12860343"]
        ratios = []
        for ends in product([-0.005, 0.005], repeat=4):
            x = raw.mean_micromol_per_ml.to_numpy()[:4] + ends
            ratios.append(
                np.average(x[:2], weights=[11, 10])
                / np.average(x[2:], weights=[17, 12])
            )
        assert_allclose(
            [s["rounding_only_ratio_low"], s["rounding_only_ratio_high"]],
            [min(ratios), max(ratios)],
        )

    def test_sample_inventory(self):
        self.assertEqual(len(SDRF_PINS), 36)
        d = result("sdrf_coverage")
        self.assertEqual((len(d), d.accession.nunique()), (25, 24))
        self.assertEqual(int(d.mentions_time_field.sum()), 1)
        self.assertFalse(d.mentions_glutathione.any() or d.mentions_stop_term.any())
        self.assertTrue(classify("GSH recovery")["mentions_stop_term"])
        self.assertTrue(classify("GSH recovery")["mentions_glutathione"])
        self.assertTrue(classify("SILAC standard")["mentions_label"])
        self.assertFalse(classify("SILAC standard")["mentions_glutathione"])
        self.assertEqual(len(result("sdrf_projects")), 9)

    def test_files_not_people(self):
        a = meta("sdrf_audit")
        self.assertFalse(
            a["matched_people_confirmed"] or a["sample_identity_confirmed"]
        )
        self.assertEqual(a["imputed_samples"], 0)
        self.assertEqual(a["IPX0003337000_shared_pre_post"], 0)
        self.assertFalse(a["IPX0003337000_matched_changes_computed"])
        self.assertEqual(a["IPX0004595000_same_label_and_group_in_both_modes"], 50)
        labels = result("sdrf_overlap")
        self.assertEqual(labels.unpooled_labels.sum(), 24)
        self.assertEqual(labels.RNA_columns_matching_label.sum(), 20)
        self.assertEqual(labels.extra_protein_labels.tolist(), [4, 0, 0])
        d = result("sdrf_coverage").set_index("sheet")
        self.assertEqual(
            d.loc["PXD036497", "data_files"], 24 + a["PXD036497_pooled_files"]
        )
        ref = result("sdrf_standard")
        self.assertEqual(ref.raw_files.sum(), 115)
        self.assertEqual(ref.light_source_labels.sum(), 16)
        self.assertTrue((ref.paired_heavy_channels == ref.raw_files).all())
        self.assertFalse(ref.individual_codes_available.any())


class ReferenceSensitivity(unittest.TestCase):
    def test_small_exact_medians_and_ties(self):
        y = [-1, 0, 0, 2]
        for x in [[-3, -1, 0, 1], [0, 0, 2, 4, 8], [-1, 1, 0]]:
            for extra in range(len(x)):
                observed = compare(x, y, extra)
                brute = []
                share = []
                for z in product([-10, 0, 10], repeat=extra):
                    v = list(x) + list(z)
                    brute.append(np.median(v))
                    share.append(
                        np.mean([0.5 if a == b else float(a > b) for a in v for b in y])
                    )
                assert_allclose(extended_median(x, extra), [min(brute), max(brute)])
                assert_allclose(
                    [
                        observed["extended_pair_share_low"],
                        observed["extended_pair_share_high"],
                    ],
                    [min(share), max(share)],
                )
                if extra:
                    tied = (
                        np.mean(y) + observed["new_group_log2_gap_needed_for_mean_tie"]
                    )
                    self.assertAlmostEqual(np.mean(x + [tied] * extra), np.mean(y))

    def test_bad_median_inputs(self):
        for x, n in [([], 0), ([0, 1], 2), ([0], -1), ([np.nan, 0], 0), ([1, 2], 1.2)]:
            with self.assertRaises(ValueError):
                extended_median(x, n)
        with self.assertRaises(ValueError):
            compare([1], [], 0)

    def test_same_marker_cancels_within_profile(self):
        data = result("label_bounds")
        d = data.loc[data.feature == "M_minus_C"]
        for key, group in d.groupby(["scale", "reference", "suffix"]):
            self.assertEqual(len(group), 6, key)
            for col in [
                "observed_median_fold",
                "extended_median_fold_low",
                "extended_median_fold_high",
            ]:
                assert_allclose(group[col], group[col].iloc[0], rtol=1e-8)
        self.assertEqual(len(d), 48)

    def test_unadjusted_and_epithelial(self):
        d = result("label_bounds")
        d = d[(d.reference == "NC") & (d.suffix == "all") & (d.feature == "GCLC")]
        mixed = d[d.marker_denominator == "none"]
        markers = d[d.marker_denominator.str.startswith("epithelial")]
        self.assertEqual(len(mixed), 2)
        self.assertTrue(mixed.observed_strictly_below_every_reference.eq(7).all())
        self.assertTrue(mixed.extended_median_fold_high.lt(0.083).all())
        self.assertEqual(len(markers), 4)
        self.assertTrue(markers.observed_median_fold.lt(1).all())
        self.assertTrue(markers.direction_vs_median.eq("unresolved").all())
        joint = result("label_joint")
        joint = joint[
            (joint.reference == "NC")
            & (joint.suffix == "all")
            & (joint.marker_denominator == "none")
        ]
        self.assertEqual(
            joint.observed_lower_C_higher_M_than_all_references.tolist(), [6, 4]
        )
        self.assertEqual(joint.majority_for_all_additions.tolist(), [True, False])


class VariableWeights(unittest.TestCase):
    def test_optimum_inside_triangle(self):
        # Median of u, v, w, 4, 4 equals max(u,v,w), whose minimum is
        # at the center, not at any single-gene choice.
        x = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [4, 4, 4], [4, 4, 4]]
        y = [[0, 0, 0], [0, 0, 0]]
        for two, n in [(True, 2), (False, 3)]:
            z = extrema(x, y, 0, two)
            self.assertEqual(exact_extrema(x, y, 0, two), (Fraction(1, n), 1))
            self.assertAlmostEqual(z["median_log2_gap_min"], 1 / n)
            self.assertAlmostEqual(z["median_log2_gap_max"], 1)

    def test_binary_input_and_rank_changes(self):
        rng = np.random.default_rng(974)
        for test, ref in [(4, 4), (5, 3), (6, 4), (7, 6)]:
            x = rng.random((test, 3))
            y = rng.random((ref, 3))
            x[0] = x[1]
            for extra, two in product([0, 1, test - 1], [True, False]):
                d = extrema(x, y, extra, two)
                # Changing sign and reversing order interchanges lower and upper.
                g = extrema(-x[::-1], -y[::-1], extra, two)
                self.assertAlmostEqual(
                    d["median_log2_gap_min"], -g["median_log2_gap_max"]
                )
                self.assertAlmostEqual(
                    d["median_log2_gap_max"], -g["median_log2_gap_min"]
                )

    def test_bad_weights(self):
        for x, n in [([[0, 0]], 0), ([[0, 0, 1]], 1), ([[np.nan, 1, 2]], 0)]:
            with self.assertRaises(ValueError):
                extrema(x, [[0, 0, 0]], n, False)
        self.assertAlmostEqual(crossing(1, -3), 0.25)
        self.assertEqual(crossing(0, 1), 0)
        self.assertIsNone(crossing(1, 3))
        self.assertIsNone(crossing(0, 0))

    def test_fixed_within_all_weight_bounds(self):
        all_bounds = result("balance_medians")
        fixed = result("balance_fixed")
        self.assertEqual(len(all_bounds), 16)
        for row in all_bounds.itertuples():
            v = fixed[(fixed.reference == row.reference) & (fixed.suffix == row.suffix)]
            if row.denominators == "GCLC GSS":
                v = v[~v.denominator.isin(["equal three", "GCLM"])]
            lo = v.extended_median_fold_low if row.extra else v.observed_median_fold
            hi = v.extended_median_fold_high if row.extra else v.observed_median_fold
            self.assertGreaterEqual(lo.min() + 1e-7, row.median_ratio_min)
            self.assertLessEqual(hi.max() - 1e-7, row.median_ratio_max)
            if row.reference == "NC" and row.suffix == "all":
                expected = "higher" if row.denominators == "GCLC GSS" else "unresolved"
                self.assertEqual(row.direction, expected)

    def test_paired_reference(self):
        d = result("balance_means")
        rows = d[d.analysis == "GSE179640 EndoTarget paired"]
        self.assertEqual(rows["class"].tolist(), ["Stroma", "Epithelium"])
        self.assertEqual(rows.all_three_direction.tolist(), ["positive", "negative"])
        assert_allclose(rows.relative_two, [1.26424581, 0.686795028])
        mixed = d.loc[d.assay == "protein"].iloc[0]
        self.assertAlmostEqual(mixed.weight_at_tie, 0.670877654)
