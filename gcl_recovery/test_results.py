"""Check the public aggregate outputs. No local human records required."""

import json
import unittest

import pandas as pd
from numpy.testing import assert_allclose

from .io import HERE, OUT, verify_note


def result(stem):
    return pd.read_csv(
        OUT / (stem + ".tsv"), sep="\t", keep_default_na=False, na_values="NA"
    )


def meta(stem):
    return json.loads((OUT / (stem + ".json")).read_text())


class Evidence(unittest.TestCase):
    def test_analysis_log(self):
        for f in ["PLAN", "FOLLOWUP", "MIXING", "CONTEXT", "TIMED"]:
            verify_note(f)

    def test_archive_limits(self):
        q = result("archive_counts")
        self.assertEqual(q.records.tolist(), [29548, 424, 2493, 10000])
        self.assertEqual(q.GSH_lesion_stop_both_cell_terms.sum(), 0)
        self.assertEqual(q.GSH_lesion_stop.sum(), 1)
        obs = result("archive_flags")
        self.assertEqual(len(obs), 11)
        e = result("evidence")
        self.assertEqual(set(obs.record), set(e.loc[e.archive_rule_hit, "id"]))
        self.assertFalse(e.supports_target_kinetic_contrast.any())

    def test_extra_files(self):
        pins = pd.read_csv(HERE / "text_sources.tsv", sep="\t")
        self.assertEqual(pins.sha256.nunique(), 483)
        self.assertEqual(len(pins), 494)
        if (OUT / "supplement_counts.tsv").exists():
            self.assertEqual(result("supplement_counts").records.iloc[0], 483)
            self.assertTrue(set(result("supplement_flags").record) <= set(pins.key))

    def test_no_filled_in_clocks(self):
        d = result("estimability")
        self.assertEqual(len(d), 24)
        self.assertEqual(d.test.nunique(), 2)
        self.assertEqual(d.reference.nunique(), 5)
        self.assertTrue(d.status.eq("unresolved").all())
        self.assertTrue(d[["half_return_hours", "relative_rate"]].isna().all(axis=None))
        m = meta("decision")
        for k in [
            "lesion_stromal_synthesis_rate",
            "lesion_epithelial_GSH_recovery_time",
            "delay_vs_healthy_ovary",
            "fertility_preservation",
            "regrowth",
        ]:
            self.assertIsNone(m[k])
        self.assertIsNone(meta("capacity_limits")["lesion_flux_ratio"])

    def test_no_sample_columns(self):
        for path in OUT.glob("*.tsv"):
            cols = set(result(path.stem).columns)
            self.assertTrue(
                cols.isdisjoint(
                    {
                        "donor_id",
                        "patient_id",
                        "sample_id",
                        "gsm",
                        "sample",
                        "email",
                        "name",
                        "sample_code",
                    }
                ),
                path,
            )


class HumanTables(unittest.TestCase):
    def test_reported_fold(self):
        p = result("bulk_protein").set_index("gene")
        assert_allclose(p.protein_fold, 2**p.protein_log2, rtol=1e-7)
        self.assertAlmostEqual(p.loc["GCLC", "protein_fold"], 0.287721333, places=7)
        self.assertAlmostEqual(p.loc["GCLM", "protein_fold"], 1.9145779, places=7)
        self.assertLess(p.loc["GCLC", "BH_7979"], 0.001)
        self.assertLess(p.loc["GCLM", "BH_7979"], 0.05)
        self.assertGreater(p.loc["GSR", "BH_7979"], 0.05)
        self.assertEqual(meta("bulk_audit")["protein_rows"], 7979)
        self.assertEqual(meta("bulk_audit")["S8_GCL_subunits"], 0)

    def test_RNA_assignment(self):
        a = result("bulk_RNA")
        q = a[
            (a.test == "ectopic")
            & (a.reference == "control")
            & (a.feature == "M_minus_C")
        ]
        self.assertEqual(len(q), 8)
        self.assertTrue((q.omit_one_min > 0).all())
        self.assertTrue(q.fraction_larger_ties_half.eq(1).all())
        v = q[q["subset"] == "all"]
        self.assertTrue((v.assignments == 1716).all())
        self.assertTrue(
            a.loc[a.reference == "eutopic", "assignment_fraction"].isna().all()
        )
        exact = v[v.method.isin(["log2(count / median ratio)", "log2(CPM)"])]
        self.assertEqual(len(exact), 2)
        self.assertAlmostEqual(exact.change.max(), exact.change.min())

    def test_composition_warning(self):
        a = result("marker_sensitivity")
        e = a[(a.analyte == "protein") & (a.gene == "GCLC")].set_index("panel")
        self.assertGreater(e.loc["epithelial four", "relative_fold"], 1)
        self.assertLess(e.loc["epithelial extended", "relative_fold"], 1)
        q = result("staining_matched")
        m = q[
            (q.snapshot == "HPA 25.1")
            & (q.target == "GCLC")
            & (q.matching == "same staining and reliability")
        ].iloc[0]
        self.assertEqual(m.available_background, 194)
        self.assertAlmostEqual(m.background_fraction_lower * 194, 2, places=6)

    def test_stain_missing_distinct(self):
        a = result("staining")
        q = a[(a.snapshot == "HPA 25.1") & (a.gene == "GCLC")].set_index("cell")
        self.assertFalse(q.loc["ovarian follicle", "available"])
        self.assertTrue(q.loc["ovarian stroma", "available"])
        self.assertEqual(q.loc["uterine stroma", "maximum"], "Not detected")
        self.assertEqual(q.loc["uterine glands", "minimum"], "Low")

    def test_paired_results(self):
        q = result("cell_split")
        self.assertEqual(q.paired_people.to_list(), [8, 7, 4])
        assert_allclose(q.C_fold[:2], [0.979949969, 0.999813561])
        self.assertGreater(q.relative_M_over_C.iloc[1], 1)
        self.assertLess(q.relative_M_over_C.iloc[0], 1)
        self.assertTrue(((q.relative_low < 1) & (q.relative_high > 1)).all())
        s = result("paired_tissue").query("phase=='all' and feature=='M_minus_C'")
        self.assertEqual(s.pairs.tolist(), [9, 18])
        self.assertEqual(s.both_directions.tolist(), [0, 4])

    def test_pooled_weights(self):
        a = result("mixing")
        assert_allclose(
            a.composition_component + a.within_class_component, a.net_change, atol=1e-8
        )
        z = a[
            (a.reference == "Ctrl")
            & (a.metric == "mean_expression")
            & (a.gene == "GCLC")
            & (a.included == "glands and stroma")
        ].set_index("test")
        self.assertAlmostEqual(z.loc["EcP", "observed_ratio"], 0.487931843)
        self.assertAlmostEqual(
            z.loc["EcP", "fixed_reference_weights_ratio"], 0.836718921
        )
        self.assertGreater(z.loc["EcO", "fixed_reference_weights_ratio"], 1)
        b = result("pooled_split").query("test=='EcP' and reference=='Ctrl'")
        self.assertTrue(b[b.metric == "mean_expression"].lower_C_higher_M.all())
        self.assertFalse(b[b.metric == "detection"].lower_C_higher_M.any())

    def test_uterine_state(self):
        q = result("cycle_controls").set_index("feature")
        self.assertEqual(q.loc["M_minus_C", "assignments"], 1415700)
        self.assertAlmostEqual(q.loc["M_minus_C", "fold"], 5.19674551)
        z = result("uterine_series")
        g = z[z.hours.isin([9, 12])]
        self.assertTrue(g.both.eq(4).all())
        self.assertEqual(len(g), 6)
        self.assertTrue(
            (result("phase_stroma").query("term=='phase'").C_fold < 0.6).all()
        )

    def test_ovary(self):
        m = result("ovarian_coverage")
        self.assertTrue((m.both_min_profiles <= m.both_max_profiles).all())
        self.assertTrue((m.both_max_profiles <= m.profiles).all())
        d = m[m.minimum_profiles == 10].set_index("cell")
        self.assertEqual(d.loc["stroma", "both_positive_means"], 9)
        self.assertEqual(d.loc["granulosa", "both_positive_means"], 6)

    def test_figure(self):
        q = result("human_removal")
        self.assertTrue((q.pixel_sensitivity_min <= q.approximate).all())
        self.assertTrue((q.pixel_sensitivity_max >= q.approximate).all())
        assert_allclose(
            q.approximate, [105.045, 6.38, 28.635, 0.273, 0.226], atol=0.12, rtol=0.0001
        )
        self.assertAlmostEqual(q.approximate.iloc[3], 0.273, delta=0.002)
        self.assertAlmostEqual(q.approximate.iloc[4], 0.226, delta=0.002)
        m = meta("human_removal_design")
        self.assertFalse(m["reduced_GSH_specific"])
        self.assertIsNone(m["half_return_hours"])
        self.assertFalse(m["transfer_to_endometriosis"])

    def test_storage(self):
        q = result("storage_directions")
        self.assertEqual(q.iloc[-1].product_up_GSH_down, 5)
        self.assertEqual(q.iloc[-1].series, 6)
        self.assertEqual(q.iloc[-1].day, 41)

    def test_hypothetical_results_labeled(self):
        self.assertTrue(meta("artificial_metadata")["artificial"])
        q = result("artificial_indistinguishable")
        self.assertTrue(q.groupby("time").H.nunique().eq(1).all())
        self.assertGreater(q.synthesis.nunique(), 2)


if __name__ == "__main__":
    unittest.main()
