"""Unit checks and separate reconstructions from published summaries, no cache."""

import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

from .cellmix import fit_ticks, validate_margins
from .context_check import audit_design, contrast
from .contrasts import CORE
from .epithelium import background, check_matrix
from .io import CONTEXT_PINS, EPITHELIAL_PINS, pin, verify_note
from .masssearch import mz
from .test_results import meta, result


class Numerical(unittest.TestCase):
    def test_maximum_possible_se(self):
        # Perfect negative correlation attains this bound for a difference.
        y = {"a": 2, "b": 1}
        s = {"a": 0.3, "b": 0.4}
        d, v = contrast(y, s, {"a": 1, "b": -1})
        self.assertEqual(d, 1)
        self.assertAlmostEqual(v, 0.7)
        with self.assertRaises(ValueError):
            contrast(y, {"a": -1}, {"a": 1})

    def test_duplicate_donors(self):
        with self.assertRaises(ValueError):
            audit_design(pd.DataFrame({"donor_id": ["a", "a"]}), None, None)

    def test_proton_changes(self):
        self.assertAlmostEqual(mz("C10H17N3O6S", 1), 308.091083, 5)
        self.assertAlmostEqual(mz("C20H32N6O12S2", -2), 305.068705, 5)
        v = mz("C2H5NO2", 1)
        self.assertAlmostEqual(mz("C2H5NO2", -1) + 2 * 1.007276466621, v)
        for formula, q in [
            ("C2H5NO2", 0),
            ("C2H5NO2", 3),
            ("NaCl", 1),
            ("H0", 1),
            ("CH3COOH", 1),
            ("C2H5NO2+", 1),
            ("", 1),
        ]:
            with self.assertRaises(ValueError):
                mz(formula, q)

    def test_trajectory_matching(self):
        toy = pd.DataFrame(
            {
                "mean": [1] * 5 + [1, 1, 1, 4],
                "prior": [1] * 5 + [1, 1.25, 1.251, 1],
                "change": [0] * 5 + [-0.5, 0, -0.25, -0.1],
            },
            index=CORE + list("abcd"),
        )
        rows = background(toy)
        self.assertEqual(rows[0]["other_genes"], 4)
        self.assertEqual(rows[1]["other_genes"], 2)
        self.assertEqual(rows[1]["ties"], 1)
        self.assertEqual(rows[1]["percent_more_negative"], 50)
        self.assertEqual(rows[2]["more_negative"], 2)
        toy.loc["a", "change"] = np.inf
        with self.assertRaises(ValueError):
            background(toy)

    def test_reciprocal_and_nonadditive(self):
        v = np.array([[0.4, 0.7, -1], [0.6, 0.3, 0.1]])
        mat = v[:, :, None] - v[:, None, :]
        check_matrix(mat, True)
        mat[0, 1, 2] += 0.1
        with self.assertRaises(ValueError):
            check_matrix(mat, False)
        mat[0, 2, 1] -= 0.1
        check_matrix(mat, False)
        with self.assertRaises(ValueError):
            check_matrix(mat, True)
        mat[0, 1, 2] = np.nan
        with self.assertRaises(ValueError):
            check_matrix(mat, False)
        mat[0, 2, 1] = np.nan
        self.assertEqual(
            check_matrix(mat, False)["all_gene_missing_unordered_entries"], 1
        )

    def test_chart_checks(self):
        assert_allclose(fit_ticks([5, 25, 45], [0, 10, 20]), [2, 5])
        with self.assertRaises(ValueError):
            fit_ticks([5, 20, 45], [0, 10, 20])
        z = np.array([[80, 40], [10, 30], [10, 30]])
        self.assertLess(validate_margins(z, [120, 40, 40]), 1e-9)
        with self.assertRaises(ValueError):
            validate_margins(z, [120, 10, 70])
        with self.assertRaises(ValueError):
            validate_margins(np.array([[50, 50], [50, 50]]), [30, 30])


class Published(unittest.TestCase):
    def test_integrity(self):
        for name in ["CONTEXT_CHECKS", "COANNOTATION", "EPITHELIAL_NOTE"]:
            verify_note(name)
        for pins, n in [(CONTEXT_PINS, 40), (EPITHELIAL_PINS, 39)]:
            self.assertEqual(len(pins["added"]), n)
            for key, v in pins["added"].items():
                self.assertEqual(pin(key), v)
            for key, sha in pins["core"].items():
                self.assertEqual(pin(key)["sha256"], sha)
        m = meta("secondary_leads")
        self.assertEqual(
            (m["unique_ids"], m["GSH_pattern"], len(m["both_patterns"])), (9536, 234, 7)
        )

    def test_stromal_uncertainty(self):
        audit = result("state_audit")
        self.assertEqual(
            audit.affected_profiles.sum() + audit.control_profiles.sum(), 21
        )
        self.assertEqual(audit.cells.sum(), 17689)
        self.assertEqual(
            audit.fine_early_secretory_affected.sum()
            + audit.fine_early_secretory_controls.sum(),
            3,
        )
        self.assertLess(audit.max_adjustment_error.max(), 1e-9)
        d = result("state_lining")
        self.assertEqual(len(d), 10)
        self.assertGreater(d.source_BH.min(), 0.47)
        assert_allclose(np.exp2(d.log2), d.fold)
        assert_allclose(np.exp2(d.log2 - 1.959963985 * d.source_se), d.low)
        for g in ["GCLC", "GCLM"]:
            part = d[d.gene.eq(g)]
            self.assertTrue(((part.low < 1) & (part.high > 1)).all())
        a = result("state_balance")
        self.assertTrue(((a.sensitivity_low < 1) & (a.sensitivity_high > 1)).all())
        for k, x in d.groupby("study"):
            z = x.set_index("gene").fold
            r = a[a.study.eq(k)].set_index("contrast").relative_fold
            self.assertAlmostEqual(r["GSR vs GSS"], z["GSR"] / z["GSS"])
            self.assertAlmostEqual(r["GCLM vs GCLC"], z["GCLM"] / z["GCLC"])

    def test_uterine_comparator_counts(self):
        d = result("state_comparators")
        self.assertEqual(len(d), 20)
        for arm, g in d.groupby("control_set"):
            self.assertEqual(set(g.cell), {"Stromal", "Epithelial"})
            self.assertTrue(g.affected_samples.eq(6).all())
            self.assertTrue(g.control_samples.eq(7 if arm == "A" else 6).all())

    def test_ion_table_coverage(self):
        m = meta("ion_audit")
        self.assertEqual(m["table_features"], 626)
        self.assertEqual(m["features_with_nonzero_clinical_signals"], 571)
        for k in (
            "GSH_concentration",
            "GSSG_concentration",
            "synthesis_rate",
            "ovarian_recovery",
            "fertility",
        ):
            self.assertIsNone(m[k])
        scan = result("ion_check")
        self.assertEqual(len(scan), 18)
        miss = scan[scan.target.isin(["GSH", "GSSG", "cystine", "cysteine"])]
        self.assertEqual(len(miss), 12)
        self.assertEqual(miss.within_10ppm.sum(), 0)
        self.assertEqual(scan.label_formula_and_10ppm.sum(), 3)
        d = result("ion_matches")
        self.assertEqual(len(d), 6)
        self.assertFalse(d.identity_verified.any())

    def test_fluid_reproduction(self):
        d = result("ion_context")
        target = d[d.target.eq("GCL product")]
        old = result("fluid_product")
        assert_allclose(target[old.columns[1:]], old.iloc[:, 1:])
        raw = d[d.scale.eq("unscaled")]
        self.assertTrue(raw.BH_over_both_modes.gt(0.99).all())
        self.assertTrue(((raw.welch_low < 1) & (raw.welch_high > 1)).all())
        pairs = result("ion_labels")
        self.assertEqual(len(pairs), 4)
        self.assertFalse(pairs.same_nonempty_accession.any())
        z = pairs.loc[pairs.rho_all.idxmax()]
        self.assertAlmostEqual(z.rho_all, 0.975853, 5)
        self.assertGreater(z.rho_all_scaled, 0.95)

    def test_three_references(self):
        d = result("epi_reference")
        earlier = result("organoid_stages")
        control = result("organoid_control")
        self.assertEqual(len(d), 20)
        assert_allclose(d.P4_ref, earlier[earlier.stage.lt(4)].relative_to_P4_fold)
        for name, g in d.groupby("gene"):
            z = g.set_index("stage")
            assert_allclose(z.P4_ref / z.P4_ref[0], z.pre_differentiation_ref)
            self.assertTrue(z.loc[[0, 2], "parallel_ref"].isna().all())
            self.assertTrue(z.loc[[0, 1, 2], "parallel_change_BH"].isna().all())
            full = control[control.gene.eq(name)].set_index("source")
            self.assertAlmostEqual(z.parallel_ref[1], full.at["3A", "fold"])
            self.assertAlmostEqual(
                z.parallel_ref[3] / z.parallel_ref[1], full.at["3C", "fold"]
            )
            self.assertAlmostEqual(z.parallel_change_BH[3], full.at["3C", "source_BH"])
        last = d[d.stage.eq(3)].set_index("gene").loc[["GCLC", "GCLM"]]
        self.assertTrue(last.P4_ref.lt(1).all() and last.parallel_ref.gt(1).all())
        assert_allclose(last.pre_differentiation_ref, [0.77226, 1.13151], atol=0.00001)

    def test_state_pair_coverage(self):
        d = result("epi_pairs")
        counts = result("epi_directions")
        drops = result("epi_leave_one_out")
        self.assertEqual(len(d), 211)
        self.assertEqual(len(drops), 120)
        for r in counts.itertuples():
            v = d[d.panel.eq(r.panel)]
            valid = (v.GCLC * v.GCLM).abs().gt(0) & v[["GCLC", "GCLM"]].abs().min(
                axis=1
            ).ge(r.minimum_absolute_difference_both_genes)
            yes = (v.GCLC * v.GCLM).lt(0)
            self.assertEqual(valid.sum(), r.eligible)
            self.assertEqual((valid & yes).sum(), r.opposed)
            self.assertEqual(r.eligible, r.same + r.opposed)
            part = drops[
                (drops.panel == r.panel)
                & (
                    drops.minimum_absolute_difference_both_genes
                    == r.minimum_absolute_difference_both_genes
                )
            ]
            for o in part.itertuples():
                select = valid & v.left.ne(o.omitted) & v.right.ne(o.omitted)
                self.assertEqual(select.sum(), o.remaining)
                self.assertEqual((select & yes).sum(), o.opposed)
        self.assertEqual(counts.opposed.tolist(), [18, 8, 6, 1, 45, 24, 16, 8])
        self.assertEqual(d[CORE].isna().all(axis=1).sum(), 2)

    def test_sample_and_stage_totals(self):
        audit = meta("epi_audit")
        self.assertLess(audit["organoid"]["max_additivity_error_unblocked"], 1e-9)
        self.assertIsNone(audit["atlas"]["max_additivity_error_unblocked"])
        info = audit["abundance"]
        self.assertEqual((info["sample_rows"], info["donor_codes"]), (18, 3))
        self.assertLess(info["maximum_bar_grouped_curves_difference_pp"], 0.01)
        self.assertLess(info["maximum_bar_facet_difference_pp"], 0.01)
        d = result("epi_composition")
        self.assertEqual(len(d), 96)
        self.assertEqual(d.state.nunique(), 16)
        self.assertTrue(d.passage_label.eq("pre_psg").equals(d["index"].eq(0)))
        self.assertEqual(
            d.groupby("state").cells_across_all_stages.first().sum(), 85628
        )
        assert_allclose(d.groupby("stage").approx_pooled_percent.sum(), 100, atol=0.08)
        self.assertTrue(
            d.approx_pooled_percent.between(
                d.approx_min_of_three_percent - 0.01,
                d.approx_max_of_three_percent + 0.01,
            ).all()
        )


if __name__ == "__main__":
    unittest.main()
