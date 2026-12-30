"""Static and synthetic checks for the optional baseline GCL evaluation."""

import itertools
import math
import unittest
from collections import Counter

import numpy as np
import pandas as pd

from .io import verify_note
from .pool_check import Comparisons, comparisons, groups, summary, uncertainty
from .pool_data import GROUP, unique
from .pool_detail import align, concordance, edges
from .pool_ranks import centered, design, train
from .reports import meta, one, rows
from .test_results import result


class Methods(unittest.TestCase):
    def test_every_unordered_pair(self):
        for c, m, y in [
            ([1, 2, 3, 4], [4, 2, 3, 1], [5, 2, 1, 1]),
            ([3, 3, 2, 1, 4], [3, 2, 4, 5, 2], [3, 5, 6, 8, 1]),
        ]:
            d = comparisons(c, m, y)
            vals = []
            for i, j in itertools.combinations(range(len(c)), 2):
                if c[j] < c[i]:
                    i, j = j, i
                if c[i] < c[j] and m[i] > m[j]:
                    vals.append(1 if y[i] < y[j] else 0.5 if y[i] == y[j] else 0)
            self.assertEqual(len(vals), d.count)
            self.assertAlmostEqual(np.mean(vals), d.fraction)

    def test_ties_and_empty(self):
        a = comparisons([1, 2], [2, 1], [1, 1])
        self.assertEqual(a.fraction, 0.5)
        b = comparisons([2, 2], [3, 0], [1, 2])
        self.assertEqual(b.count, 0)
        self.assertTrue(math.isnan(b.fraction))
        self.assertEqual(summary("example", [a, b])["lineages_used"], 1)
        self.assertEqual(comparisons([2, 1], [1, 1], [1, 2]).count, 0)

    def test_validation(self):
        with self.assertRaises(ValueError):
            comparisons([1, np.nan], [2, 1], [3, 2])
        with self.assertRaises(ValueError):
            Comparisons("x", np.array([1, 2]), np.array([1, 0]), np.array([0, 1]))
        with self.assertRaises(ValueError):
            unique(pd.DataFrame({"ModelID": ["ACH-1", "ACH-1"]}))
        with self.assertRaises(ValueError):
            unique(pd.DataFrame({"ModelID": ["ACH-1", "missing"]}))

    def test_dependence(self):
        x = [1, 5, 3, 4, 2]
        m = [3, 1, 4, 2, 5]
        a = comparisons(x, m, x)
        dist = [comparisons(x, m, y).fraction for y in itertools.permutations(x)]
        self.assertAlmostEqual(np.mean(dist), 0.5)
        self.assertAlmostEqual(np.var(dist), a.permutation_variance())
        b = comparisons(x, m, [1, 1, 2, 2, 3])
        with self.assertRaises(ValueError):
            b.permutation_variance()
        out = uncertainty([a, b], boot=50, shuffles=190)
        self.assertIsNone(out["null_sd_exact_if_distinct"])
        self.assertGreater(out["shuffle_p_two_sided"], 0)

    def test_groups_different_weights(self):
        a = comparisons([3, 2, 1], [1, 2, 3], [1, 2, 3])
        b = comparisons([2, 1], [1, 2], [2, 1])
        d = summary("q", [a, b])
        self.assertEqual(d["pair_weighted_fraction"], 0.25)
        self.assertEqual(d["equal_lineage_fraction"], 0.5)
        self.assertEqual(d["drop_one_lineage_min"], 0)
        self.assertEqual(d["drop_one_lineage_max"], 1)

    def test_gap_and_stratum(self):
        v = range(5)
        t = list(reversed(v))
        self.assertEqual(comparisons(v, t, v, min_gap=0.5).count, 6)
        self.assertEqual(comparisons(v, t, v, stratum=[1, 1, None, None, 3]).count, 1)

    def test_rank_design(self):
        np.testing.assert_allclose(centered([0, 1, 1, 3]), [-0.5, 0, 0, 0.5])
        d = pd.DataFrame(
            {
                GROUP: list("AAAAABBBBBCCCCC"),
                "GCLC": [1, 5, 2, 3, 4] * 3,
                "GCLM": [4, 1, 5, 2, 3] * 3,
                "GSH": [1, 2, 3, 5, 4] * 3,
            }
        )
        a = train(design(d, ["GCLC", "GCLM"]), "A")
        d.loc[:4, "GSH"] = [9, 6, 4, 3, 2]
        d.loc[:4, "GCLM"] = [6, 7, 3, 4, 5]
        b = train(design(d, ["GCLC", "GCLM"]), "A")
        np.testing.assert_allclose(a, b, atol=1e-12)
        self.assertEqual(len(groups(d, min_n=6)), 0)

    def test_exact_gap(self):
        z = pd.DataFrame(
            {
                "GCLC": [1, 2, 3, 4],
                "GCLM": [1, 3, 2, 4],
                "GCLC_RNA": [1, 2, 3, 4],
                "GCLM_RNA": [1, 3, 2, 4],
                "GSH": [1, 3, 2, 4],
            }
        )
        q = edges(z)
        a = align(q, "distance")
        self.assertEqual(a["opposed_pairs"], 1)
        self.assertEqual(a["both_lower_pairs"], 2)
        self.assertEqual(a["difference"], -1)
        self.assertEqual(concordance(z)["both protein directions"], 1)
        self.assertIsNone(align(q.loc[q.opposed], "distance"))


class Outputs(unittest.TestCase):
    def test_followup_notes(self):
        for stem in ["POOL_PLAN", "POOL_DETAIL", "POOL_RANKS"]:
            verify_note(stem)

    def test_coverage(self):
        d = meta("pool_coverage")
        self.assertEqual(d["matched_lines"], 370)
        self.assertEqual(d["matched_names"], 370)
        self.assertEqual(d["origins"], 363)
        self.assertEqual(d["peptide_minimum_per_plex"], {"GCLC": 6, "GCLM": 4})
        self.assertEqual(
            set(
                d["disagreement_counts_with_S2_by_duplicate_processing"][
                    "last"
                ].values()
            ),
            {0},
        )
        self.assertFalse(d["kinetic_data"])
        self.assertIsNone(d["lesion_recovery"])
        self.assertIsNone(d["ovarian_safety"])

    def test_primary_results(self):
        z = result("pool_pairs")
        d = one("pool_checks", check="protein split")
        self.assertEqual(len(z), 18)
        self.assertEqual(z.qualifying_pairs.sum(), 1990)
        self.assertEqual((z.lower.sum(), z.higher.sum(), z.equal.sum()), (1002, 988, 0))
        self.assertEqual(z.participating_lines.sum(), 352)
        v = ((z.lower + z.equal / 2) / z.qualifying_pairs).mean()
        self.assertAlmostEqual(v, 0.496422082)
        self.assertAlmostEqual(v, float(d["equal_lineage_fraction"]))
        a = meta("pool_uncertainty")
        self.assertAlmostEqual(
            a["null_sd_exact_if_distinct"], a["null_sd_simulated"], delta=0.001
        )
        self.assertAlmostEqual(a["estimate"], v)
        self.assertEqual(a["permutations"], 19999)
        self.assertEqual(
            a["shuffle_p_two_sided"], (1 + a["permutation_extreme"]) / 20000
        )

    def test_plausible_checks(self):
        z = result("pool_checks").set_index("check")
        self.assertEqual(len(z), 17)
        self.assertTrue((z.lower + z.higher + z.equal == z.pairs).all())
        self.assertAlmostEqual(
            z.loc["both proteins lower", "equal_lineage_fraction"], 0.620236353
        )
        counts = result("pool_spacing").groupby("comparison").pairs.sum()
        self.assertTrue((counts == 1990).all())
        self.assertEqual(len(result("pool_overlap")), 2)
        self.assertAlmostEqual(result("pool_agreement").equal_lineage_fraction.sum(), 1)
        d = rows("pool_random_alignment")[0]
        self.assertEqual(int(d["rna_pairs"]), 1314)
        self.assertAlmostEqual(float(d["observed_equal_lineage"]), 0.41253822)
        self.assertAlmostEqual(float(d["random_alignment_equal_lineage"]), 0.171907654)

    def test_evaluation_tables(self):
        folds = result("pool_folds")
        self.assertTrue(folds.fraction.between(0, 1).all())
        self.assertEqual(Counter(folds.model).most_common()[0][1], 136)
        z = result("pool_ranks")
        for v in z.itertuples():
            s = folds[
                (folds.setting == v.setting)
                & (folds.comparison == v.comparison)
                & (folds.model == v.model)
            ]
            self.assertEqual(s.lineage.nunique(), v.lineages)
            self.assertEqual(s.pairs.sum(), v.pairs)
            self.assertAlmostEqual(s.fraction.mean(), v.equal_lineage_fraction)
            self.assertAlmostEqual(
                np.average(s.fraction, weights=s.pairs), v.pair_weighted_fraction
            )
        self.assertAlmostEqual(
            float(
                one(
                    "pool_ranks",
                    setting="protein",
                    comparison="split protein",
                    model="fitted ranks",
                )["equal_lineage_fraction"]
            ),
            0.482896945,
        )
