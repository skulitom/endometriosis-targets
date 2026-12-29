"""Regression checks on the release and, when fetched, independent source calculations.

No analytic functions other than io.source are used to rederive headline results.
"""

import csv
import gzip
import json
import unittest
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from .io import CACHE, OUT, SNAP, source


def read(name):
    return pd.read_csv(OUT / (name + ".tsv"), sep="\t")


class ReleaseTests(unittest.TestCase):
    def test_lesion_comparisons(self):
        x = read("tissue_scores")
        a = x[x.study == "GSE179640"].set_index("cell")
        self.assertEqual(a.loc["Stroma", "sign_three"], "positive")
        self.assertEqual(a.loc["Epithelium", "sign_three"], "negative")
        self.assertTrue(np.allclose(x.ratio_S * x.ratio_B, x.ratio_R))
        d = read("tissue_design").query("min_cells==1")
        self.assertEqual(d.paired_both_types.tolist(), [7, 7, 2, 2])
        self.assertEqual(d.EuE_other.tolist(), [0, 0, 2, 2])
        b = read("tissue_uncertainty").query("score=='B' and study=='GSE179640'")
        self.assertEqual(len(b), 2)
        self.assertTrue((b.envelope_low < 0).all() and (b.envelope_high > 0).all())

    def test_three_control_comparisons(self):
        a = read("culture_scores").set_index("score")
        self.assertEqual(a.loc["B", "higher_pairs_of_20"], 20)
        self.assertAlmostEqual(a.loc["B", "p_abs"], 1 / 126)
        self.assertAlmostEqual(a.loc["B", "holm_p_rank_two_tails"], 6 / 126)
        b = read("reference_results").set_index("score")
        self.assertTrue(b.loc["B", "probe_low"] > 0)
        self.assertAlmostEqual(b.loc["B", "p_abs"], 114 / 1415700, 12)
        self.assertGreater(b.loc["R", "p_abs"], 0.3)
        c = read("granulosa_scores").set_index("score")
        self.assertEqual(c.loc["B", "assignments"], 252)
        self.assertLess(c.loc["B", "welch_low"], 0)
        self.assertGreater(c.loc["B", "welch_high"], 0)

    def test_ovary_and_eggs(self):
        x = read("ovary_coverage").query("min_cells==10").set_index("cell")
        self.assertEqual(x.loc["stroma", "all_three_positive_means"], 9)
        self.assertEqual(x.loc["granulosa", "all_three_positive_means"], 5)
        self.assertTrue(
            (x.pooled_joint_count_lower <= x.pooled_joint_count_upper).all()
        )
        y = read("egg_coverage").query("subset=='author analysis'")
        self.assertEqual(y.all_three_same_egg.tolist(), [25, 28])
        self.assertEqual(y.n_eggs.tolist(), [26, 28])

    def test_out_of_lineage_errors(self):
        a = read("model_prediction")
        b = read("metabolite_background")
        for features in ("B", "S+R"):
            for k, name in [
                ("GSH_signal", "glutathione reduced"),
                ("GSSG_signal", "glutathione oxidized"),
            ]:
                p = a[(a.x == features) & (a.y == k)].set_index("weight")
                q = b[(b.x == features) & (b.target == name)].set_index("weight")
                self.assertEqual(len(p), 2)
                np.testing.assert_allclose(
                    p.one_minus_mse_ratio, q.one_minus_mse_ratio, atol=1e-9
                )
        self.assertTrue(
            np.allclose(a.one_minus_mse_ratio, 1 - a.mse / a.baseline_mse, atol=1e-7)
        )

    def test_model_comparison(self):
        x = read("nonlinear_check")
        y = read("model_prediction")
        a = x[
            (x.scope == "all") & (x.panel == "RNA") & (x.algorithm == "linear")
        ].rename(columns={"features": "x"})
        m = a.merge(y, on=["x", "y", "weight"], validate="one_to_one")
        self.assertEqual(len(m), 16)
        np.testing.assert_allclose(
            m.one_minus_mse_ratio_x, m.one_minus_mse_ratio_y, atol=1e-9
        )
        self.assertTrue((x.groups_improved <= x.n_lineages).all())
        self.assertGreater(
            x[(x.y == "GSH_signal") & (x.features == "S+R")].one_minus_mse_ratio.min(),
            0.10,
        )

    def test_joint_detection(self):
        x = read("detection_bounds")
        self.assertEqual(len(x), 40)
        self.assertTrue((x.min_fraction <= x.max_fraction).all())
        self.assertTrue(
            (x[x.event == "GCLC and GSS and GSR detected"].min_count == 0).all()
        )
        y = read("site_scores")
        self.assertEqual(y.paired_people.tolist(), [8, 8, 7])

    def test_no_clinical_estimates(self):
        a = json.loads((OUT / "identification.json").read_text())
        self.assertIsNone(a["human_lesion_flux_estimates"])
        self.assertIsNone(a["healthy_tissue_margin"])
        self.assertTrue(read("mathematical_ranges").artificial.all())
        b = read("tracer_pair_fractions")
        q = b[b.candidate == "both tracers"]
        self.assertEqual(len(q), 8)
        self.assertTrue(q.above_all_background.all())
        self.assertTrue((q.smaller > q.background_mean).all())

    def test_eligible_output_types(self):
        for f in OUT.glob("*.tsv"):
            with f.open(encoding="utf-8") as handle:
                data = list(csv.reader(handle, delimiter="\t"))
            self.assertGreater(len(data), 1)
            cols = data[0]
            self.assertEqual(len(cols), len(set(cols)))
            self.assertTrue(all(len(r) == len(cols) for r in data))
            self.assertFalse(
                set(cols)
                & {
                    "sample_id",
                    "patient_id",
                    "donor_id",
                    "gsm",
                    "ModelID",
                    "email",
                    "abstract",
                    "text",
                }
            )
            self.assertFalse(
                any(s.startswith(("=", "@", "+")) for row in data for s in row), f.name
            )


@unittest.skipUnless(
    all((CACHE / k).exists() for k, m in SNAP.items() if m["group"] == "main"),
    "fetch the main inputs for independent checks",
)
class FromSources(unittest.TestCase):
    def test_tissue_raw_contrasts(self):
        t = read("tissue_scores")
        for row in t.itertuples():
            suf = (
                (
                    "_DE_stromal_fibroblast_EcP_vs_EuE"
                    if row.cell == "Stroma"
                    else "_DE_epithelial_EcP_vs_EuE"
                )
                if row.study == "GSE179640"
                else "_stromal_DE_EcP_vs_EuE"
            )
            raw = (
                pd.read_csv(source(row.study + suf + ".tsv"), sep="\t")
                .set_index("symbol")
                .logFC_EcP_vs_EuE
            )
            expected = 2 ** raw["GSR"] / np.sqrt(2 ** raw["GCLC"] * 2 ** raw["GSS"])
            self.assertAlmostEqual(row.ratio_B, expected, 7)

    def test_culture_counts_and_enumeration(self):
        with gzip.open(source("GSE87809_series_matrix.txt.gz"), "rt") as fp:
            meta = {
                a[0]: a[1:]
                for a in csv.reader(fp, delimiter="\t")
                if a and a[0] in ("!Sample_geo_accession", "!Sample_title")
            }
        a = pd.read_csv(
            source("GSE87809_raw_counts_GRCh38.p13_NCBI.tsv.gz"), sep="\t", index_col=0
        )
        a = a[meta["!Sample_geo_accession"]]
        pos = np.array(
            [v.lower().startswith("endometriotic") for v in meta["!Sample_title"]]
        )
        self.assertEqual(pos.sum(), 4)
        ref = a[(a > 0).all(axis=1)]
        f = ref.div(np.exp(np.log(ref).mean(axis=1)), axis=0).median(axis=0)
        d = a.loc[[2729, 2937, 2936]].div(f, axis=1) + 1
        b = np.log2(d.loc[2936] / np.sqrt(d.loc[2729] * d.loc[2937])).to_numpy()
        self.assertGreater(min(b[pos]), max(b[~pos]))
        obs = b[pos].mean() - b[~pos].mean()
        vals = [
            b[list(i)].mean() - np.delete(b, i).mean()
            for i in combinations(range(9), 4)
        ]
        self.assertEqual(sum(abs(v) >= abs(obs) - 1e-10 for v in vals), 1)
        self.assertAlmostEqual(
            obs, read("culture_scores").set_index("score").loc["B", "log2_change"], 7
        )

    def test_control_phase_direct_cartesian_product(self):
        # Use a second extraction from the original platform table and scan metadata.
        keys = [
            ["1555330_at", "202922_at", "202923_s_at"],
            ["201415_at", "211630_s_at"],
            ["205770_at", "225609_at"],
        ]
        with source("gse51981_matrix.txt").open(encoding="utf-8") as fp:
            rows = csv.reader(fp, delimiter="\t")
            for r in rows:
                if r and r[0] == "!series_matrix_table_begin":
                    break
            ids = next(rows)[1:]
            retain = {p for group in keys for p in group}
            x = {r[0]: np.array(r[1:], float) for r in rows if r and r[0] in retain}
        g, c, r = [np.median([x[t] for t in probes], axis=0) for probes in keys]
        meta = pd.read_csv(
            source("b191_gse51981_scan_dates_20261026.csv"), index_col="gsm"
        ).loc[ids]
        meta["B"] = r - 0.5 * (g + c)
        obs = 0.0
        distributions = []
        for yr in ("2010", "2011"):
            sel = meta[(meta.group == "normal") & meta.scan_date.str.startswith(yr)]
            v = sel.B.to_numpy()
            ind = (sel.phase != "PE").to_numpy()
            w = len(v) / 27
            obs += w * (v[ind].mean() - v[~ind].mean())
            distributions.append(
                np.array(
                    [
                        w * (v[list(j)].mean() - np.delete(v, j).mean())
                        for j in combinations(range(len(v)), int(ind.sum()))
                    ]
                )
            )
        exact = np.add.outer(*distributions)
        self.assertEqual(exact.size, 1415700)
        self.assertEqual(np.sum(abs(exact) >= abs(obs) - 1e-10), 114)
        self.assertAlmostEqual(
            obs, read("reference_results").set_index("score").loc["B", "log2_change"], 7
        )

    def test_separate_effect_and_protein_correlations(self):
        a = pd.read_csv(
            source("defense_liability_model_coordinates.csv"), index_col="ModelID"
        )
        a = a.dropna(subset=["OncotreeLineage", "GCLC", "GCLM", "GSS", "GSR"])
        costs = 0.5 * (a.GCLC_effect + a.GSS_effect) - a.GSR_effect
        b = a.GSR - 0.5 * (a.GCLC + a.GSS)

        def coeff(x, y):
            return np.corrcoef(rankdata(x), rankdata(y))[0, 1]

        self.assertEqual(len(a), 1140)
        self.assertAlmostEqual(
            coeff(b, costs),
            read("model_correlations")
            .query("x=='B' & y=='DB' & subset=='observed fitness'")
            .spearman.item(),
            7,
        )
        p = pd.read_csv(
            source("gygi.csv"),
            usecols=["Unnamed: 0", "P48506", "P48637", "P00390"],
            index_col=0,
        )
        q = p.loc[p.index.intersection(costs.index)]
        self.assertEqual(len(q), 308)
        pb = q.P00390 - 0.5 * (q.P48506 + q.P48637)
        self.assertAlmostEqual(
            coeff(pb, costs[q.index]),
            read("protein_correlations").query("x=='P_B' & y=='DB'").spearman.item(),
            7,
        )
