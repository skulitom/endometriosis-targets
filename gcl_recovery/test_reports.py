"""Offline checks of both reader formats against the aggregate files."""

import json
import re
import unittest
from urllib.parse import urlsplit

from pypdf import PdfReader

from .reports import HOME, ROOT, make_data, render


class ReadingCopies(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = make_data()
        cls.html = (ROOT / "gcl-recovery.html").read_text(encoding="utf8")
        cls.pdf = PdfReader(ROOT / "gcl-recovery.pdf")
        cls.text = [" ".join(p.extract_text().split()) for p in cls.pdf.pages]

    def test_offline_data(self):
        self.assertEqual(render(), self.html)
        payload = self.html.split('<script type="application/json" id="data">', 1)[
            1
        ].split("</script>", 1)[0]
        self.assertEqual(json.loads(payload), self.data)
        self.assertNotIn("<", payload)
        self.assertNotRegex(
            self.html, r"<(?:script|img|iframe|link)\b[^>]*\b(?:src|href)="
        )
        self.assertIn("connect-src 'none'", self.html)
        self.assertEqual(len(self.data["evidence"]), 43)

    def test_cardinality_and_clock(self):
        self.assertEqual(len(self.data["studies"]), 9)
        self.assertEqual(len(self.data["organoid"]), 5)
        self.assertEqual(self.data["clocks"][0]["example"], "reference")
        self.assertEqual(
            self.data["clocks"][1]["example"], "lower supply, equal turnover"
        )
        for r in self.data["organoid"].values():
            self.assertIsNone(r["parallel"][1])
            self.assertAlmostEqual(
                r["parallel"][0] * r["change"], r["parallel"][2], places=6
            )
        self.assertIn("Unavailable", self.text[1])
        self.assertIn("ARTIFICIAL EXAMPLE", self.text[8])
        self.assertIn("Mathematical example only", self.html)

    def test_page_links(self):
        self.assertEqual(len(self.text), 9)
        self.assertEqual(len(self.pdf.outline), 9)
        for i, p in enumerate(self.pdf.pages):
            self.assertIn("No independent human review", self.text[i])
            links = [a.get_object()["/A"]["/URI"] for a in p["/Annots"]]
            self.assertIn(HOME + "README.md", links)
            self.assertGreaterEqual(len(links), 5)
            for url in links:
                u = urlsplit(url)
                self.assertEqual(u.scheme, "https")
                if url.startswith(HOME):
                    self.assertTrue(
                        (ROOT / url[len(HOME) :].split("#")[0]).is_file(), url
                    )
        for key in re.findall(r'href="#([^"]+)"', self.html):
            self.assertIn(f'id="{key}"', self.html)

    def test_estimates_in_pdf(self):
        t = self.text
        study = self.data["studies"]
        for g in ["GCLC", "GCLM"]:
            v = study["protein"]["rows"][0][g]
            self.assertIn(f"{v:.3f}×", t[0])
            for row in study["donors"]["rows"]:
                self.assertIn(f"{row[g]:.3f}×", t[2])
        for z in self.data["organoid"].values():
            for v in [*z["stage"][1:], z["early"][2], z["parallel"][2], z["change"]]:
                self.assertIn(f"{v:.3f}×", t[1])
        for z in self.data["mixing"].values():
            for k in ["observed_ratio", "fixed_reference_weights_ratio"]:
                self.assertIn(f"{z['GCLC'][k]:.3f}×", t[2])
        for z in self.data["fluid"]:
            self.assertIn(f"{z['geometric_ratio']:.3f}×", t[4])
            self.assertIn(f"{z['welch_low']:.3f}–{z['welch_high']:.3f}", t[4])

    def test_new_reference_and_external_line_checks(self):
        for item in self.data["organoid"].values():
            for a, b in zip(item["early"], item["stage"], strict=True):
                self.assertAlmostEqual(a / item["early"][0], b)
        states = self.data["states"]
        self.assertEqual(len(states), 16)
        self.assertTrue(all(len(stage) == 6 for stage in states.values()))
        for number, places in [(0, 0), (1, 1)]:
            value = states["ciliated"][number]["approx_pooled_percent"]
            self.assertIn(f"{value:.{places}f}%", self.text[5])
        for k in self.data["pool"]["rows"]:
            self.assertIn(f"{k['equal_lineage_fraction']:.1%}", self.text[5])
            self.assertIn(f"{k['pairs']:,.0f}", self.text[5])
        self.assertIn("48.3%", self.text[5])
        self.assertIn("39.6% to 59.7%", self.text[5])
        self.assertIn("626", self.text[4])
        for r in self.data["studies"]["lining"]["rows"]:
            self.assertIn(f"{r['GCLC']:.3f}×", self.text[5])

    def test_donor_data_and_pdf(self):
        data = self.data["donors"]
        self.assertEqual(len(data["sites"]), 2)
        self.assertEqual(len(data["refs"]), 3)
        self.assertEqual(len(data["genes"]), 5)
        self.assertIn("same seven people", self.text[3])
        for site, refs in data["sites"].items():
            for ref, genes in refs.items():
                self.assertEqual(set(genes), set(data["genes"]))
                for gene, classes in genes.items():
                    for c, r in classes.items():
                        self.assertAlmostEqual(
                            r["mean_ratio"],
                            r["detection_ratio"] * r["per_detection_ratio"],
                        )
                        a, b = r["test_count"]
                        q, z = r["reference_count"]
                        self.assertAlmostEqual(a * z / (b * q), r["detection_ratio"])
                        if site == "EcP" and gene == "GCLC":
                            self.assertIn(data["refs"][ref], self.text[3])
                            for key in [
                                "detection_ratio",
                                "per_detection_ratio",
                                "mean_ratio",
                            ]:
                                self.assertIn(f"{r[key]:.3f}×", self.text[3])
                        if site == "EcO" and c == "Epithelial":
                            self.assertEqual(b, 30)
        self.assertIn("30.6 percentage points", self.text[3])
        self.assertIn("43.3 points", self.text[3])
        self.assertIn("neither pattern was directly observed", self.html.lower())

    def test_followup_in_both_copies(self):
        entries = self.data["archives"]
        self.assertEqual(len(entries), 358)
        self.assertEqual(sum(r["ledger"] for r in entries), 21)
        self.assertTrue(all(urlsplit(r["link"]).scheme == "https" for r in entries))
        self.assertTrue(
            {"12860343", "GSE247695", "19895372", "31439975"}
            <= {r["id"] for r in entries}
        )
        screen = self.data["profiles"]
        self.assertEqual(len(screen["comparisons"]), 4)
        self.assertIn("four hypothetical profiles", self.text[6])
        for key, group in screen["comparisons"].items():
            self.assertEqual(set(group["values"]), {"Stromal", "Epithelial"})
            for r in group["values"].values():
                for k in ["relative_two", "relative_three"]:
                    self.assertLessEqual(r["three_min"], r[k])
                    self.assertGreaterEqual(r["three_max"], r[k])
                    if key != "paired":
                        self.assertEqual(r["uncertainty"], {})
                        continue
                    lo, hi = r["uncertainty"][k]
                    self.assertLess(lo, min(1, r[k]))
                    self.assertGreater(hi, max(1, r[k]))
                    if k == "relative_two":
                        self.assertIn(f"{lo:.3f}–{hi:.3f}", self.text[6])
                        self.assertIn(f"{r[k]:.3f}×", self.text[6])
        for scale, rows in screen["bounds"].items():
            self.assertEqual(len(rows), 3)
            for r in rows:
                lo, hi = r["extended_median_fold_low"], r["extended_median_fold_high"]
                self.assertIn(f"{lo:.3f}–{hi:.3f}", self.text[6])
                if scale == "primary":
                    self.assertIn(f"{r['observed_median_fold']:.3f}×", self.text[6])

    def test_registry_readers(self):
        d = self.data["registry"]
        page = self.text[7]
        self.assertIn(f"{d['coverage']:,} fertility registrations", page)
        self.assertIn(f"{d['title_check']['specific_title']} titles", page)
        self.assertIn(
            f"Just {d['title_check']['same_ID_and_title']} of these IDs", page
        )
        self.assertEqual(d["direct"], 0)
        self.assertEqual(d["three_mentions"], 3)
        self.assertIn("109 samples", page)
        self.assertIn("70 people", page)
        self.assertIn("GCLC and GCLM", page)
        self.assertIn("GPX3", page)
        self.assertEqual(len(d["leads"]), 47)
        self.assertEqual(len({v["id"] for v in d["leads"]}), 47)
        self.assertEqual(sum(t["source"] == "PACTR" for t in d["leads"]), 5)
        self.assertTrue(all(urlsplit(v["link"]).scheme == "https" for v in d["leads"]))
        self.assertTrue(any("DR5" in v["observation"] for v in d["leads"]))
        self.assertIn("Registry leads · 47", self.html)

    def test_fluids_and_tissues_remain_distinct(self):
        self.assertIn("follicular fluid", self.text[4])
        self.assertIn("25 of 26", self.text[4])
        self.assertIn("28 of 28", self.text[4])
        self.assertIn("hypothesis", self.text[8])
        self.assertIn("no safe treatment or cure", self.text[8])
        self.assertIn("ferroptotic stress", self.text[1])
        self.assertIn("could not verify the original workbook", self.text[0])
