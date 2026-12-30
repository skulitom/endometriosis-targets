"""Registry checks using toy fields and the public output tables."""

import unittest
from urllib.parse import urlsplit

import pandas as pd

from .io import HERE, REGISTRY_PINS, pin, verify_note
from .registry import DIRECT, describe, flatten, measures, text
from .test_results import meta, result


def example(protocol, posted=None):
    identifier = "NCT99999999"
    row = {
        "registry": "ClinicalTrials.gov",
        "registry_id": identifier,
        "title": "IVF",
        "conditions": ["infertility"],
        "raw": {
            "protocolSection": {
                "identificationModule": {"nctId": identifier},
                **protocol,
            }
        },
    }
    if posted is not None:
        row["raw"]["resultsSection"] = {"outcomeMeasuresModule": posted}
    return row


class RegistryParsing(unittest.TestCase):
    def test_values_and_spelling(self):
        self.assertEqual(flatten({"glutathione": False, "gclm": None}).strip(), "")
        for v in ["GCLM", "GCLC", "GSSG", "GPX3", "glutathion", "γ–Glu–Cys"]:
            self.assertIsNotNone(DIRECT.search(text([v])))
        self.assertIsNone(DIRECT.search(text("GH", "S", "TAC", "ROS")))

    def test_eligibility_is_not_a_condition_measurement(self):
        seen = describe(
            example(
                {
                    "eligibilityModule": {
                        "eligibilityCriteria": "Excludes endometriosis"
                    },
                    "outcomesModule": {
                        "primaryOutcomes": [{"measure": "Glutathione peroxidase"}]
                    },
                }
            )
        )
        self.assertTrue(seen["eligibility_without_name"])
        self.assertTrue(seen["any_lesion_and_record_GSH"])
        self.assertFalse(seen["named_and_outcome_GSH"])
        self.assertFalse(seen["results_present"])

    def test_summary_is_not_the_posted_measurement(self):
        proto = {"descriptionModule": {"briefSummary": "Measure GCLM and GCLC"}}
        first = describe(example(proto, {"title": "Number of live births"}))
        self.assertTrue(first["summary_GSH"])
        self.assertTrue(first["results_present"])
        self.assertFalse(first["results_GSH"] or first["outcomes_GSH"])
        self.assertTrue(describe(example(proto, {"marker": "GPX3"}))["results_GSH"])

    def test_codes_and_timing(self):
        a = example(
            {
                "outcomesModule": {
                    "secondaryOutcomes": [{"measure": "GSH", "timeFrame": "At 6 weeks"}]
                }
            }
        )
        self.assertEqual(measures(a), [("secondary", "gsh", "at 6 weeks")])
        a["registry_id"] = "NCT00000000"
        with self.assertRaises(ValueError):
            describe(a)
        b = {
            "registry": "IRCT",
            "raw": {
                "sections": [
                    {"title": "Primary outcomes", "rows": [["Description", "GSH"]]}
                ]
            },
        }
        with self.assertRaises(ValueError):
            measures(b)
        b["raw"]["sections"][0]["rows"].append(["Timepoint", "  At  6 Weeks "])
        self.assertEqual(measures(b), [("primary", "gsh", "at 6 weeks")])

    def test_timing_alone_is_insufficient(self):
        a = example(
            {
                "outcomesModule": {
                    "primaryOutcomes": [
                        {
                            "measure": "Superoxide dismutase",
                            "timeFrame": "6 weeks after intervention",
                        }
                    ]
                }
            }
        )
        a["conditions"] = ["Endometrioma"]
        z = describe(a)
        self.assertTrue(z["named_and_outcome_redox"] and z["outcomes_time"])
        self.assertFalse(z["outcomes_GSH"] or z["results_present"])


class RegistryOutputs(unittest.TestCase):
    def test_source_checks(self):
        verify_note("REGISTRY_NOTE")
        verify_note("REGISTRY_SCOPE")
        self.assertEqual(len(REGISTRY_PINS), 60)
        self.assertEqual(len({pin(k)["url"] for k in REGISTRY_PINS}), 60)
        records = meta("registry_audit")
        self.assertEqual(records["standalone_files"]["distinct_NCT_numbers"], 52)
        queries = pd.read_csv(HERE / "registry_queries.tsv", sep="\t")
        self.assertEqual(records["searches"], len(queries))
        self.assertEqual(
            records["at_limit"], int(queries["returned"].eq(queries["limit"]).sum())
        )

    def test_coverage_crosscheck(self):
        counts = result("registry_coverage")
        audit = meta("registry_audit")
        main = counts[counts.source != "PACTR"]
        self.assertEqual(main.registrations.sum(), 1843)
        self.assertEqual(counts.registrations.sum(), 3410)
        for key, n in audit["fertility_counts"].items():
            self.assertEqual(int(main[key].sum()), n)
        self.assertEqual(main.records_GSH.sum(), 19)
        self.assertEqual(main.outcomes_GSH.sum(), 12)
        self.assertEqual(main.named_and_record_GSH.sum(), 0)
        self.assertEqual(main.any_lesion_and_record_GSH.sum(), 3)
        self.assertEqual(main.results_GSH.sum(), 1)
        self.assertEqual(audit["compatible_kinetic_comparisons_verified"], 0)

    def test_exclusions_and_results(self):
        v = result("registry_candidates")
        self.assertEqual(len(v), 30)
        self.assertTrue(v.id.is_unique)
        self.assertEqual(
            set(v.loc[v.eligibility_lesion & v.records_GSH, "id"]),
            {"IRCT20170923036334N7", "IRCT20210207050279N1", "NCT05393011"},
        )
        self.assertEqual(v.loc[v.results_GSH, "id"].tolist(), ["NCT02606500"])
        self.assertEqual(
            set(v.loc[v.outcomes_redox & v.title_or_condition_lesion, "id"]),
            {"NCT05460858", "IRCT20210619051619N1", "IRCT20261023071526N1"},
        )

    def test_name_set(self):
        a = result("registry_named")
        self.assertTrue(a.id.is_unique and a.outcomes_present.all())
        self.assertEqual(len(a), 66)
        self.assertEqual(a.outcomes_redox.sum(), 3)
        self.assertFalse(a.outcomes_GSH.any())
        self.assertTrue(
            a.posted_NCT_outcome_text.isna().equals(a.source.ne("ClinicalTrials.gov"))
        )
        self.assertEqual(
            set(a.loc[a.posted_NCT_outcome_text.eq(True), "id"]),
            {"NCT04039204", "NCT04173169"},
        )
        for file in ["registry_named", "registry_candidates", "registry_titles"]:
            for url in result(file).source_link:
                self.assertEqual(urlsplit(url).scheme, "https")

    def test_broader_timing_terms(self):
        names = result("registry_named")
        leads = result("registry_timing")
        self.assertEqual(set(names.loc[names.additional_terms, "id"]), set(leads.id))
        self.assertEqual(len(leads), 11)
        self.assertTrue(set(names.loc[names.outcomes_redox, "id"]).issubset(leads.id))
        self.assertTrue(
            {"NCT04481321", "IRCT20251221068398N2", "IRCT20091012002576N26"}
            <= set(leads.id)
        )

    def test_participants_and_cumulus_samples(self):
        v = result("registry_cumulus")
        self.assertEqual(v.samples_in_description.tolist(), [53, 56])
        self.assertEqual(v.enrollment_in_group.tolist(), [35, 35])
        self.assertEqual(v.gene.tolist(), ["GPX3", "GPX3"])
        self.assertEqual(v["mean"].tolist(), [0.66, 0.33])
        self.assertEqual(v.sd.tolist(), [1.31, 0.25])
        self.assertTrue((v.samples_in_description > v.enrollment_in_group).all())

    def test_title_coverage_and_overlap(self):
        v = result("registry_titles")
        self.assertEqual(v.loc[v.matches_fertility_id, "id"].tolist(), ["NCT05460858"])
        self.assertEqual(v.loc[v.title_GSH, "id"].tolist(), ["NCT04672447"])
        self.assertFalse(v.results_flag.any())
        d = meta("registry_audit")
        a = d["title_check"]
        self.assertEqual(
            (a["rows"], a["specific_title"], a["same_ID_and_title"]), (6198, 775, 25)
        )
        self.assertEqual(a["selected"], len(v))
        m = d["possible_overlap"]
        self.assertEqual(
            (m["shared_outcome_names"], m["shared_name_role_time"]), (9, 6)
        )
        self.assertFalse(m["verified_same_trial"])
