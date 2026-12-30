"""Bounded search of frozen public registration fields. No live status claims."""

import argparse
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from xml.etree import ElementTree

import pandas as pd

from .io import (
    HERE,
    REGISTRY_PINS,
    fetch,
    report,
    require,
    source,
    table,
    verify_note,
)
from .screen import clean

DISEASE = re.compile(r"endometriosis|endometrioses|endometriotic|endometrioma")
DIRECT = re.compile(
    r"glutathion|\b(?:g-?sh|gs-?sg|gcl[cm]?|gss|gsr|gpx-?[0-9]?|grx)\b|glutaredoxin|(?:glutamate|glutamyl)[ -]*(?:l[ -]*)?cysteine|γ[ -]?glu[ -]?cys"
)
STRESS = re.compile(
    r"oxidati|oxidant|redox|ferropt|iron overload|thiol|\bros\b|lipid perox|free radical|reactive oxygen|superoxide dismutase|\b(?:sod|tac|mda)\b|malondialdehyde"
)
EXTRA = re.compile(
    r"\biron\b|astax|follicular fluid|granulosa|stromal cell|epithelial cell|cystein|reperfusion|endometriotic cells|\bnac\b|metabolom|oxidi[sz]|fluid biomarkers|thioredox|cumulus|organoid|endometrial cells|lipid oxid|ferritin|post.?withdraw|washout"
)
TIMING = re.compile(
    r"after (?:the )?(?:intervention|treatment|removal|cessation|discontinuation|last dose)|following (?:the )?(?:intervention|treatment|removal|cessation|discontinuation|last dose)|wash[ -]?out|withdrawal|after stopping|post[ -]?(?:intervention|treatment)|recover|repleni"
)
# A post-hoc check for alternative terminology and the broader recurrence question.
FOLLOW = re.compile(
    r"\bcell|cells?\b|granulos|epitheli|stroma|organoid|oxid|glut|gcl|g[- .]?sh|sulph|sulf|cystein|thiol|iron |oxygen|free radic|metabolom|\blipid|recur|relaps|redox|ferro|\bwash"
    r"|(?:after|following) (?:the )?(?:end|last|withdraw|cessat|discontinu|stop|complet|final)|post[ -]?cessation|antioxid|anti-oxid|gssg|γ[- ]glu"
)
NCT = re.compile(r"NCT\d{8}")


def flatten(x):
    """Values only. Field names and missing values contribute no search tokens."""
    if x is None:
        return ""
    if isinstance(x, dict):
        x = x.values()
    if isinstance(x, str):
        return x
    if isinstance(x, (bool, float, int)):
        return ""
    return " ".join(flatten(v) for v in x)


def text(*values):
    return clean(flatten(values)).strip()


def sections(d, names, labels=None):
    return [
        v
        for s in d["sections"]
        if s["title"] in names
        for k, v in s["rows"]
        if labels is None or k in labels
    ]


def fields(row):
    """Map selected registry fields. Unmatched text can still flag the full record."""
    source_name = row["registry"]
    d = row["raw"]
    result = None
    if source_name == "ClinicalTrials.gov":
        p = d["protocolSection"]
        require(
            p["identificationModule"]["nctId"] == row["registry_id"],
            "ClinicalTrials.gov registration mismatch",
        )
        summary = p.get("descriptionModule")
        criteria = p.get("eligibilityModule", {}).get("eligibilityCriteria")
        outcomes = p.get("outcomesModule")
        result = d.get("resultsSection", {}).get("outcomeMeasuresModule")
    elif source_name == "IRCT":
        summary = sections(
            d,
            ["Protocol summary"],
            [
                "Study aim",
                "Main outcome variables",
                "Settings and conduct",
                "Summary",
                "Design",
            ],
        )
        criteria = sections(
            d,
            ["General information", "Protocol summary"],
            [
                "Inclusion/Exclusion criteria",
                "Participants/Inclusion and exclusion criteria",
            ],
        )
        outcomes = sections(d, ["Primary outcomes", "Secondary outcomes"])
    elif source_name == "ISRCTN":
        summary = sections(d, ["Summary", "Study"])
        criteria = sections(d, ["Participants"], ["Inclusion", "Exclusion"])
        outcomes = sections(d, ["Outcomes"])
    elif source_name == "EudraCT":

        def get(codes):
            return [v for _, k, _, v in d["fields"] if k in codes]

        summary = get(["E.2.1", "E.2.2"])
        criteria = get(["E.3", "E.4"])
        outcomes = get(["E.5.1", "E.5.1.1", "E.5.2", "E.5.2.1"])
    elif source_name == "CTIS":
        z = d["details"]["authorizedApplication"]["authorizedPartI"]["trialDetails"][
            "trialInformation"
        ]
        summary = z.get("trialObjective")
        criteria = z.get("eligibilityCriteria")
        outcomes = z.get("endPoint")
    else:
        require(source_name == "PACTR", "Unknown registry")
        summary = None
        criteria = d["criteria"]
        outcomes = [d["primary_outcome"], d["secondary_outcome"]]
        result = d["main"].get("results_outcome_measures")
    return {
        "records": text(row),
        "title_or_condition": text(row["title"], row["conditions"]),
        "eligibility": text(criteria),
        "summary": text(summary),
        "outcomes": text(outcomes),
        "results": text(result),
    }


def describe(row):
    f = fields(row)
    result = {"source": row["registry"], "id": row["registry_id"]}
    for k, s in f.items():
        result[k + "_present"] = bool(s)
        for name, pattern in [
            ("lesion", DISEASE),
            ("GSH", DIRECT),
            ("redox", STRESS),
            ("time", TIMING),
        ]:
            result[k + "_" + name] = bool(pattern.search(s))
    result["eligibility_without_name"] = (
        result["eligibility_lesion"] and not result["title_or_condition_lesion"]
    )
    result["named_and_outcome_redox"] = (
        result["title_or_condition_lesion"] and result["outcomes_redox"]
    )
    result["named_and_outcome_GSH"] = (
        result["title_or_condition_lesion"] and result["outcomes_GSH"]
    )
    result["named_and_record_GSH"] = (
        result["title_or_condition_lesion"] and result["records_GSH"]
    )
    result["any_lesion_and_record_GSH"] = (
        result["records_lesion"] and result["records_GSH"]
    )
    result["selected"] = result["records_GSH"] or (
        result["title_or_condition_lesion"] and result["records_redox"]
    )
    return result


@cache
def fertility():
    rows = json.loads(source("reg_fertility.json").read_text())
    counts = Counter(x["registry"] for x in rows)
    require(
        counts
        == {
            "ClinicalTrials.gov": 1049,
            "IRCT": 612,
            "CTIS": 61,
            "ISRCTN": 9,
            "EudraCT": 112,
        },
        "Changed registry coverage",
    )
    require(
        len({r["registry_id"] for r in rows}) == len(rows)
        and all("2026-12-23" <= r["retrieved_at"][:10] <= "2026-12-30" for r in rows),
        "Review retrieval window",
    )
    return rows


def africa():
    output = []
    for s in source("reg_pactr.jsonl").read_text().splitlines():
        d = json.loads(s)
        m = d["main"]
        require(
            m["reg_name"] == "PACTR" and re.fullmatch(r"PACTR[0-9]+", m["trial_id"]),
            "Older registration id",
        )
        output.append(
            {
                "registry": "PACTR",
                "registry_id": m["trial_id"],
                "title": [m["public_title"], m["scientific_title"]],
                "conditions": m["hc_freetext"],
                "raw": d,
            }
        )
    require(
        len(output) == 1567 and len({r["registry_id"] for r in output}) == 1567,
        "Older registry coverage",
    )
    return output


def title_rows():
    d = json.loads(source("reg_titles.json").read_text())
    trials = d["trials"]
    require(
        len(trials) == len({z["nct_id"] for z in trials}) == 6198
        and d["generated_at"].startswith("2026-12-20"),
        "Trial title inventory",
    )
    known = {r["registry_id"] for r in fertility()}
    rows = []
    for v in trials:
        t = clean(v["brief_title"])
        word = bool(DISEASE.search(t))
        domain = "endometriosis" in v["matched_domains"]
        direct = bool(DIRECT.search(t))
        stress = bool(STRESS.search(t))
        other = bool(EXTRA.search(t))
        rows.append(
            {
                "id": v["nct_id"],
                "title_lesion": word,
                "domain": domain,
                "title_GSH": direct,
                "title_redox": stress,
                "title_extra": other,
                "matches_fertility_id": v["nct_id"] in known,
                "results_flag": v["has_results"],
                "selected": direct or ((domain or word) and (other or stress)),
            }
        )
    return pd.DataFrame(rows)


def measures(row):
    """Keep text and timing distinct. Only for the two identified registry sources."""
    d = row["raw"]
    if row["registry"] == "IRCT":
        results = []
        for kind in ["Primary outcomes", "Secondary outcomes"]:
            desc = sections(d, [kind], ["Description"])
            times = sections(d, [kind], ["Timepoint"])
            results.extend(
                (kind.split()[0].lower(), clean(label).strip(), clean(when).strip())
                for label, when in zip(desc, times, strict=True)
            )
        return results
    require(
        row["registry"] == "ClinicalTrials.gov", "Unexpected source for measure overlap"
    )
    return [
        (
            k.removesuffix("Outcomes"),
            clean(measure.get("measure", "")).strip(),
            clean(measure.get("timeFrame", "")).strip(),
        )
        for k, v in d["protocolSection"].get("outcomesModule", {}).items()
        if k in ["primaryOutcomes", "secondaryOutcomes"]
        for measure in v
    ]


def overlap():
    """One descriptive overlap check. A matching set of labels cannot identify a trial."""
    m = {
        row["registry_id"]: measures(row)
        for row in fertility()
        if row["registry"] in ("IRCT", "ClinicalTrials.gov")
    }
    a, b = "IRCT20210619051619N1", "NCT05460858"
    left, right = m[a], m[b]
    f = {u["registry_id"]: u for u in fertility()}
    expected = f[b]["raw"]["protocolSection"]["designModule"]["enrollmentInfo"]
    target = sections(f[a]["raw"], ["General information"], ["Sample size"])
    require(
        target == ["Target sample size: 140"]
        and expected == {"count": 140, "type": "ESTIMATED"}
        and a not in str(f[b])
        and b not in str(f[a]),
        "Check target sizes and explicit links",
    )
    require(
        "during 6 weeks"
        in text(f[b]["raw"]["protocolSection"]["armsInterventionsModule"]),
        "Check exposure wording",
    )

    def common(i, j):
        return len({k[1] for k in i if k[1]} & {k[1] for k in j if k[1]})

    require(
        len(left) == len(right) == common(left, right) == 9, "Recheck possible overlap"
    )
    sets = {k: tuple(sorted(v[1] for v in z if v[1])) for k, z in m.items()}
    ct = Counter(z for k, z in sets.items() if k.startswith("NCT") and len(set(z)) >= 2)
    ir = Counter(
        z for k, z in sets.items() if k.startswith("IRCT") and len(set(z)) >= 2
    )
    return {
        "registrations": [a, b],
        "target_size_in_each": 140,
        "shared_outcome_names": common(left, right),
        "shared_name_and_role": len({v[:2] for v in left} & {v[:2] for v in right}),
        "shared_name_role_time": len(set(left) & set(right)),
        "all_cross_registry_pairs_with_identical_sorted_outcome_names_min_two_distinct": sum(
            ct[s] * ir[s] for s in ir
        ),
        "normalized_text": "lowercase, normalized spacing, dashes and Unicode compatibility",
        "verified_same_trial": False,
        "interpretation": "Overlap possible. Keep the records separate and do not assume independent evidence.",
    }


def posted_case():
    """Read the sole direct match in the ClinicalTrials.gov results outcome fields."""
    x = next(t for t in fertility() if t["registry_id"] == "NCT02606500")["raw"]
    n = x["protocolSection"]["designModule"]["enrollmentInfo"]
    results = x["resultsSection"]
    starts = results["participantFlowModule"]["periods"][0]["milestones"][0]
    outcomes = results["outcomeMeasuresModule"]["outcomeMeasures"]
    [v] = [z for z in outcomes if DIRECT.search(text(z))]
    pop = clean(v["populationDescription"])
    require(
        n == {"count": 70, "type": "ACTUAL"}
        and starts["type"] == "STARTED"
        and [int(r["numSubjects"]) for r in starts["achievements"]] == [35, 35]
        and len(outcomes) == 6
        and v["type"] == "SECONDARY"
        and v["reportingStatus"] == "POSTED"
        and "cumulus cells surrounding mature oocytes" in pop
        and "qpcr" in pop
        and "53 cc samples" in pop
        and "56 cc samples" in pop
        and v["paramType"] == "MEAN"
        and v["dispersionType"] == "Standard Deviation"
        and v["unitOfMeasure"] == "Arbitrary units (Relative expression)"
        and v["denoms"][0]["units"] == "Participants",
        "Review units and sample count ambiguity",
    )
    [marker] = [
        u for u in v["classes"] if u["title"] == "Glutathione peroxidase (GPX3)"
    ]
    [category] = marker["categories"]

    def by_group(items):
        return {z["groupId"]: z for z in items}

    counts = by_group(v["denoms"][0]["counts"])
    values = by_group(category["measurements"])
    output = []
    for group, code, tag in zip(
        v["groups"], ["OG000", "OG001"], ["obese", "normal weighing"], strict=True
    ):
        require(
            group["id"] == code and "35 " + tag in group["description"],
            "Review study groups",
        )
        output.append(
            {
                "id": "NCT02606500",
                "reported_group": group["title"],
                "enrollment_in_group": 35,
                "samples_in_description": int(counts[code]["value"]),
                "source_denominator_label": v["denoms"][0]["units"],
                "material": "cumulus cells",
                "gene": "GPX3",
                "unit": "relative expression, arbitrary units",
                "mean": float(values[code]["value"]),
                "sd": float(values[code]["spread"]),
            }
        )
    require(
        [(t["samples_in_description"], t["mean"], t["sd"]) for t in output]
        == [(53, 0.66, 1.31), (56, 0.33, 0.25)],
        "Check the posted aggregate",
    )
    return output


def check_examples():
    r = {t["registry_id"]: t for t in fertility()}
    ov = fields(r["IRCT20191226045899N1"])
    require(
        "gclm, gclc" in ov["summary"]
        and "granulosa cells" in ov["summary"]
        and "polycystic" in ov["title_or_condition"]
        and not DIRECT.search(ov["outcomes"]),
        "GCL source check",
    )
    blood = r["NCT04160611"]["raw"]
    h = fields(r["NCT04160611"])["outcomes"]
    require(
        "whole blood" in h
        and "total glutathione" in h
        and "2 hours after the procedure" in h
        and "3 hours post-surgery" in h
        and not blood["hasResults"],
        "Recheck blood and fluid protocol",
    )
    ex = fields(r["NCT05393011"])
    require(
        "exclusion criteria" in ex["eligibility"]
        and "endometriosis" in ex["eligibility"].split("exclusion criteria")[-1]
        and "glutathione peroxidase" in ex["outcomes"],
        "Review eligibility",
    )
    q = fields(r["IRCT20170923036334N7"])
    require(
        "absence of endometriosis" in q["eligibility"]
        and "glutathione peroxidase" in q["outcomes"],
        "Review PCOS comparison",
    )
    third = fields(r["IRCT20210207050279N1"])
    require(
        "no endometriosis" in third["eligibility"] and "gpx" in third["records"],
        "Review third context",
    )
    for identifier, n in [("NCT04173169", 10), ("NCT04039204", 4)]:
        z = r[identifier]["raw"]["resultsSection"]["outcomeMeasuresModule"][
            "outcomeMeasures"
        ]
        require(
            len(z) == n and "live birth" in text(z) and not DIRECT.search(text(z)),
            "Check clinical outcome modules",
        )
    return overlap()


def single_records():
    """Check the standalone files by accession and keyword without adding trial counts."""
    matched = []
    hits = Counter()
    for k, d in REGISTRY_PINS.items():
        if not k.startswith("reg_A"):
            continue
        identifier = NCT.search(d["url"].upper())[0]
        body = source(k).read_text()
        require(identifier in body, "ID missing from standalone file")
        hits[identifier] += 1
        if DIRECT.search(clean(body)):
            matched.append(identifier)
            require(
                identifier == "NCT05628766"
                and k.endswith(".xml")
                and "<!DOCTYPE" not in body.upper()
                and "<!ENTITY" not in body.upper(),
                "Inspect study XML",
            )
            root = ElementTree.fromstring(body)
            texts = [
                " ".join(v.itertext())
                for name in ["primary_outcome", "secondary_outcome"]
                for v in root.findall(name)
            ]
            require(
                "thiol" in text(texts)
                and not DIRECT.search(text(texts))
                and root.findtext("id_info/nct_id") == identifier,
                "Thiol outcome check",
            )
    require(
        len(hits) == 52 and hits.total() == 57 and matched == ["NCT05628766"],
        "Check NCT archive counts",
    )
    return {
        "pinned_paths": hits.total(),
        "distinct_NCT_numbers": len(hits),
        "direct_text_hits": matched,
        "hits_matching_target_outcome": 0,
    }


def counts(frame):
    counts = frame.drop(columns="id").groupby("source", sort=False).sum().astype(int)
    counts.insert(0, "registrations", frame.groupby("source").size())
    return counts.reset_index()


def named_checks(names):
    """Look at wider cell, assay, recurrence and treatment timing terms."""
    terms = {
        t["registry_id"]: fields(t)["outcomes"]
        for t in fertility()
        if t["registry_id"] in set(names.id)
    }
    selected = {k for k, v in terms.items() if FOLLOW.search(v)}
    t = pd.read_csv(HERE / "registry_timing.tsv", sep="\t", keep_default_na=False)
    require(set(t.id) == selected and t.id.is_unique, "Check supplementary timing hits")
    for k, words in {
        "NCT04481321": ["recurrences", "imaging", "10 years"],
        "IRCT20261023071526N1": ["granulosa cells", "dr5", "after completion"],
        "IRCT20251221068398N2": [
            "6 months and 12 months after the last injection",
            "safety",
        ],
        "IRCT20091012002576N26": [
            "endometrial thickness",
            "5days after ending intervention",
            "ultrasound",
        ],
    }.items():
        require(all(x in terms[k] for x in words), "Verify other follow-up measures")
    names["additional_terms"] = names.id.isin(selected)
    return t.merge(
        names[["id", "source", "source_link"]], on="id", validate="one_to_one"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    dl = p.parse_args().fetch
    for note in ["REGISTRY_NOTE", "REGISTRY_SCOPE"]:
        verify_note(note)
    with ThreadPoolExecutor(max_workers=4) as ex:
        list(ex.map(fetch if dl else source, REGISTRY_PINS))
    q = pd.read_csv(HERE / "registry_queries.tsv", sep="\t")
    require(
        not q.duplicated(["batch", "row"]).any() and (q.returned <= q.limit).all(),
        "Review search log",
    )
    data = fertility() + africa()
    frame = pd.DataFrame([describe(z) for z in data])
    require(frame.id.is_unique and len(frame) == 3410, "Recheck source coverage")
    first = frame[frame.source != "PACTR"]
    review = pd.read_csv(HERE / "registry_review.tsv", sep="\t", keep_default_na=False)
    selected = frame.loc[frame.selected]
    require(
        len(selected) == len(review)
        and set(selected.id) == set(review.id)
        and review.reading.str.len().ge(20).all(),
        "Review every candidate",
    )
    chosen = [
        "id",
        "source",
        "title_or_condition_lesion",
        "eligibility_lesion",
        "records_GSH",
        "summary_GSH",
        "outcomes_GSH",
        "results_GSH",
        "outcomes_redox",
        "outcomes_time",
    ]
    joined = selected[chosen].merge(review, on="id", validate="one_to_one")
    links = {r["registry_id"]: r["source_url"] for r in fertility()}
    require(
        all(
            re.fullmatch(
                r"https://(?:clinicaltrials.gov/study/NCT[0-9]{8}|en.irct.ir/trial/[0-9]+)",
                links[i],
            )
            for i in joined.id
            if i in links
        ),
        "Review registry link",
    )
    joined["source_link"] = [
        links.get(i, "https://pactr.samrc.ac.za/") for i in joined.id
    ]
    titles = title_rows()
    require(
        titles.id.str.fullmatch(NCT).all()
        and titles["results_flag"].isin([False, True]).all(),
        "Title record fields",
    )
    domain = titles.domain
    words = titles.title_lesion
    same = titles.matches_fertility_id
    sample = first[first.title_or_condition_lesion]
    names = sample[
        [
            "source",
            "id",
            "outcomes_present",
            "outcomes_GSH",
            "outcomes_redox",
            "outcomes_time",
        ]
    ].copy()
    names["posted_NCT_outcome_text"] = [
        bool(p) if origin == "ClinicalTrials.gov" else None
        for p, origin in zip(sample.results_present, sample.source, strict=True)
    ]
    names["source_link"] = names.id.map(links)
    require(names.source_link.str.startswith("https://").all(), "Check source links")
    tinfo = pd.read_csv(
        HERE / "registry_title_review.tsv", sep="\t", keep_default_na=False
    )
    require(
        len(tinfo) == titles.selected.sum()
        and set(tinfo.id) == set(titles.loc[titles.selected, "id"]),
        "Review title leads",
    )
    leaders = titles[titles.selected].merge(tinfo, on="id", validate="one_to_one")
    leaders["source_link"] = "https://clinicaltrials.gov/study/" + leaders.id
    measures = [r["raw"] for r in fertility() if r["registry"] == "ClinicalTrials.gov"]
    audit = {
        "searches": len(q),
        "at_limit": int(q.returned.eq(q.limit).sum()),
        "fertility_records": len(first),
        "fertility_counts": first.drop(columns=["id", "source"])
        .sum()
        .astype(int)
        .to_dict(),
        "clinicaltrials_gov_has_results": sum(bool(v["hasResults"]) for v in measures),
        "clinicaltrials_gov_outcome_module": sum(
            "outcomeMeasuresModule" in v.get("resultsSection", {}) for v in measures
        ),
        "fertility_named_denominator": len(sample),
        "fertility_named_outcome_text": int(sample.outcomes_present.sum()),
        "possible_overlap": check_examples(),
        "title_check": {
            "rows": len(titles),
            "domain": int(domain.sum()),
            "specific_title": int(words.sum()),
            "union": int((words | domain).sum()),
            "in_fertility": int(same.sum()),
            "same_ID_and_domain": int((domain & same).sum()),
            "same_ID_and_title": int((words & same).sum()),
            "selected": int(titles.selected.sum()),
            "selected_has_results_flag": int(
                (titles.selected & titles.results_flag).sum()
            ),
        },
        "standalone_files": single_records(),
        "compatible_kinetic_comparisons_verified": 0,
        "limits": "Archived registration fields and available results only. Protocol timing can be ambiguous. Missing terms cannot exclude measurements or different versions.",
    }
    table("registry_coverage", counts(frame))
    table("registry_candidates", joined)
    table("registry_titles", leaders)
    table("registry_timing", named_checks(names))
    table("registry_named", names)
    table("registry_cumulus", posted_case())
    report("registry_audit", audit)
    print("Checked", len(first), "fertility registrations and complementary snapshots.")


if __name__ == "__main__":
    main()
