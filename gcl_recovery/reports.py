"""Build the standalone reader from the public aggregate tables. Standard library only."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parent
REVISION = "1bb2738d51740f89db586aeba9fff4a4b42681da"
HOME = (
    "https://github.com/skulitom/endometriosis-targets/blob/"
    + REVISION
    + "/gcl_recovery/"
)
DOI = "https://doi.org/"
HORMONE = DOI + "10.1016/j.stem.2026.04.005"
ARTICLE = DOI + "10.1016/j.freeradbiomed.2017.04.362"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
FLUID = "https://www.ebi.ac.uk/metabolights/MTBLS8621"
PROTEIN = "https://github.com/rinaden/endometriosis-ECM/blob/61ce0d632f7356fb8aa43ec9b72b8f9dbc28d4ee/results/protein/EC_vs_NC_DEPs.csv"
GENES = {
    "GCLC": "Catalytic subunit",
    "GCLM": "Modifier subunit",
    "GSS": "Second synthesis step",
    "GSR": "Recycling",
    "GPX4": "Lipid peroxide defense",
}


def rows(name, **filters):
    with (ROOT / "results" / f"{name}.tsv").open(encoding="utf8", newline="") as f:
        return [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if all(r[k] == str(v) for k, v in filters.items())
        ]


def one(name, **filters):
    [record] = rows(name, **filters)
    return record


def numeric(row, *keys):
    z = {k: float(row[k]) for k in keys}
    if not all(math.isfinite(v) for v in z.values()):
        raise ValueError("Invalid report input")
    return z


def meta(name):
    return json.loads((ROOT / "results" / (name + ".json")).read_text())


def donor_data():
    """RNA ratios, denominators and bounds for each compartment."""
    if meta("donor_audit")["kinetic_inference"]:
        raise ValueError("Revisit RNA interpretation")
    refs = {
        "Ctrl": "Control uterine lining",
        "EuE": "Affected uterine lining",
        "EcPA": "Adjacent peritoneum",
    }
    values = {}
    for site in ["EcP", "EcO"]:
        values[site] = {}
        for ref in refs:
            values[site][ref] = {}
            for g in GENES:
                keep = {}
                for r in rows("donor_site", test=site, reference=ref, gene=g):
                    point = numeric(
                        r, "mean_ratio", "detection_ratio", "per_detection_ratio"
                    )
                    if not math.isclose(
                        point["mean_ratio"],
                        point["detection_ratio"] * point["per_detection_ratio"],
                        rel_tol=1e-7,
                    ):
                        raise ValueError("Inconsistent signal")
                    for k in ["test", "reference"]:
                        n = int(r[k + "_cells"])
                        count = n * float(r[k + "_detected_fraction"])
                        if not 0 < count <= n or abs(count - round(count)) > 0.0001:
                            raise ValueError("Inconsistent detection")
                        point[k + "_count"] = [round(count), n]
                    keep[r["class"]] = point
                if list(keep) != ["Stromal", "Epithelial"]:
                    raise ValueError("Unexpected RNA groups")
                values[site][ref][g] = keep
    paired = rows(
        "donor_pair_directions",
        lesion="EcP",
        reference="EuE",
        minimum_cells=1,
        gene="GCLC",
    )
    if len(paired) != 2 or not all(
        r["all_strictly_higher_possible"] == r["all_strictly_lower_possible"] == "True"
        and r["lesion_codes"] == r["reference_codes"] == "7"
        for r in paired
    ):
        raise ValueError("Reassess paired inference")
    limits = {}
    for r in rows(
        "donor_bounds",
        lesion="EcP",
        reference="Ctrl",
        minimum_cells=1,
        gene="GCLC",
        measure="detection",
    ):
        limits[r["class"]] = numeric(r, "difference_low", "difference_high")
    return {"sites": values, "refs": refs, "genes": GENES, "limits": limits}


def profile_data():
    """Keep paired and pooled estimates separate throughout the reader."""
    with (ROOT.parent / "glutathione/results/tissue_uncertainty.tsv").open(
        encoding="utf-8", newline=""
    ) as f:
        earlier = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["study"] == "GSE179640" and r["score"] in ("B", "B_with_GCLM")
        ]
    if len(earlier) != 4:
        raise ValueError("Check the earlier paired range")
    analyses = {}
    for key, title, test, ref in [
        ("paired", "Paired · own uterine lining", "EcP", "EuE"),
        ("control", "Pooled · control uterine lining", "EcP", "Ctrl"),
        ("affected", "Pooled · affected uterine lining", "EcP", "EuE"),
        ("adjacent", "Pooled · adjacent tissue", "EcP", "EcPA"),
    ]:
        paired = key == "paired"
        name = "GSE179640 EndoTarget paired" if paired else "GSE179640 pooled"
        data = {}
        for cell in ["Stromal", "Epithelial"]:
            label = (
                {"Stromal": "Stroma", "Epithelial": "Epithelium"}[cell]
                if paired
                else cell
            )
            selected = one(
                "balance_means",
                analysis=name,
                test=test,
                reference=ref,
                **{"class": label},
            )
            record = numeric(
                selected, "relative_two", "relative_three", "three_min", "three_max"
            )
            record["uncertainty"] = {}
            if paired:
                for measure, kind in [
                    ("relative_two", "B"),
                    ("relative_three", "B_with_GCLM"),
                ]:
                    [r] = [
                        v for v in earlier if v["cell"] == label and v["score"] == kind
                    ]
                    if not math.isclose(
                        record[measure], 2 ** float(r["log2_change"]), rel_tol=1e-7
                    ):
                        raise ValueError("Old and new estimates disagree")
                    record["uncertainty"][measure] = [
                        2 ** float(r[k]) for k in ("envelope_low", "envelope_high")
                    ]
            data[cell] = record
        analyses[key] = {"title": title, "values": data}
    limits = {}
    for name, scale in [
        ("primary", "log2(count / median ratio + 1)"),
        ("cpm", "log2(CPM + 0.5)"),
    ]:
        items = []
        for desc, panel in [
            ("GCLC", "none"),
            ("Per 4 markers", "epithelial four"),
            ("Per 8 markers", "epithelial extended"),
        ]:
            q = one(
                "label_bounds",
                reference="NC",
                suffix="all",
                scale=scale,
                marker_denominator=panel,
                feature="GCLC",
            )
            if (
                q["observed_test"],
                q["observed_reference"],
                q["hypothetical_extra"],
            ) != ("7", "6", "4"):
                raise ValueError("Recheck tissue groups")
            items.append(
                {
                    "name": desc,
                    **numeric(
                        q,
                        "observed_median_fold",
                        "extended_median_fold_low",
                        "extended_median_fold_high",
                    ),
                }
            )
        limits[name] = items
    return {"comparisons": analyses, "bounds": limits}


def extra_records():
    """The follow-up archive screen is a separate list with overlap."""
    listings = []
    for key in ["search_reviewed", "search_omissions"]:
        for r in rows(key):
            if urlsplit(r["link"]).scheme != "https":
                raise ValueError("Invalid archive source link")
            item = {
                "id": r["record"],
                "link": r["link"],
                "source": r["archive"],
                "setting": r.get("setting") or r["topic"],
                "kind": r.get("category") or "cell and redox terms",
                "observation": r.get("reading") or r["comment"],
                "ledger": r["in_main_ledger"] == "True",
            }
            listings.append(item)
    if len(listings) != 358 or sum(r["ledger"] for r in listings) != 21:
        raise ValueError("Check coverage of the additional terms")
    return listings


def registry_data():
    """One reading per registry identifier. Registration and participant counts differ."""
    d = meta("registry_audit")
    totals = d["fertility_counts"]
    if (
        d["fertility_records"],
        d["fertility_named_denominator"],
        totals["named_and_outcome_redox"],
        totals["named_and_outcome_GSH"],
    ) != (1843, 66, 3, 0):
        raise ValueError("Review the registry summary")
    by_id = {}
    for name, heading in [
        ("registry_candidates", "Outcome and eligibility review"),
        ("registry_timing", "Other follow-up measures"),
        ("registry_titles", "Title lead"),
    ]:
        for r in rows(name):
            key = r["id"]
            link = r["source_link"]
            if urlsplit(link).scheme != "https":
                raise ValueError("Review registry link")
            if key in by_id:
                if link != by_id[key]["link"]:
                    raise ValueError("Inconsistent registry location")
                if name == "registry_timing" and key == "IRCT20261023071526N1":
                    by_id[key]["observation"] += " " + r["reading"]
                continue
            by_id[key] = {
                "id": key,
                "link": link,
                "source": r.get("source", "ClinicalTrials.gov"),
                "setting": r.get("category", heading),
                "kind": heading
                if r.get("category")
                else ("Protocol text" if "timing" in name else "Assays unconfirmed"),
                "observation": r["reading"],
            }
    if len(by_id) != 47:
        raise ValueError("Reconcile registration identifiers")
    important = [
        "IRCT20191226045899N1",
        "NCT02606500",
        "NCT05460858",
        "NCT04160611",
        "IRCT20261023071526N1",
        "NCT04481321",
    ]
    records = [by_id.pop(k) for k in important] + list(by_id.values())
    return {
        "leads": records,
        "coverage": d["fertility_records"],
        "named": d["fertility_named_denominator"],
        "redox": totals["named_and_outcome_redox"],
        "direct": totals["named_and_outcome_GSH"],
        "three_mentions": totals["any_lesion_and_record_GSH"],
        "title_check": d["title_check"],
        "cumulus": [
            numeric(v, "enrollment_in_group", "samples_in_description", "mean", "sd")
            for v in rows("registry_cumulus")
        ],
    }


def make_data():
    if meta("decision")["verified_joint_kinetic_comparisons_in_screen"] != 0:
        raise ValueError("Reassess the entire narrative")
    organoids = {}
    for gene, description in GENES.items():
        stages = [
            float(one("organoid_stages", gene=gene, stage=k)["relative_to_P4_fold"])
            for k in [1, 2, 3]
        ]
        controlled = {
            k: one("organoid_control", gene=gene, source=k)
            for k in ["3A", "3C", "derived"]
        }
        signal, change, final = [float(controlled[k]["fold"]) for k in controlled]
        if (
            not math.isclose(signal * change, final, rel_tol=1e-7)
            or controlled["derived"]["source_BH"] != "NA"
        ):
            raise ValueError("Check organoid sources")
        earlier = [
            float(one("epi_reference", gene=gene, stage=k)["pre_differentiation_ref"])
            for k in [1, 2, 3]
        ]
        if not all(
            math.isclose(x / earlier[0], y, rel_tol=1e-7)
            for x, y in zip(earlier, stages, strict=True)
        ):
            raise ValueError("Check earlier stage")
        organoids[gene] = {
            "early": earlier,
            "name": description,
            "stage": stages,
            "parallel": [signal, None, final],
            "change": change,
            "q": float(controlled["3C"]["source_BH"]),
        }

    studies = {}

    def save(key, title, source, description, note, entries):
        studies[key] = {
            "title": title,
            "link": HOME + "results/" + source + ".tsv",
            "description": description,
            "note": note,
            "rows": entries,
        }

    def both(label, n, c, m, bands=None):
        return {
            "label": label,
            "n": n,
            "GCLC": float(c),
            "GCLM": float(m),
            "bands": bands,
        }

    def paired(tag, cell, label):
        a, b = [
            one("cell_subunits", study=tag, lineage=cell, gene=g)
            for g in ["GCLC", "GCLM"]
        ]
        return both(
            label,
            a["paired_people"] + " pairs"
            if tag == "GSE179640"
            else "12 vs 9, 4 paired",
            a["fold"],
            b["fold"],
            [[float(d[k]) for k in ["low_fold", "high_fold"]] for d in [a, b]],
        )

    save(
        "donors",
        "Matched peritoneal cells",
        "cell_subunits",
        "GSE179640 · Peritoneal lesion RNA relative to the same person’s uterine lining. Seven people contributed to both cell groups.",
        "Every range includes 1. These conservative ranges use the published model statistics. The uterine samples came from people with endometriosis.",
        [
            paired("GSE179640", "stromal_fibroblast", "Stromal cells"),
            paired("GSE179640", "epithelial", "Gland epithelium"),
        ],
    )
    save(
        "protein",
        "Whole-tissue protein",
        "bulk_protein",
        "Table S4 · Lesion tissue relative to control uterine lining in the study linked to GSE212787.",
        "A secondary transcription of a group comparison. Lesions had less GCLC and more GCLM on average. The original workbook and individual intensities remain unverified. No separate cell values are available.",
        [
            both(
                "Mixed tissue",
                "Group estimates",
                *(
                    one("bulk_protein", gene=g)["protein_fold"]
                    for g in ["GCLC", "GCLM"]
                ),
            )
        ],
    )
    a, b = [
        one("RNA_references", method="log2(normalized + 1)", subset="all", feature=g)
        for g in ["GCLC", "GCLM"]
    ]
    save(
        "RNA",
        "Whole-tissue RNA",
        "RNA_references",
        "GSE212787 · Seven lesion, seven affected lining and six control lining profiles. Each comparison uses its own denominator.",
        "Most of the modifier difference is already visible in affected uterine lining. Pairing is unverified. These RNA and whole-tissue protein results share a study context.",
        [
            both(title, n, a[key + "_fold"], b[key + "_fold"])
            for key, title, n in [
                ("EC_vs_NC", "Lesion / control", "7 vs 6 profiles"),
                ("EU_vs_NC", "Affected / control lining", "7 vs 6 profiles"),
                ("EC_vs_EU", "Lesion / affected lining", "7 vs 7 profiles"),
            ]
        ],
    )
    for key, site, label in [
        ("peritoneal", "EcP", "Peritoneal"),
        ("ovarian", "EcO", "Ovarian"),
    ]:
        a = []
        for cell, display in [
            ("Stromal", "Stromal cells"),
            ("Epithelial", "Gland epithelium"),
        ]:
            r = one(
                "pooled_split",
                test=site,
                reference="Ctrl",
                metric="mean_expression",
                cell=cell,
            )
            a.append(
                both(
                    display,
                    f"{int(r['test_cells']):,} vs {int(r['reference_cells']):,} cells",
                    r["C_ratio"],
                    r["M_ratio"],
                )
            )
        save(
            key,
            label + " cells vs pooled controls",
            "pooled_split",
            "GSE179640 · "
            + label
            + " lesion RNA relative to unrelated uterine controls, weighted by captured cells.",
            (
                "Only 30 ovarian lesion epithelial cells were captured. "
                if site == "EcO"
                else "For GCLC, the fraction of cells with a detectable signal was higher in both classes. "
            )
            + "Cells are clustered within people. Donor contributions cannot be reconstructed from these means.",
            a,
        )
    save(
        "mixed",
        "Second stromal study",
        "cell_subunits",
        "GSE213216 · Peritoneal lesion stroma vs uterine stroma. Only four people supplied both sites.",
        "Of nine uterine profiles, seven were from affected people and two were labeled non-ENDO. Both estimates are below 1. There is no corresponding epithelial contrast here.",
        [paired("GSE213216", "stromal_fibroblast", "Stromal cells")],
    )
    r = [
        one(
            "primary_cultures",
            study="GSE87809",
            scale="log2(median ratio normalized + 1)",
            feature=g,
        )
        for g in ["GCLC", "GCLM"]
    ]
    save(
        "culture",
        "Ovarian lesion stromal cultures",
        "primary_cultures",
        "GSE87809 · Cultured ovarian lesion stroma vs uterine stromal cultures from separate people.",
        "The distributions overlap. Tissue site, disease and culture history could all contribute. This comparison lacks epithelial cells.",
        [
            both(
                "Ovarian lesion stroma",
                "4 vs 5 profiles",
                *(v["relative_fold"] for v in r),
            )
        ],
    )
    save(
        "phase",
        "Menstrual phase in controls",
        "cycle_controls",
        "GSE51981 · Secretory relative to proliferative endometrium in people without reported pelvic pathology, accounting for scan year.",
        "Lower GCLC and higher GCLM can occur without known endometriosis. Different people supplied the two phases. This analysis cannot adjust the phase of donors in another study.",
        [
            both(
                "Secretory / proliferative",
                "10 vs 17 profiles",
                *(one("cycle_controls", feature=g)["fold"] for g in ["GCLC", "GCLM"]),
            )
        ],
    )
    stromal = []
    for tag, n in [
        ("E-MTAB-14039", "5 vs 3 profiles"),
        ("GSE214411", "6 vs 7 profiles"),
    ]:
        entry = [one("state_lining", study=tag, gene=g) for g in ["GCLC", "GCLM"]]
        stromal.append(
            both(
                tag,
                n,
                *(z["fold"] for z in entry),
                [[float(z[k]) for k in ["low", "high"]] for z in entry],
            )
        )
    save(
        "lining",
        "Early decidualized stroma",
        "state_lining",
        "Uterine lining in endometriosis relative to study controls. Early decidualized is a cell-state label. The studies have no withdrawal clock.",
        "All four pointwise 95% Wald intervals include 1. The donor models include broad cycle group. The two cohorts use different sample definitions and are shown separately.",
        stromal,
    )

    comp = {}
    for site in ["EcP", "EcO"]:
        comp[site] = {}
        for gene in ["GCLC", "GCLM"]:
            r = one(
                "mixing",
                test=site,
                reference="Ctrl",
                gene=gene,
                metric="mean_expression",
                included="glands and stroma",
            )
            group = numeric(
                r,
                "observed_ratio",
                "fixed_reference_weights_ratio",
                "fixed_test_weights_ratio",
            )
            for cls in ["Stromal", "Epithelial"]:
                v = one(
                    "pooled_cells",
                    test=site,
                    reference="Ctrl",
                    gene=gene,
                    metric="mean_expression",
                    cell=cls,
                )
                group[cls] = numeric(
                    v, "reference_cells", "test_cells", "reference_value", "test_value"
                )
            comp[site][gene] = group
    evidence = rows("evidence")
    if len(evidence) != 43 or any(
        urlsplit(r["link"]).scheme != "https"
        or r["supports_target_kinetic_contrast"] != "False"
        for r in evidence
    ):
        raise ValueError("Review conclusions and links")
    fluid = [
        numeric(
            v,
            "geometric_ratio",
            "welch_low",
            "welch_high",
            "arithmetic_ratio",
            "median_ratio",
        )
        for v in rows("fluid_product")
    ]
    pools = []
    for label, key in [
        ("GCLC lower, GCLM higher", "protein split"),
        ("GCLC lower, any GCLM", "lower GCLC irrespective of GCLM"),
        ("Both proteins lower", "both proteins lower"),
    ]:
        v = one("pool_checks", check=key)
        pools.append(
            {
                "name": label,
                **numeric(
                    v,
                    "pairs",
                    "lines_in_pairs",
                    "lower",
                    "equal_lineage_fraction",
                    "pair_weighted_fraction",
                ),
            }
        )
    pool_meta = meta("pool_uncertainty")
    states = {}
    for r in rows("epi_composition"):
        states.setdefault(r["state"], []).append(
            {
                "stage": r["stage"],
                **numeric(
                    r,
                    "approx_pooled_percent",
                    "approx_min_of_three_percent",
                    "approx_max_of_three_percent",
                ),
            }
        )
    return {
        "states": states,
        "donors": donor_data(),
        "profiles": profile_data(),
        "archives": extra_records(),
        "registry": registry_data(),
        "pool": {
            "matched": meta("pool_coverage")["matched_lines"],
            "groups": int(one("pool_checks", check="protein split")["lineages_used"]),
            "rows": pools,
            "range": [pool_meta["bootstrap_025"], pool_meta["bootstrap_975"]],
            "model": numeric(
                one(
                    "pool_ranks",
                    setting="protein",
                    comparison="split protein",
                    model="fitted ranks",
                ),
                "equal_lineage_fraction",
                "pair_weighted_fraction",
            ),
        },
        "organoid": organoids,
        "studies": studies,
        "mixing": comp,
        "fluid": fluid,
        "evidence": evidence,
        "clocks": rows("artificial_clocks"),
        "checks": meta("fluid_check"),
    }


def render():
    data = make_data()
    text = (ROOT / "reader.html.in").read_text(encoding="utf-8")
    payload = json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    repl = {
        "REPORT_DATA": payload.replace("<", r"\u003c").replace("&", r"\u0026"),
        "REPORT_STYLE": (ROOT / "reader.css").read_text(encoding="utf-8"),
        "REPORT_SCRIPT": (ROOT / "reader.js").read_text(encoding="utf-8"),
        "REPORT_BASE": HOME,
        "HORMONE_DOI": HORMONE,
        "FLUID_LINK": FLUID,
        "CELLS_DOI": ARTICLE,
        "BULK_SOURCE": PROTEIN,
    }
    for k, v in repl.items():
        if "{{" + k + "}}" not in text:
            raise ValueError(k)
        text = text.replace("{{" + k + "}}", v)
    if "{{" in text:
        raise ValueError("Missing text replacement")
    return text


def main():
    text = render()
    out = ROOT / "gcl-recovery.html"
    out.write_text(text, encoding="utf8")
    print("Wrote", out.name, out.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
