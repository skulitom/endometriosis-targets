"""Generate the offline HTML companion directly from aggregate results. Standard library only."""

import csv
import json
import math
import sys
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parent
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
PUB = "https://pubmed.ncbi.nlm.nih.gov/"
HOME = "https://github.com/skulitom/endometriosis-targets/tree/main/glutathione"
CORE = ["GCLC", "GSS", "GSR", "GCLM"]


def read(name, **terms):
    with (ROOT / "results" / (name + ".tsv")).open(encoding="utf-8") as handle:
        return [
            r
            for r in csv.DictReader(handle, delimiter="\t")
            if all(r[k] == str(v) for k, v in terms.items())
        ]


def one(name, **terms):
    [row] = read(name, **terms)
    return row


def numbers(row, keys):
    return {k: float(row[k]) for k in keys}


def panel(name, sample, row):
    values = numbers(row, CORE)
    delta = values["GSR"] - 0.5 * (values["GCLC"] + values["GSS"])
    if not math.isclose(delta, float(row["B"]), abs_tol=1e-7):
        raise ValueError("Unexpected summary")
    return {"name": name, "n": sample, **values}


def make_data():
    sets = []

    def group(title, study, description, warning, rows, metric="RNA"):
        sets.append(
            {
                "title": title,
                "study": study,
                "description": description,
                "warning": warning,
                "rows": rows,
                "metric": metric,
            }
        )

    paired = read("tissue_scores", study="GSE179640")
    group(
        "Paired peritoneal lesions",
        "GSE179640",
        "Peritoneal lesion compared with the same person’s uterine lining. All participants had endometriosis.",
        "Seven people contributed to both estimates. The uncertainty ranges include no change in each group. The two estimates cannot reveal how often both changed in one person.",
        [
            panel(k, f"{r['n_paired']} pairs", r)
            for k, r in zip(["Stroma", "Gland epithelium"], paired, strict=True)
        ],
    )
    group(
        "Ovarian stromal cultures",
        "GSE87809",
        "Ovarian lesion stromal cultures compared with uterine stromal cultures from different control donors.",
        "All four lesion cultures exceeded all five control cultures for the main ratio. Disease, tissue site and culture conditions could all contribute. The study includes no gland cells.",
        [
            panel(
                "Stroma",
                "4 vs 5 people",
                one("culture_scales", scale="median_ratios_plus_one"),
            )
        ],
    )
    group(
        "Uterine controls by cycle phase",
        "GSE51981",
        "Secretory compared with proliferative phase in uterine biopsies without reported endometriosis or other pelvic pathology.",
        "The main ratio rose mostly because production RNA fell. Scan year was accounted for and seven previously used arrays were excluded. Different people supplied the two groups.",
        [
            panel(
                "Whole lining",
                "10 vs 17 samples",
                one("reference_sensitivity", method="primary"),
            )
        ],
    )
    group(
        "Ovarian support cells",
        "GSE192636",
        "Granulosa cells in ovarian endometriosis compared with granulosa cells in tubal-factor infertility.",
        "These support cells came from infertility care. The comparison is imprecise. It cannot establish how an unaffected ovary would respond.",
        [
            panel(
                "Granulosa",
                "5 vs 5 people",
                one("granulosa_scales", method="median ratios"),
            )
        ],
    )
    group(
        "Second stromal study",
        "GSE213216",
        "Peritoneal lesion stroma compared with a mixed uterine reference. Seven uterine profiles were labeled ENDO and two non-ENDO.",
        "Four of 17 people provided both samples. GCLC and GSS estimates passed the source’s gene-level correction. No equivalent gland result was available.",
        [panel("Stroma", "12 vs 9 profiles", one("tissue_scores", study="GSE213216"))],
    )
    for title, test, ref, metric, what in [
        (
            "Pooled cells vs control lining",
            "EcP",
            "Ctrl",
            "mean_expression",
            "Peritoneal lesion vs control lining",
        ),
        (
            "Detection vs control lining",
            "EcP",
            "Ctrl",
            "detection_fraction",
            "Peritoneal lesion vs control lining",
        ),
        (
            "Pooled cells vs affected lining",
            "EcP",
            "EuE",
            "mean_expression",
            "Peritoneal lesion vs affected lining",
        ),
        (
            "Ovarian lesion vs control lining",
            "EcO",
            "Ctrl",
            "mean_expression",
            "Ovarian lesion vs control lining",
        ),
    ]:
        rows = []
        for cell, lab in [("Stroma", "Stroma"), ("Epithelium", "Gland epithelium")]:
            row = one(
                "pooled_scores",
                test=test,
                reference=ref,
                cell=cell,
                metric=metric,
                offset=0,
            )
            ns = f"{int(row['n_test_cells']):,} vs {int(row['n_ref_cells']):,} cells"
            rows.append(panel(lab, ns, row))
        kind = (
            "pooled cell means"
            if metric == "mean_expression"
            else "fractions of cells with detectable RNA"
        )
        group(
            title,
            "GSE179640",
            f"{what}, using {kind} in a separate processing.",
            (
                "Only 30 ovarian lesion epithelial cells were available. "
                if test == "EcO"
                else ""
            )
            + "The analysis overlaps the paired study. People with more captured cells count more here. The number of cells is not the number of independent people.",
            rows,
            "RNA" if metric == "mean_expression" else "detection",
        )
    group(
        "Other cells at the same sites",
        "GSE179640",
        "Peritoneal lesion compared with affected uterine lining within the same people, looking at additional cell groups.",
        "These are cells at diseased sites. None of the 12 individual gene estimates passed the source’s gene-level correction.",
        [
            panel(name, f"{row['paired_people']} pairs", row)
            for name, row in zip(
                ["Endothelial", "Myeloid", "Perivascular"],
                read("site_scores"),
                strict=True,
            )
        ],
    )
    group(
        "Affected vs control lining",
        "GSE214411",
        "Uterine lining from people with endometriosis compared with control uterine lining.",
        "This comparison contains no lesions. Counts refer to analyzed profiles. The archived study summary and design disagree on the number of controls.",
        [
            panel(
                name,
                "6 vs 7 profiles",
                one(
                    "additional_scores", study="GSE214411", cell=c, reference="N lining"
                ),
            )
            for c, name in [("Stroma", "Stroma"), ("Epithelium", "Gland epithelium")]
        ],
    )
    timing = [numbers(r, ["hours", "S", "R", "B"]) for r in read("uterine_time_scores")]
    hypothetical = [
        {
            "example": r["example"],
            **numbers(
                r,
                [
                    "t",
                    "GSH",
                    "GSSG",
                    "synthesis",
                    "recycling",
                    "oxidation",
                    "loss_H",
                    "loss_D",
                    "import_H",
                ],
            ),
        }
        for r in read("mathematical_witnesses", artificial="True")
    ]
    prediction = [
        {
            k: r[k]
            for k in [
                "scope",
                "features",
                "algorithm",
                "y",
                "weight",
                "n_lines",
                "n_lineages",
                "one_minus_mse_ratio",
            ]
        }
        for r in read("nonlinear_check", panel="RNA")
        if r["y"] in ("GSH_signal", "DB", "DR")
    ]
    records = read("evidence")
    if not all(
        urlsplit(r["url"]).scheme == "https"
        and urlsplit(r["url"]).hostname
        in (
            "doi.org",
            "pubmed.ncbi.nlm.nih.gov",
            "pmc.ncbi.nlm.nih.gov",
            "www.ncbi.nlm.nih.gov",
        )
        for r in records
    ):
        raise ValueError("Unexpected reference")
    return {
        "sets": sets,
        "time": timing,
        "artificial": hypothetical,
        "fit": prediction,
        "evidence": records,
    }


def build(dest):
    template = (ROOT / "report.html.in").read_text(encoding="utf-8")
    if template.count("@@DATA@@") != 1:
        raise ValueError("Expected one data placeholder")
    content = json.dumps(
        make_data(), ensure_ascii=False, separators=(",", ":"), allow_nan=False
    )
    dest.parent.mkdir(exist_ok=True, parents=True)
    dest.write_text(
        template.replace("@@DATA@@", content.replace("<", r"\u003c")), encoding="utf-8"
    )


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "glutathione.html")
