"""Manual relevance judgements, checked against identifiers and text cues."""

from __future__ import annotations

import pandas as pd

from glutathione.io import source

from .io import OUT, report, require, table
from .screen import clean

# Study, evidence cue, setting, removal, endpoint and reason. Summaries are original.
ARCHIVE = [
    (
        "GSE205494",
        "RNA-seq data for follicular fluid",
        "endometriosis and infertility",
        "no verified stop",
        "The GEO design identifies follicular fluid RNA sequencing.",
        "The deposit alone does not establish glutathione production in granulosa cells.",
    ),
    (
        "28457937",
        "immunoblotting",
        "purified human lesion stroma and epithelium",
        "no",
        "GCL and NRF2 lower than control uterine cells. The accessible abstract leaves the subunit unresolved.",
        "Expression only. The fibrosis and implant-size observations are in mice.",
    ),
    (
        "30989213",
        "following hormone treatment and withdrawal",
        "primary epithelial cultures from 12 women without endometriosis",
        "hormone withdrawal",
        "GSTM1, cell viability and apoptosis. The wider case-control comparison included lesion tissue.",
        "Transferase, not GCL. The withdrawal experiment did not compare lesion cells or report glutathione kinetics.",
    ),
    (
        "27609758",
        "progesterone withdrawal",
        "menstrual breakdown and repair",
        "physiologic context",
        "GSTM1 and GSTM2 expression.",
        "Transferases in menstrual tissue do not give a GSH return curve.",
    ),
    (
        "26622542",
        "clear cell carcinoma",
        "ovarian cancer biomarkers",
        "no",
        "GPX3 and other candidates.",
        "Different disease, enzyme and endpoint.",
    ),
    (
        "26185594",
        "malignant transformation",
        "redox and malignant transformation",
        "no",
        "Redox pathways including glutathione transferases.",
        "No compartment-specific return rate.",
    ),
    (
        "29227255",
        "polymorphism",
        "clinical management",
        "no relevant clock",
        "Glutathione transferase polymorphism.",
        "No post-removal intracellular measurements.",
    ),
    (
        "29894645",
        "male wistar rats",
        "male rat study",
        "no",
        "GCLC expression.",
        "Species and tissue mismatch.",
    ),
    (
        "23755558",
        "recover rats",
        "rat endometriosis",
        "no relevant clock",
        "Glutathione in a complex.",
        "Animal study and different meaning of recovery.",
    ),
    (
        "30710220",
        "endometrioid tumours in rats",
        "rat endometriosis",
        "no relevant clock",
        "Glutathione as a ligand.",
        "Animal implants, not a human cellular time series.",
    ),
    (
        "32774432",
        "rat model",
        "rat endometriosis",
        "no relevant clock",
        "Glutathione levels and ovarian endpoints.",
        "Nonhuman model.",
    ),
    (
        "19498006",
        "reactive oxygen species",
        "human lesion and control cell study",
        "no",
        "Oxidative changes and proliferation. A review attributes higher GSH in both compartments to this literature.",
        "The primary abstract does not verify that quantitative GSH comparison.",
    ),
    (
        "19895372",
        "high-performance liquid chromatography",
        "human endometrial stromal cells",
        "no verified stop",
        "Higher GSH under some hormone or cytokine conditions.",
        "Cell state changes pool size. No paired post-removal production measurement.",
    ),
    (
        "31439975",
        "glutathione",
        "human endometrial cell cultures",
        "no verified stop",
        "GSH and antioxidant response with treatment.",
        "No matched two-compartment trajectory after withdrawal.",
    ),
    (
        "33378529",
        "erastin",
        "human endometriotic stromal cells",
        "no verified stop",
        "Ferroptosis response during exposure.",
        "Animal lesion outcomes cannot establish durable human clearance.",
    ),
    (
        "23994512",
        "follicular fluid",
        "infertility comparison",
        "no",
        "Follicular antioxidant measures.",
        "Fluid cannot establish intracellular production.",
    ),
    (
        "25376627",
        "thiol-redox",
        "follicular fluid in infertility",
        "no",
        "Glutathione association with reproductive outcomes.",
        "No healthy ovarian cell trajectory.",
    ),
    (
        "GSE31515",
        "hydrogen peroxide",
        "endometriotic and uterine stromal lines",
        "no documented removal",
        "Oxidative exposure versus control arrays.",
        "Closest lesion challenge in these descriptions. No gland or post-stop metabolite series.",
    ),
    (
        "GSE127918",
        "withdrawal of differentiation signals",
        "primary human uterine stroma",
        "differentiation signals",
        "Single-cell RNA during differentiation and after withdrawal.",
        "Different stimulus and readout. Not a lesion comparison.",
    ),
    (
        "GSE8057",
        "drug free medium",
        "human A2780 ovarian cancer line",
        "yes",
        "RNA before, at removal and 2, 6, 16 and 24 hours later.",
        "Useful clock, wrong cells and readout.",
    ),
    (
        "GSE286888",
        "post-washout",
        "ovarian cancer cells",
        "yes",
        "One subsequent RNA endpoint.",
        "Wrong model, endpoint and follow-up coverage.",
    ),
    (
        "GSE243720",
        "granulosa",
        "granulosa models",
        "no verified stop",
        "Ferroptosis, GPX4 and oxidative effects.",
        "No healthy granulosa GSH trajectory after withdrawal.",
    ),
    (
        "GSE212787",
        "ubiquitination",
        "bulk human endometrial tissues",
        "no",
        "Secondary protein table plus RNA matrix with EC, EU and NC labels.",
        "Cellular mixture, static contrast, unverified individual protein data.",
    ),
    (
        "GSE192636",
        "tubal",
        "granulosa cells",
        "no",
        "RNA profiles in ovarian endometriosis and tubal infertility.",
        "Infertility comparator is not a verified healthy ovary.",
    ),
]
ARTICLES = [
    (
        "30555421",
        "SOD and GSH",
        "review of endometriosis and infertility",
        "no",
        "Reports higher GSH in both lesion compartments.",
        "A secondary account of levels cannot establish faster or slower synthesis.",
    ),
    (
        "42151966",
        "GSH content",
        "endometriotic stromal cells",
        "no verified recovery series",
        "GSH and survival under a ferroptosis-related challenge.",
        "A wash for assay preparation is not observation after withdrawal. No shared kinetic result.",
    ),
    (
        "37302615",
        "fibrosis",
        "intrauterine adhesions and experimental endometrial models",
        "no relevant clock",
        "Ferroptosis-associated changes and fibrosis.",
        "A reason to consider injury and scarring separately from lesion viability.",
    ),
]
EXTERNAL = [
    (
        "10.1016/j.stem.2026.04.005",
        "IVMC published tables",
        "human endometrial epithelial organoids",
        "hormone withdrawal",
        "RNA at 24 and 48 hours, with a parallel comparison of changes to 48 hours.",
        "No lesion or ovarian comparison and no post-ferroptosis glutathione measurement.",
    ),
    (
        "MTBLS8621",
        "MetaboLights, converted table",
        "ovarian endometriosis and infertility controls",
        "no",
        "A feature assigned to the GCL product in follicular fluid at egg retrieval.",
        "Tentative identification in extracellular fluid. No rate or recovery series.",
    ),
    (
        "MTBLS2040",
        "MetaboLights description",
        "serum in fertile women",
        "no verified stop",
        "Cross-sectional metabolic profiling.",
        "Serum does not isolate a lesion or reproductive cell class.",
    ),
    (
        "ST000585",
        "Workbench title and design",
        "deep endometriosis, infertility comparison",
        "no verified stop",
        "IVF follicular fluid profiles.",
        "An extracellular comparison with no verified recovery series.",
    ),
    (
        "ST003463",
        "Workbench title",
        "stool, endometriosis",
        "not established",
        "Metabolite identification.",
        "Different material. No verified lesion or healthy cell trajectory.",
    ),
    (
        "ST003579",
        "Workbench title",
        "ovarian endometriosis",
        "not established",
        "Diagnostic fingerprinting.",
        "Title does not establish targeted cells or post-withdrawal kinetics.",
    ),
    (
        "ST003984",
        "Workbench title and name set",
        "endometriosis biomarker study",
        "not established",
        "Selected annotation set lacks exact names for glutathione, oxidized glutathione and gamma-glutamylcysteine.",
        "Title and incomplete annotation coverage cannot resolve kinetics or exclude other measurements.",
    ),
    (
        "21657237",
        "biochemistry",
        "purified human enzyme",
        "none",
        "Modifier binding can enhance the wild-type enzyme.",
        "No post-treatment activity in lesions.",
    ),
    (
        "37716594",
        "Figure 4C",
        "human HepG2 cancer cells",
        "yes",
        "Total glutathione group measurements, one 24 h point after removal.",
        "Neither reduced GSH alone nor a flux. No healthy or lesion comparator.",
    ),
    (
        "10.3389/fphys.2022.833242",
        "published relative signals",
        "stored red-cell series",
        "none",
        "GCL product, glutathione and disulfide on six occasions.",
        "Storage series only. Intensity scales differ.",
    ),
    (
        "10.7554/eLife.64806",
        "ms_D176.txt",
        "human cancer-cell models",
        "protective compound removed",
        "Protection after wash-out and compound retention.",
        "Protection does not measure GSH recovery after removing the challenge.",
    ),
    (
        "10.7554/eLife.03421",
        "ms_G2.txt",
        "endoplasmic reticulum redox study",
        "reducing agent removed",
        "Redox sensor reoxidation.",
        "Redox potential cannot be converted to a GSH amount without further information.",
    ),
    (
        "10.7554/eLife.77791",
        "ms_D56.txt",
        "animal washout and human associations",
        "animal experiment",
        "Behavioral recovery and brain glutathione measures.",
        "Washout result is not a human lesion-cell trajectory.",
    ),
    (
        "10.3390/antiox10101584",
        "ms_D184.txt",
        "neuroblastoma model",
        "active rescue",
        "Cellular glutathione under another treatment.",
        "No unassisted recovery comparison in reproductive cells.",
    ),
    (
        "10.7554/eLife.68590",
        "ms_N201.txt",
        "research on learning",
        "after training",
        "Return of GSH after training.",
        "Different species, tissue and event.",
    ),
    (
        "10.1080/07853890.2026.2688328",
        "ms_C37.txt",
        "review of gynecologic ferroptosis",
        "various",
        "Covers multiple tissues and studies.",
        "Review co-mentions cannot be interpreted as one experiment.",
    ),
]


def url(k):
    if k.startswith("MTBLS"):
        return "https://www.ebi.ac.uk/metabolights/" + k
    if k.startswith("ST"):
        return (
            "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID="
            + k
        )
    if k.startswith("GSE"):
        return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + k
    if k.isdigit():
        return "https://pubmed.ncbi.nlm.nih.gov/" + k + "/"
    return "https://doi.org/" + k


def main(pools):
    rows = []
    for k, cue, setting, stop, endpoint, reason in ARCHIVE:
        archive = (
            "human GEO descriptions" if k.startswith("GSE") else "older PubMed records"
        )
        require(clean(cue) in clean(pools[archive][k]), f"Check evidence cue {k}")
        rows.append([k, archive, setting, stop, endpoint, reason])
    for k, cue, setting, stop, endpoint, reason in ARTICLES:
        require(
            clean(cue) in clean(source(f"PMID_{k}.md").read_text()),
            "Check article " + k,
        )
        rows.append([k, "article snapshot", setting, stop, endpoint, reason])
    for k, source_key, setting, stop, endpoint, reason in EXTERNAL:
        rows.append([k, source_key, setting, stop, endpoint, reason])
    a = pd.DataFrame(
        rows, columns=["id", "source", "setting", "withdrawal", "observation", "limit"]
    )
    a["link"] = a.id.map(url)
    hits = pd.read_csv(OUT / "archive_flags.tsv", sep="\t", dtype={"record": str})
    require(a.id.is_unique and set(hits.record) <= set(a.id), "Review flagged records")
    a["archive_rule_hit"] = a.id.isin(hits.record)
    a["supports_target_kinetic_contrast"] = False
    table("evidence", a)
    refs = [
        "unaffected uterine stroma",
        "unaffected uterine epithelium",
        "healthy ovarian stroma",
        "healthy granulosa",
        "oocytes",
    ]
    comparisons = []
    for target in ["lesion stroma", "lesion epithelium"]:
        for ref in refs:
            if ref.startswith("unaffected") and target.split()[-1] != ref.split()[-1]:
                continue
            for outcome in [
                "new synthesis",
                "reduced pool return",
                "total equivalent return",
            ]:
                comparisons.append(
                    {
                        "test": target,
                        "reference": ref,
                        "outcome": outcome,
                        "verified_compatible_studies_in_screen": 0,
                        "relative_rate": None,
                        "half_return_hours": None,
                        "status": "unresolved",
                    }
                )
    table("estimability", comparisons)
    report(
        "decision",
        {
            "date_utc": "2026-12-30",
            "status": "exploratory, no independent human review",
            "outcome": "Shared and selective delay after withdrawal unresolved",
            "verified_joint_kinetic_comparisons_in_screen": 0,
            "lesion_stromal_synthesis_rate": None,
            "lesion_epithelial_synthesis_rate": None,
            "lesion_stromal_GSH_recovery_time": None,
            "lesion_epithelial_GSH_recovery_time": None,
            "delay_vs_unaffected_uterus": None,
            "delay_vs_healthy_ovary": None,
            "cell_elimination": None,
            "regrowth": None,
            "fibrosis_risk": None,
            "fertility_preservation": None,
            "recommendation": "Retain GCL as an exploratory lead. Do not set a lesion-specific recovery parameter.",
            "scope": "Missing evidence in selected sources, no claim of no effect or of exhaustive coverage.",
        },
    )
