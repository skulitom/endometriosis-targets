"""Assemble public cancer-line signals for one baseline assumption check."""

import re
from collections import Counter

import numpy as np
import pandas as pd
from openpyxl import load_workbook

from glutathione import io as prior

from .io import POOL_PINS, fetch, require, source, verify_note

GENES = {"P48506": "GCLC", "P48507": "GCLM"}
GROUP = "OncotreeLineage"


def verify(download):
    verify_note("POOL_PLAN")
    for k, v in POOL_PINS["reuse"].items():
        require(prior.validate(k)["sha256"] == v, f"Recheck shared source {k}")
        (prior.fetch if download else prior.source)(k)
    for key in POOL_PINS["added"]:
        (fetch if download else source)(key)


def unique(df, key="ModelID"):
    out = df.set_index(key)
    require(
        out.index.is_unique
        and out.index.str.fullmatch("ACH-[0-9]+").all()
        and out.index.notna().all(),
        "Missing or ambiguous model ID",
    )
    return out.sort_index()


def sheet():
    """Stream the normalized table, including the 42 plex-level peptide counts."""
    workbook = load_workbook(source("CCLE_S2.xlsx"), read_only=True, data_only=True)
    try:
        guide = workbook["Guide"]
        require(
            "normalized protein expression data" in guide["A1"].value
            and "Number of peptides" in guide["B10"].value,
            "Table S2 guide mismatch",
        )
        tab = workbook["Normalized Protein Expression"]
        # Ignore the trailing Excel range full of filler names after Column1.
        it = tab.iter_rows(max_col=427, values_only=True)
        header = next(it)
        require(
            header[:6]
            == (
                "Protein_Id",
                "Gene_Symbol",
                "Description",
                "Group_ID",
                "Uniprot",
                "Uniprot_Acc",
            )
            and header[426] == "Column1",
            "Review S2 layout",
        )
        counts = header[6:48]
        columns = header[48:426]
        require(
            set(counts) == {f"TenPx{i:02d}_Peptides" for i in range(1, 43)},
            "Peptide columns",
        )
        out = []
        for row in it:
            if row[5] in GENES or row[1] in GENES.values():
                require(
                    row[5] in GENES
                    and row[1] == GENES[row[5]]
                    and row[0].startswith(f"sp|{row[5]}|"),
                    "Unresolved GCL protein identifier",
                )
                out.append(row[:426])
        require(
            len(out) == 2 and {v[1] for v in out} == set(GENES.values()),
            "Missing or ambiguous subunits",
        )
        signals = pd.DataFrame(out, columns=header[:426]).set_index("Gene_Symbol")
    finally:
        workbook.close()
    peptides = signals[list(counts)].T.astype(float)
    require(
        (peptides > 0).all(axis=None) and (peptides.round() == peptides).all(axis=None),
        "Check missing peptide evidence",
    )
    data = signals[list(columns)].T.astype(float)
    require(
        data.index.is_unique and np.isfinite(data).all(axis=None),
        "Missing protein values",
    )
    parsed = [re.fullmatch(r"(.+)_TenPx([0-9]{2})", s).groups() for s in data.index]
    data["CCLEName"] = [a for a, _ in parsed]
    data["plex"] = [int(b) for _, b in parsed]
    require(
        Counter(data.plex) == {i: 9 for i in range(1, 43)}, "Sample columns per plex"
    )
    data["order"] = np.arange(len(data))
    return data, peptides


def check_samples(data):
    s1 = pd.read_excel(source("CCLE_S1.xlsx"), sheet_name="Sample_Information")
    s1 = s1.rename(columns={"CCLE Code": "CCLEName", "Protein 10-Plex ID": "plex"})
    require(
        s1.loc[s1.Notes.notna(), "Notes"].tolist() == ["Bridge line"] * 10
        and s1.loc[s1.Notes.notna(), "plex"].eq(0).all(),
        "Review bridge samples",
    )
    ids = ["CCLEName", "plex"]
    present = data[ids].merge(
        s1.loc[s1.Notes.isna(), ids],
        on=ids,
        validate="one_to_one",
        how="outer",
        indicator=True,
    )
    require(present["_merge"].eq("both").all(), "Unmatched S1 and S2 samples")


def alternative(p, tab):
    count = tab.groupby("CCLEName").size()
    require(
        Counter(count) == {1: 372, 2: 3} and set(p.CCLEName) == set(count.index),
        "Check repeated samples",
    )
    copies = tab.sort_values("order").groupby("CCLEName", sort=False)
    p = p.copy()
    p["copies"] = p.CCLEName.map(count)
    p["plex"] = p.CCLEName.map(copies.plex.last())
    meta = {}
    for rule in ["last", "first", "mean"]:
        vals = copies[list(GENES.values())].agg(rule)
        changes = {}
        for gene in GENES.values():
            s = p.CCLEName.map(vals[gene])
            different = ~np.isclose(p[gene], s, rtol=0, atol=1e-10)
            require(
                not (different & p.copies.eq(1)).any(),
                "Unexplained processing differences",
            )
            changes[gene] = int(different.sum())
            if rule == "last":
                require(not different.any(), "Harmonized release differs from S2")
            else:
                p[gene + "_" + rule] = s
        meta[rule] = changes
    return p, meta


def load():
    # Restrict metadata to the fields used for matching and sensitivity checks.
    metadata = unique(
        pd.read_csv(
            source("Model24Q4.csv"),
            usecols=["ModelID", "CCLEName", GROUP, "PatientID", "FormulationID"],
        )
    )
    p = unique(
        pd.read_csv(prior.source("gygi.csv"), usecols=["Unnamed: 0", *GENES]).rename(
            columns={"Unnamed: 0": "ModelID", **GENES}
        )
    )
    require(
        p.index.isin(metadata.index).all() and np.isfinite(p).all(axis=None),
        "Missing model metadata or protein values",
    )
    p = p.join(metadata, validate="one_to_one")
    require(
        p.CCLEName.is_unique and p.CCLEName.notna().all(), "Ambiguous CCLE identifiers"
    )
    original, peptides = sheet()
    check_samples(original)
    p, processing = alternative(p, original)
    m = pd.read_csv(
        prior.source("ccle2019.csv"),
        usecols=["CCLE_ID", "DepMap_ID", "glutathione reduced", "glutathione oxidized"],
    )
    m = m.rename(columns={"glutathione reduced": "GSH", "glutathione oxidized": "GSSG"})
    require(m.CCLE_ID.is_unique and m.CCLE_ID.notna().all(), "Ambiguous CCLE names")
    paired = unique(m.dropna(subset=["DepMap_ID"]), "DepMap_ID")
    z = p.join(paired, how="inner", validate="one_to_one")
    require(
        z.CCLEName.eq(z.CCLE_ID).all()
        and set(z.CCLEName) == set(m.CCLE_ID).intersection(p.CCLEName),
        "Name and model-ID joins disagree",
    )
    prior.expect(
        "unified_architecture_validation.py",
        "DepMap_Public_26Q1",
        "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
    )
    r = unique(
        pd.read_csv(
            prior.source("defense_liability_model_coordinates.csv"),
            usecols=["ModelID", GROUP, *GENES.values()],
        )
    )
    z = z.join(r, how="left", rsuffix="_RNA", validate="one_to_one")
    fields = [GROUP, "GCLC", "GCLM", "GSH"]
    z = z.dropna(subset=fields)
    require(
        np.isfinite(z[["GCLC", "GCLM", "GSH", "GSSG"]]).all(axis=None)
        and z.PatientID.notna().all(),
        "Review pool signal coverage",
    )
    z["repeated_origin"] = z.PatientID.duplicated(keep=False)
    # No model, patient or sample key goes into the released summaries.
    info = {
        "lines_proteomics": len(p),
        "metabolite_profiles": len(m),
        "metabolite_profiles_with_ID": len(paired),
        "matched_lines": len(z),
        "matched_names": int(z.CCLEName.eq(z.CCLE_ID).sum()),
        "lineages": z[GROUP].nunique(),
        "origins": z.PatientID.nunique(),
        "models_from_repeated_origins": int(z.repeated_origin.sum()),
        "models_with_formulation": int(z.FormulationID.notna().sum()),
        "S1_non_bridge_samples_matched_to_S2": len(original),
        "plexes": len(peptides),
        "peptide_minimum_per_plex": peptides.min().astype(int).to_dict(),
        "peptide_maximum_per_plex": peptides.max().astype(int).to_dict(),
        "models_with_repeat_measurements": int((p.copies > 1).sum()),
        "matched_with_repeat_measurements": int((z.copies > 1).sum()),
        "disagreement_counts_with_S2_by_duplicate_processing": processing,
        "RNA_available_among_matches": len(z.dropna(subset=["GCLC_RNA", "GCLM_RNA"])),
        "shared_lineage_labels_differ_across_releases": int(
            (z[GROUP + "_RNA"].notna() & z[GROUP + "_RNA"].ne(z[GROUP])).sum()
        ),
        "setting": "Human cancer cell lines. Separate source releases and potentially different cultures. Relative signal ranks only.",
        "kinetic_data": False,
        "tissue_predictions": False,
        "lesion_synthesis": None,
        "lesion_recovery": None,
        "ovarian_safety": None,
    }
    return z.drop(columns=["PatientID", "CCLEName", "CCLE_ID"]), info
