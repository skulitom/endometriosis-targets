"""Read abstracts and PubMed identifiers from a pinned archival export.

No R code or object deserializer is used. Some journal prefixes wrap or bleed.
Treat retrieved abstracts as secondary copies. Use the PMIDs to check originals.
Do not write the text into the release.
"""

from __future__ import annotations

import gzip
import json
import re
import struct
import unicodedata
from collections import defaultdict
from functools import lru_cache

import pandas as pd

from .io import SNAP, report, source, table


@lru_cache(maxsize=1)
def records():
    n = 29548
    with gzip.open(source("pubmed_results_temporal.RDS"), "rb") as stream:
        block = stream.read(47_000_001)
    if len(block) != 46795582 or not block.startswith(b"X\n"):
        raise ValueError("Unknown archive encoding")

    def char_array(col):
        header = col + struct.pack(">II", 16, n)
        if block.count(header) != 1:
            raise ValueError("Expected unique character array header")
        off = block.index(header) + len(header)
        items = []
        for _ in range(n):
            flag, size = struct.unpack_from(">Ii", block, off)
            if (flag & 255) != 9 or not (-1 <= size <= 200000):
                raise ValueError("Unexpected string entry")
            off += 8
            raw = block[off : off + max(0, size)]
            items.append(re.sub(r"\s+", " ", raw.decode("utf-8", "replace")).strip())
            off += max(0, size)
        return off, items

    end, abstracts = char_array(b"Abstract")
    header = b"PMID" + struct.pack(">II", 14, n)
    if block[end + 16 : end + 28] != header:
        raise ValueError("Wrong PMID column")
    pmids = struct.unpack_from(f">{n}d", block, end + 28)
    if len(set(pmids)) != n or not all(
        1 <= x < 35_000_000 and x.is_integer() for x in pmids
    ):
        raise ValueError("Bad identifiers")
    return {int(k): x for k, x in zip(pmids, abstracts, strict=True)}


def bibliography():
    titles = {}
    for entry in json.loads(source("pmc_endometriosis.json").read_text()):
        k = re.search(r"PMC[0-9]+", entry["pmcid"]).group()
        if k in titles and titles[k] != entry["title"]:
            raise ValueError("Review title versions")
        titles[k] = entry["title"]
    return titles


def journal():
    """Read 140 search-selected citation exports. Only the article DOI keys leave the analysis."""
    by = defaultdict(set)
    n = 0
    for k in SNAP:
        if not (k.startswith("ScienceDirect_citations_") or k == "luo_abstracts.txt"):
            continue
        raw = source(k).read_text()
        matches = 0
        for part in re.split(r"\n\s*\n", raw.strip()):
            ids = re.findall(r"(?m)^https://doi.org/(10\..+)\.$", part)
            if not ids and part.startswith("Keywords:"):
                continue
            if len(ids) != 1:
                raise ValueError(f"Review unexpected citation structure in {k}")
            # Discard author, journal and URL lines. Preserve title and supplied abstract.
            lines = part.splitlines()
            body = lines[1] if len(lines) > 1 else ""
            if "Abstract: " in part:
                body += " " + part.split("Abstract: ", 1)[1].split("\nKeywords:", 1)[0]
            by[ids[0].strip().lower()].add(normalize(body))
            matches += 1
        if matches != 100:
            raise ValueError("Citation count changed")
        n += 1
    return {k: " ".join(sorted(v)) for k, v in sorted(by.items())}, n


def normalize(x):
    s = unicodedata.normalize("NFKC", str(x or "")).lower()
    return re.sub(r"\s+", " ", re.sub("[−–‑‒—]", "-", s)).strip()


def patterns():
    return {
        k: re.compile(p)
        for k, p in {
            "reproductive": r"endomet|decidua|uterine|uterus|ovarian|ovary|oophor|granulosa|cumulus|oocyt|follicular fluid|theca cell|eutopic|ectopic stroma",
            "lesion": r"endometriosis|endometriom|endometriotic|ectopic endometr|ectopic stroma|chocolate cyst",
            "glutathione": r"glutathion|\bgsh\b|\bgssg\b|glutam[ya][lt]e?[ -]?cysteine|\bgcl[cm]?\b|\bgsr\b|\bgss\b|buthionine",
            "arm": r"\bgssg\b|glutathione[ -]+(?:disulfide |disulphide )?(?:reductase|synth|recycl|regener|produc|turnov)|\bgsr\b|\bgcl[cm]?\b|glutam[ya][lt]e?[ -]?cysteine|buthionine|\bgsh[ -]+(?:synth|turnov|reduc|recycl|produc)",
            "pool": r"\bgsh(?!-?p[x])\b|\bgssg\b|glutathione (?:concen|level|pool|content)|reduced glutathione|oxidized glutathione",
            "tracer_or_rate": r"isotop|turnover|turn-over|metabolic flux|flux analysis|pulse.chase|fractional synthesis|tracing|(?:13c|15n)[ -]|recycling rate|synthesis rate",
            "ferro": r"ferroptos|ferroptot|erastin|rsl-?3\b|gpx-?4\b|slc7a11|ferrostatin",
            "cells": r"epitheli|stromal|fibroblast|glandular|endometrial cell|endometriotic cell|ectopic.{0,24}cell|organoid|oocyt|granulosa|cumulus|follicle|primary cell|explant",
            "after": r"wash[ -]?out|recovery|withdrawal|after removal|cessation|discontinu|replenish|after stopping|restoration|after treatment|post-treatment",
        }.items()
    }


def collections():
    pub = {str(k): v for k, v in records().items()}
    oe = defaultdict(set)
    raw = defaultdict(set)
    human = set()
    files = defaultdict(int)
    for k in sorted(SNAP):
        if k.startswith("oe_"):
            v = json.loads(source(k).read_text())
            files["updates"] += 1
            for row in v["papers"]:
                if row["source"] != "PubMed" or not row["pmid"].isdigit():
                    raise ValueError("PubMed update design")
                oe[row["pmid"]].add(row["title"])
                if row.get("abstract"):
                    oe[row["pmid"]].add(row["abstract"])
        if k.startswith("geo_"):
            z = json.loads(source(k).read_text())
            files["geo"] += 1
            if z["n_datasets"] != len(z["datasets"]):
                raise ValueError("GEO catalogue size")
            for r in z["datasets"]:
                key = r["gse_id"]
                if not re.fullmatch(r"GSE\d+", key):
                    raise ValueError("Bad accession")
                if "Homo sapiens" in r["organism"]:
                    human.add(key)
                raw[key].update(
                    r[v] for v in ("title", "summary", "overall_design") if r.get(v)
                )
    if set(pub) & set(oe):
        raise ValueError("Check repeated PMIDs")
    papers, n = journal()
    files["journal"] = n

    def join(d):
        return {k: " ".join(sorted(a)) for k, a in d.items()}

    docs = {
        "archive_PMID": pub,
        "update_PMID": join(oe),
        "PMC_titles": bibliography(),
        "citation_DOI": papers,
        "GEO_design": join(raw),
    }
    for name, label, id_col, fields, org in [
        ("ferro_census.tsv", "ferro_GEO", "gse_id", ["title"], "taxon"),
        (
            "ferro_omics.tsv",
            "ferro_omics",
            "dataset_id",
            ["disease_or_lineage", "perturbations_or_targets", "title"],
            "species",
        ),
    ]:
        df = pd.read_csv(source(name), sep="\t", dtype=str, keep_default_na=False)
        if not df[id_col].is_unique:
            raise ValueError("Repeated identifiers")
        docs[label] = {
            r[id_col]: " ".join(r[k] for k in fields)
            for r in df.to_dict("records")
            if re.search("human|homo sapiens", r[org], re.IGNORECASE)
        }
    return docs, human, dict(files)


def screen():
    patterns_used = patterns()
    docs, human, files = collections()
    hits = []
    stats = {}
    for label, m in docs.items():
        k = 0
        for id_, text in m.items():
            if label == "GEO_design" and id_ not in human:
                continue
            k += 1
            t = normalize(text)
            if not patterns_used["reproductive"].search(t):
                continue
            flags = {key: bool(rx.search(t)) for key, rx in patterns_used.items()}
            if not (
                flags["glutathione"]
                or flags["ferro"]
                or (flags["tracer_or_rate"] and flags["lesion"])
            ):
                continue
            hits.append({"pool_name": label, "id": id_, **flags})
        stats[label] = {"n": k, "distinct_in_pool": len(m)}
    frame = table("archive_leads", hits)
    for label, d in stats.items():
        z = frame.query("pool_name==@label")
        d.update(
            hits=len(z),
            glutathione_and_lesion=(z.glutathione & z.lesion).sum(),
            lesion_and_arm=(z.lesion & z.arm).sum(),
            glutathione_and_rate=(z.glutathione & z.tracer_or_rate).sum(),
        )
    report(
        "archive_counts",
        {
            "pools": stats,
            "files": files,
            "note": "Counts overlap across repositories. Co-mentions are leads only. No pooled denominator or prevalence.",
        },
    )
    return docs, frame


def evidence(docs):
    """Check record identity and category anchors, not the truth of a study conclusion."""
    out = []

    def add(key, kind, text, terms, observation, limit):
        s = normalize(text)
        if not all(normalize(term) in s for term in terms.split("|")):
            raise ValueError(f"Review source {key}")
        if key.startswith("GSE"):
            link = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + key
        elif key.startswith("PMC"):
            link = "https://pmc.ncbi.nlm.nih.gov/articles/" + key + "/"
        elif key.startswith("10."):
            link = "https://doi.org/" + key
        else:
            link = "https://pubmed.ncbi.nlm.nih.gov/" + key + "/"
        out.append(
            {
                "id": key,
                "level": kind,
                "observation": observation,
                "limitation": limit,
                "url": link,
            }
        )

    for key, tags, what, why in [
        (
            "28457937",
            "GCL|immunoblotting|purified|epithelial|stromal|2017.04.362",
            "Marcellin et al. reported lower GCL and NRF2 protein in both purified lesion compartments versus control endometrium.",
            "A shared enzyme-abundance lead. The abstract does not resolve GCL subunits, synthesis flux, GSR use or ovarian cell tolerance. Fibrosis and growth findings were in mice.",
        ),
        (
            "19498006",
            "14 patients|ovarian endometrioma|catalase|proliferation|080804",
            "Ngo et al. compared both compartments in 14 people with endometriosis and cells from 14 controls. The abstract describes more oxidant production and proliferation.",
            "No numerical GSH effect or split flux in the abstract. A review reports higher GSH, which needs verification in the primary figures.",
        ),
        (
            "19895372",
            "stromal|chromatography|GSH|48",
            "Lee et al. measured higher stromal GSH after certain hormone or cytokine exposures.",
            "A pool can change with cell state. These are exposure endpoints without a split rate estimate.",
        ),
        (
            "31439975",
            "10|GSH|ectopic|enzyme",
            "Jamali et al. measured glutathione and antioxidant enzyme responses in human endometrial cells from affected and comparison groups.",
            "Does not separate the two lesion lineages and compare separate synthesis and recycling rates.",
        ),
        (
            "33378529",
            "erastin|stromal|mouse model|deaa363",
            "Li et al. found differential sensitivity to erastin in human stromal cells. Regression was studied in mice.",
            "No simultaneous human gland, reproductive injury or post-exposure recurrence comparison.",
        ),
        (
            "23994512",
            "follicular fluid|reductase|tubal|reprotox",
            "Singh et al. reported lower glutathione reductase among antioxidant measures in follicular fluid from an endometriosis group versus tubal infertility.",
            "Fluid measurement cannot establish the intracellular recycling rate of a granulosa cell or a lesion. No lesion fold estimate taken from a review.",
        ),
        (
            "25376627",
            "intrafollicular|GSH|embryos|REP-14-0438",
            "A follicular study reported lower GSH with endometriosis and an association with embryo quality.",
            "Association in an infertility setting, not an intervention or evidence for clinical benefit.",
        ),
        (
            "12860343",
            "peritoneal|glutathione|no significant difference",
            "A peritoneal-fluid comparison reported no significant group difference in glutathione.",
            "A fluid is not a purified cell population. An imprecise null result cannot establish equivalence.",
        ),
        (
            "14970668",
            "peroxidase|eutopic|ectopic",
            "A whole-endometrium comparison considered glutathione peroxidase activity.",
            "Peroxide reduction is a different reaction from glutathione reductase. Tissue mixtures remain.",
        ),
        (
            "31638263",
            "stromal|GSH|peroxidase|hydrogen peroxide",
            "A human stromal cell-line study included glutathione peroxidase after oxidative stress.",
            "Enzyme readout alone does not identify GSSG recycling or a lesion comparison.",
        ),
        (
            "29464366",
            "GSR|bovine|fluid",
            "The GSR study used human peritoneal fluid with bovine oocytes.",
            "Animal cells do not supply a human egg response.",
        ),
        (
            "29894645",
            "GCLC|testes",
            "A GCLC search hit concerns testes.",
            "Wrong compartment for this question.",
        ),
    ]:
        add(key, "archived abstract", docs["archive_PMID"][key], tags, what, why)
    for key, tags, what, why in [
        (
            "42151966",
            "Erastin|GSH|IL-10|HSD11B1",
            "A stromal-cell study reported reduced GSH and cell survival under erastin.",
            "No split flux or post-removal trajectory. The archived article has conflicting wording on IL-10 response direction.",
        ),
        (
            "37302615",
            "fibrosis|epithelial|mice",
            "Zhu et al. linked ferroptosis-associated changes to fibrosis in endometrial models.",
            "A reproductive safety concern. Mixed experimental systems and separate disease setting do not quantify a patient risk.",
        ),
        (
            "30555421",
            "stromal|epithelial|GSH|SOD",
            "A review describes higher glutathione in both lesion cell populations.",
            "Secondary account only. Do not infer higher synthesis, recycling or reserve. The primary Ngo et al. abstract does not verify the GSH direction.",
        ),
    ]:
        add(
            key,
            "article copy",
            source("PMID_" + key + ".md").read_text(),
            tags,
            what,
            why,
        )
    add(
        "42678895",
        "archived abstract",
        docs["update_PMID"]["42678895"],
        "SEMA3C|GPX4|viability|migration",
        "Li and Zhang reported lower GPX4 with greater stromal viability and migration in one human cell model.",
        "A marker of reduced antioxidant defense can accompany persistent growth. This is not proof of selective death.",
    )
    add(
        "PMC13288726",
        "review copy",
        source("PMC13288726.txt").read_text(),
        "EESCs|epithelial|2024.106553",
        "The review uses an epithelial label for EESCs in discussing a study of stromal cells.",
        "Use the source cell definition. Do not count the review as a second lineage.",
    )
    k = "10.1016/j.biocel.2024.106553"
    add(
        k,
        "citation abstract",
        docs["citation_DOI"][k],
        "stromal|EESCs|sensitivity|EZH2",
        "The primary abstract from Luo et al. concerns ectopic stromal cells and iron-associated sensitivity.",
        "No glandular comparison.",
    )
    a = {
        item["abstract_index"]: item["abstract_text"]
        for item in json.loads(source("abstracts.json").read_text())
    }
    for index, key, tags, what, why in [
        (
            22,
            "10.1093/molehr/gaaf027",
            "S100A9|macrophage|angiogenesis",
            "Ye et al. linked macrophage ferroptosis-related processes to angiogenesis.",
            "Effects in immune cells may differ from the intended effect on lesions.",
        ),
        (
            35,
            "10.1002/advs.202408220",
            "ferroptosis resistance|lactylation|stromal",
            "Liang et al. reported resistance in ectopic stromal cells linked to histone lactylation.",
            "Context can alter response. No shared two-lineage rate comparison.",
        ),
    ]:
        if not all(key in normalize(a[i]) for i in (index - 1, index + 5)):
            raise ValueError("Abstract boundary issue")
        add(
            key,
            "archived abstract excerpt",
            a[index] + " " + a[index + 3],
            tags,
            what,
            why,
        )
    for key, tags, what, why in [
        (
            "GSE247695",
            "glutathione|single cell",
            "Paired metabolic single-cell study with pathway annotations.",
            "The RNA summary does not report separate molecular fluxes.",
        ),
        (
            "GSE31515",
            "stromal|hydrogen peroxide",
            "Oxidative exposure and control arrays in stromal models.",
            "No glandular series or matched post-exposure fluxes.",
        ),
        (
            "GSE205494",
            "ferroptosis|follicular fluid",
            "The deposit describes follicular fluid sequencing in an infertility comparison.",
            "Do not infer that cell-level GSH flux is in the deposit from the article title.",
        ),
        (
            "GSE276193",
            "granulosa|iron",
            "Follicular samples and granulosa RNA are relevant to ovarian risk.",
            "Cell-state trajectories are not a clock after withdrawal.",
        ),
        (
            "GSE192636",
            "granulosa|tubal factor",
            "Counts in five women with ovarian endometriosis and five with tubal infertility were reanalyzed here.",
            "Not healthy follicles and no measured ferroptosis endpoint.",
        ),
        (
            "GSE214411",
            "endometrial|mild",
            "The study summary and overall design differ on the number of controls.",
            "Use the observed number of sample profiles in the published secondary analysis, not a new count of independent controls.",
        ),
    ]:
        add(key, "GEO record copy", docs["GEO_design"][key], tags, what, why)
    table("evidence", out)


def main():
    docs, _ = screen()
    evidence(docs)
