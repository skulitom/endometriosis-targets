"""Human Protein Atlas context. Multiple annotations of a gene are never people."""

from __future__ import annotations

import bz2
import hashlib
import struct
from zipfile import ZipFile

import pandas as pd

from .contrasts import CORE, IDENTITY, SUBS
from .io import report, require, source, table
from .lesions import data

COLUMNS = ["ensembl", "gene", "tissue", "cell_type", "level", "reliability"]
LEVELS = ["Not detected", "Low", "Medium", "High"]
TYPES = {
    "cells in endometrial stroma": "uterine stroma",
    "glandular cells": "uterine glands",
    "ovarian stroma cells": "ovarian stroma",
    "follicle cells": "ovarian follicle",
}
V25_HASH = "15b2d909d979ba3a39e83177c1d5e062f54330d663428e5058df576d46bbd053"


def hpa25():
    """Read only a checksum-locked six-column ASCII table from this XDR file.

    Avoid loading other tables into memory. No R expressions run. The subset digest
    comes from the independent rdata.read_rda decoder in verify_staining.py.
    This is not a general R reader. Any change to the object must fail closed.
    """
    raw = bz2.decompress(source("hpa25.rda").read_bytes())
    n = 1199675
    marker = struct.pack(">II", 16, n)
    require(
        raw.startswith(b"RDX3\nX\n")
        and b"hpa_histology_data" in raw[:100]
        and b"25.1" in raw[-500:]
        and raw.count(marker) == 6,
        "Review R data format",
    )
    offset = raw.index(marker)
    values = {}
    # The archive contains six STRSXPs with literal ASCII CHARSXP entries.
    header = struct.Struct(">II")
    for field in COLUMNS:
        require(raw[offset : offset + 8] == marker, "Bad string vector")
        offset += 8
        intern = {}
        parts = []
        for _ in range(n):
            tag, length = header.unpack_from(raw, offset)
            if tag != 262153 or length > 250:
                raise ValueError("Changed string encoding")
            offset += 8
            token = raw[offset : offset + length]
            if token not in intern:
                intern[token] = token.decode("ascii")
            parts.append(intern[token])
            offset += length
        values[field] = parts
    require(
        all(c.encode() in raw[offset : offset + 170] for c in COLUMNS),
        "Column names changed",
    )
    a = pd.DataFrame(values)
    d = a[a.tissue.isin(["Endometrium", "Ovary"])].copy()
    digest = hashlib.sha256(
        d.to_csv(sep="\t", index=False, lineterminator="\n").encode()
    ).hexdigest()
    require(digest == V25_HASH, "Reference decoder mismatch")
    return d


def old(key):
    if key.endswith(".zip"):
        with ZipFile(source(key)) as z:
            require(
                z.namelist() == ["normal_tissue.tsv"]
                and z.infolist()[0].file_size < 90_000_000,
                "Unexpected archive",
            )
    blocks = []
    for b in pd.read_csv(source(key), sep="\t", keep_default_na=False, chunksize=80000):
        require(
            b.columns.tolist()
            == ["Gene", "Gene name", "Tissue", "Cell type", "Level", "Reliability"],
            "Unexpected staining file",
        )
        b.columns = COLUMNS
        blocks.append(
            b[b.tissue.isin(["ovary", "endometrium", "endometrium 1", "endometrium 2"])]
        )
    return pd.concat(blocks, ignore_index=True)


def collapse(raw):
    f = raw[raw.cell_type.isin(TYPES)].copy()
    f["cell"] = f.cell_type.map(TYPES)
    f["code"] = f.level.map({k: i for i, k in enumerate(LEVELS)})
    require(
        f.code.notna().all()
        and f.ensembl.str.fullmatch("ENSG[0-9]+").all()
        and (
            f.cell.str.startswith("ovarian") == f.tissue.str.lower().eq("ovary")
        ).all(),
        "Unexpected tissue annotation",
    )
    z = f.groupby(["ensembl", "cell"], sort=True)
    require(
        z.size().max() <= 2
        and z.gene.nunique().max() == 1
        and z.reliability.nunique().max() == 1,
        "Review tissue category multiplicity",
    )
    return z.agg(
        gene=("gene", "first"),
        reliability=("reliability", "first"),
        entries=("code", "size"),
        minimum=("code", "min"),
        maximum=("code", "max"),
    ).reset_index()


def signatures(s):
    """Match protein levels in normal endometrium without seeing tissue effect sizes."""
    k = s[s.cell.isin(["uterine glands", "uterine stroma"])]
    a = k.pivot(
        index="ensembl",
        columns="cell",
        values=["minimum", "maximum", "entries", "reliability"],
    )
    a = a.dropna()
    complete = (a["entries"] == 2).all(axis=1)
    groups = {}
    for name in SUBS:
        identifier = IDENTITY[name][0]
        for spec, cols in [
            ("same staining", ["minimum", "maximum"]),
            ("same staining and reliability", ["minimum", "maximum", "reliability"]),
        ]:
            select = complete & (a[cols] == a.loc[identifier, cols]).all(axis=1)
            require(select.loc[identifier], "No match to reference")
            groups[(name, spec)] = set(a.index[select])
    return groups


def matched(s, snapshot):
    prot, _, _, _, _, _ = data()
    p = prot.set_index("gene_id")
    for (name, spec), genes in signatures(s).items():
        target = IDENTITY[name][0]
        pool = p.loc[p.index.isin(genes - {v[0] for v in IDENTITY.values()}), "log2FC"]
        require(len(pool) > 0, "Empty staining-matched panel")
        ref = p.loc[target, "log2FC"]
        yield {
            "snapshot": snapshot,
            "target": name,
            "matching": spec,
            "available_background": len(pool),
            "target_fold": 2**ref,
            "background_median_fold": 2 ** pool.median(),
            "background_p25_fold": 2 ** pool.quantile(0.25),
            "background_p75_fold": 2 ** pool.quantile(0.75),
            "background_fraction_lower": (pool < ref).mean(),
            "background_fraction_down": (pool < 0).mean(),
        }


def main():
    contexts = []
    hist = []
    matched_rows = []
    paired = []
    quality = {}
    for snap, key in [
        ("archived 2019 file", "hpa_archive.zip"),
        ("legacy snapshot", "hpa_legacy.tsv"),
        ("HPA 25.1", "hpa25.rda"),
    ]:
        raw = old(key) if key != "hpa25.rda" else hpa25()
        s = collapse(raw)
        quality[snap] = {
            "selected_records": int(s.entries.sum()),
            "gene_cell_pairs": len(s),
            "genes": s.ensembl.nunique(),
        }
        matched_rows.extend(matched(s, snap))
        for cell, h in s.groupby("cell"):
            u = h.set_index("ensembl")
            for gene in CORE:
                gid = IDENTITY[gene][0]
                item = {
                    "snapshot": snap,
                    "gene": gene,
                    "cell": cell,
                    "available": gid in u.index,
                }
                if gid in u.index:
                    r = u.loc[gid]
                    require(r.gene == gene, "Changed target mapping")
                    item.update(
                        entries=r.entries,
                        reliability=r.reliability,
                        minimum=LEVELS[r.minimum],
                        maximum=LEVELS[r.maximum],
                    )
                hist.append(item)
            for group, q in [
                ("all", h),
                ("Approved", h[h.reliability == "Approved"]),
                (
                    "Supported or Enhanced",
                    h[h.reliability.isin(["Supported", "Enhanced"])],
                ),
            ]:
                absent = q.maximum == 0
                contexts.append(
                    {
                        "snapshot": snap,
                        "cell": cell,
                        "reliability": group,
                        "genes": len(q),
                        "all_undetected": absent.sum(),
                        "fraction_all_undetected": absent.mean(),
                        "some_undetected": (q.minimum == 0).sum(),
                    }
                )
        a = s[s.cell == "uterine glands"].set_index("ensembl")
        b = s[s.cell == "uterine stroma"].set_index("ensembl")
        for group in ["all", "Approved", "Supported or Enhanced"]:
            for coverage in (1, 2):
                common = a.index.intersection(b.index)
                g = a.loc[common]
                st = b.loc[common]
                use = (g.entries >= coverage) & (st.entries >= coverage)
                if group != "all":
                    use &= g.reliability.isin(
                        group.split(" or ")
                    ) & st.reliability.isin(group.split(" or "))
                g_all = g.minimum[use] > 0
                st_none = st.maximum[use] == 0
                paired.append(
                    {
                        "snapshot": snap,
                        "reliability": group,
                        "min_entries_per_gene_cell": coverage,
                        "shared_genes": use.sum(),
                        "gland_all_detected": g_all.sum(),
                        "stroma_none_among_these": (g_all & st_none).sum(),
                        "stroma_none_fraction_given_glands": (g_all & st_none).sum()
                        / g_all.sum(),
                    }
                )
    table("staining", hist)
    table("staining_floor", contexts)
    table("staining_paired", paired)
    table("staining_matched", matched_rows)
    report("staining_audit", quality)
