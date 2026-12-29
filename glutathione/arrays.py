"""Read platform-specific probe maps and matched bulk tissue series. No intervention."""

from __future__ import annotations

import csv
import gzip
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

from .io import source

ALIASES = {"CYR61": "CCN1", "CTGF": "CCN2"}


def symbols(x):
    g = str(x).strip()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", g) or g in {"NA", "---", "NULL"}:
        return None
    return ALIASES.get(g, g)


def probe_map(rows, column, check_controls=False):
    probes = {}
    for row in rows:
        key, value = row["ID"], symbols(row[column])
        if check_controls and row["CONTROL_TYPE"] != "FALSE":
            value = None
        if not key:
            raise ValueError("Empty platform probe")
        if key in probes and probes[key] != value:
            value = None
        probes[key] = value
    return {k: v for k, v in probes.items() if v is not None}


def annotation(name):
    def rows(f):
        for line in f:
            if line.rstrip() == "!platform_table_end":
                return
            yield line
        raise ValueError("Truncated platform")

    with gzip.open(source(name), "rt") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                return probe_map(
                    csv.DictReader(rows(f), delimiter="\t", quoting=csv.QUOTE_NONE),
                    "Gene Symbol",
                )
    raise ValueError("Missing platform")


def affy():
    # Only probe identifiers and symbols are used from the third-party GPL96 table.
    col = pd.read_csv(
        source("GSE15852_All_Probes_Paired_limma.csv"),
        usecols=[0, 7],
        dtype=str,
        keep_default_na=False,
    )
    if not col.iloc[:, 0].is_unique or col.columns[1] != "Gene_Symbol":
        raise ValueError("Unexpected platform table")
    gpl96 = dict(zip(col.iloc[:, 0], col.Gene_Symbol.map(symbols), strict=True))
    p, q = annotation("GSE25628_family.soft.gz"), annotation("GSE7305_family.soft.gz")
    ok = {k: v for k, v in gpl96.items() if v and p.get(k) == v and q.get(k) == v}
    return ok, {
        "GPL96_all": len(col),
        "GPL96_single": sum(bool(x) for x in gpl96.values()),
        "agreed_other_platforms": len(ok),
    }


def agilent():
    with source("GPL6480-9577.txt").open(encoding="utf-8-sig") as f:
        data = csv.DictReader(
            (x for x in f if not x.startswith("#")),
            delimiter="\t",
            quoting=csv.QUOTE_NONE,
        )
        p = probe_map(data, "GENE_SYMBOL", True)
    return p, {"GPL6480_single_noncontrol": len(p)}


def pair_meta(reader, ovarian):
    headers = {}
    for line in reader:
        if not line:
            continue
        if line[0] == "!series_matrix_table_begin":
            break
        key = line[0]
        if key in {"!Sample_title", "!Sample_geo_accession", "!Sample_platform_id"}:
            if key in headers:
                raise ValueError("Duplicate header")
            headers[key] = line[1:]
        if key == "!Sample_characteristics_ch1" and ovarian:
            name = line[1].partition(": ")[0]
            if name in [
                "subject id",
                "tissue",
                "menstrual phase",
                "endometrioma severity stage",
            ]:
                prefix = name + ": "
                if name in headers or not all(v.startswith(prefix) for v in line[1:]):
                    raise ValueError("Ambiguous sample annotation")
                headers[name] = [v.removeprefix(prefix).strip() for v in line[1:]]
    samples = headers["!Sample_geo_accession"]
    if (
        not all(samples)
        or len(set(samples)) != len(samples)
        or next(reader) != ["ID_REF", *samples]
        or not all(len(v) == len(samples) for v in headers.values())
    ):
        raise ValueError("Expression matrix ID mismatch")
    if set(headers["!Sample_platform_id"]) != ({"GPL6480"} if ovarian else {"GPL96"}):
        raise ValueError("Unexpected platform")
    pairs = defaultdict(dict)
    for i in range(len(samples)):
        if ovarian:
            key, tissue = headers["subject id"][i], headers["tissue"][i]
            tissue = {"Endometrioma_ectopic": "lesion", "Autologous_eutopic": "lining"}[
                tissue
            ]
        else:
            tissue, key = headers["!Sample_title"][i].split("-")
            tissue = {"Endometriosis": "lesion", "Endometrium": "lining"}[tissue]
        if not key or tissue in pairs[key]:
            raise ValueError("Ambiguous tissue match")
        pairs[key][tissue] = i
    if any(set(d) != {"lesion", "lining"} for d in pairs.values()):
        raise ValueError("Incomplete pairs")
    lesion, uterus = ([d[k] for d in pairs.values()] for k in ["lesion", "lining"])
    info = {"n": len(pairs), "samples": len(samples)}
    if ovarian:
        for column in ["menstrual phase", "endometrioma severity stage"]:
            c = headers[column]
            if not all(
                c[i] and c[i] == c[j] for i, j in zip(lesion, uterus, strict=True)
            ):
                raise ValueError("Phase or severity metadata disagree")
            info[column] = dict(Counter(c[i] for i in lesion))
    phase = [headers["menstrual phase"][i] for i in lesion] if ovarian else []
    return lesion, uterus, info, phase


def load_arms(ovarian, audit_probes=None):
    if ovarian:
        probes, platform = agilent()
        path = source("GSE37837_series_matrix.txt.gz")
    else:
        probes, platform = affy()
        path = source("GSE11691_series_matrix.txt.gz")
    values, seen = defaultdict(list), set()
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        lesion, uterus, info, phase = pair_meta(reader, ovarian)
        for row in reader:
            if not row:
                continue
            if row[0] == "!series_matrix_table_end":
                break
            key = row[0]
            if not key or key in seen or len(row) != info["samples"] + 1:
                raise ValueError("Invalid array input")
            seen.add(key)
            if key in probes:
                x = np.array(row[1:], dtype=float)
                if not np.isfinite(x).all() or (not ovarian and (x < 0).any()):
                    raise ValueError("Bad mapped probe")
                values[probes[key]].append(x if ovarian else np.log2(1 + x))
        else:
            raise ValueError("Truncated series matrix")
    if audit_probes is not None:
        for gene in list(audit_probes):
            audit_probes[gene] = [x[lesion] - x[uterus] for x in values.get(gene, [])]
    cols = sorted(values)
    mat = np.column_stack([np.median(values[k], axis=0) for k in cols])
    n = 18 if ovarian else 9
    if info["n"] != n or mat.shape[1] < 8000:
        raise ValueError("Coverage error")
    return (
        pd.DataFrame(mat[lesion], columns=cols),
        pd.DataFrame(mat[uterus], columns=cols),
        np.asarray(phase),
        info
        | platform
        | {
            "array_probes": len(seen),
            "genes": len(cols),
            "matched_probes": sum(map(len, values.values())),
        },
    )
