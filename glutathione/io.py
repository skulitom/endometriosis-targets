"""Pinned sources, safe input checks, aggregate outputs. No external code is run."""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / "data" / "upstream" / "glutathione"
OUT = HERE / "results"
SNAP = json.loads((HERE / "sources.json").read_text("utf-8"))


def sha(file):
    with Path(file).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(path, m):
    if path.stat().st_size != m["bytes"] or sha(path) != m["sha256"]:
        raise ValueError(f"Failed size or checksum verification for {path.name}")


def validate(key):
    m = SNAP[key]
    url = m["url"]
    if not (
        re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9._-]*", key)
        and re.fullmatch(
            r"https://raw\.githubusercontent\.com/[\w.-]+/[\w.-]+/[0-9a-f]{40}/[\w/%.\-~+()]+",
            url,
        )
        and ".." not in unquote(url).split("/")
        and re.fullmatch(r"[0-9a-f]{64}", m["sha256"])
        and 0 < m["bytes"] <= 150_000_000
    ):
        raise ValueError(f"Unexpected snapshot entry {key}")
    return m


@cache
def source(key):
    m = validate(key)
    f = CACHE / key
    if not f.is_file():
        raise FileNotFoundError(
            f"{key} missing. Run python -m glutathione --fetch first."
        )
    check(f, m)
    return f


def fetch(key):
    m = validate(key)
    CACHE.mkdir(parents=True, exist_ok=True)
    dest = CACHE / key
    if not dest.exists():
        # Do not overwrite an existing mismatched snapshot.
        with tempfile.TemporaryDirectory(dir=CACHE) as td:
            p = Path(td) / key
            subprocess.run(
                [
                    "curl",
                    "--fail",
                    "--silent",
                    "--show-error",
                    "--proto",
                    "=https",
                    "--max-filesize",
                    str(m["bytes"]),
                    "--max-time",
                    "240",
                    "--retry",
                    "3",
                    "--output",
                    str(p),
                    m["url"],
                ],
                check=True,
            )
            check(p, m)
            os.replace(p, dest)
    return source(key)


def verify(download=False, groups=("main",)):
    for plan in ("PLAN", "VALIDATION", "FOLLOWUP", "REFERENCE", "CELLS", "STRESS"):
        if sha(HERE / f"{plan}.md") != (HERE / f"{plan}.sha256").read_text().split()[0]:
            raise ValueError("Analysis note changed")
    keys = [k for k, m in SNAP.items() if m["group"] in groups]
    with ThreadPoolExecutor(max_workers=4) as workers:
        list(workers.map(fetch if download else source, keys))
    return len(keys)


def expect(key, *parts):
    txt = source(key).read_text(encoding="utf-8")
    if not all(a in txt for a in parts):
        raise ValueError(f"Check method and source version for {key}")


def table(stem, rows):
    df = pd.DataFrame(rows)
    if (
        df.empty
        or not df.columns.is_unique
        or np.isinf(df.select_dtypes("number")).any(axis=None)
    ):
        raise ValueError(f"Empty, duplicate-column or non-finite results in {stem}")
    OUT.mkdir(exist_ok=True)
    df.to_csv(
        OUT / (stem + ".tsv"),
        sep="\t",
        index=False,
        lineterminator="\n",
        float_format="%.9g",
        na_rep="NA",
    )
    return df


def plain(o):
    if isinstance(o, np.generic):
        return o.item()
    raise TypeError(type(o).__name__)


def report(stem, results):
    OUT.mkdir(exist_ok=True)
    (OUT / (stem + ".json")).write_text(
        json.dumps(
            results,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
            indent=2,
            default=plain,
        )
        + "\n",
        encoding="utf-8",
    )
