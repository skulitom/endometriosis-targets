"""Read only pinned public data and verify prior shared inputs before reuse."""

from __future__ import annotations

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

from glutathione import io as prior

HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / "data" / "upstream" / "gcl_recovery"
OUT = HERE / "results"
SNAP = json.loads((HERE / "sources.json").read_text())
REUSE = json.loads((HERE / "reuse.json").read_text())
CORE_KEYS = tuple(SNAP)
POOL_PINS = json.loads((HERE / "pool_sources.json").read_text())
CONTEXT_PINS = json.loads((HERE / "context_sources.json").read_text())
EPITHELIAL_PINS = json.loads((HERE / "epithelial_sources.json").read_text())
DONOR_PINS = json.loads((HERE / "donor_sources.json").read_text())
SDRF_PINS = json.loads((HERE / "sdrf_sources.json").read_text())
REGISTRY_PINS = json.loads((HERE / "registry_sources.json").read_text())
for pins in (
    POOL_PINS,
    CONTEXT_PINS,
    EPITHELIAL_PINS,
    DONOR_PINS,
    {"added": SDRF_PINS},
    {"added": REGISTRY_PINS},
):
    if SNAP.keys() & pins["added"].keys():
        raise ValueError("Duplicate input key")
    SNAP.update(pins["added"])


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def verify_note(stem):
    require(
        prior.sha(HERE / f"{stem}.md")
        == (HERE / f"{stem}.sha256").read_text().split()[0],
        f"Check analysis note {stem}",
    )


def pin(key):
    d = SNAP[key]
    require(
        re.fullmatch(r"[\w][\w.\-]*", key)
        and re.fullmatch(
            r"https://raw\.githubusercontent\.com/[\w.\-]+/[\w.\-]+/[0-9a-f]{40}/[\w/%.\-~+()]+",
            d["url"],
        )
        and ".." not in unquote(d["url"]).split("/")
        and re.fullmatch("[0-9a-f]{64}", d["sha256"])
        and 0 < d["bytes"] < 150_000_000,
        f"Bad source pin for {key}",
    )
    return d


@cache
def source(key):
    d = pin(key)
    p = CACHE / key
    if not p.is_file():
        module = {
            "pool": "gcl_recovery.pool_check",
            "context": "gcl_recovery.context_check",
            "epithelium": "gcl_recovery.epithelium",
            "donor": "gcl_recovery.donor_check",
            "SDRF": "gcl_recovery.sdrf",
            "registry": "gcl_recovery.registry",
        }.get(d.get("group"), "gcl_recovery")
        raise FileNotFoundError(f"Missing {key}. Use python -m {module} --fetch")
    prior.check(p, d)
    return p


def fetch(key):
    d = pin(key)
    CACHE.mkdir(parents=True, exist_ok=True)
    if not (CACHE / key).exists():
        with tempfile.TemporaryDirectory(dir=CACHE) as temp:
            tmp = Path(temp) / key
            subprocess.run(
                [
                    "curl",
                    "-q",
                    "--silent",
                    "--show-error",
                    "--fail",
                    "--proto",
                    "=https",
                    "--retry",
                    "3",
                    "--max-time",
                    "240",
                    "--max-filesize",
                    str(d["bytes"]),
                    *(["--range", "0-8191"] if d.get("group") == "header" else []),
                    "--output",
                    str(tmp),
                    d["url"],
                ],
                check=True,
            )
            prior.check(tmp, d)
            os.replace(tmp, CACHE / key)
    return source(key)


def verify(download=False):
    for f in ("PLAN", "FOLLOWUP", "MIXING", "CONTEXT", "TIMED"):
        verify_note(f)
    for key, digest in REUSE.items():
        require(
            prior.validate(key)["sha256"] == digest,
            f"Upstream version changed for {key}",
        )
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch if download else source, CORE_KEYS))
        list(pool.map(prior.fetch if download else prior.source, REUSE))
    return len(REUSE) + len(CORE_KEYS)


def expect(key, *phrases):
    s = source(key).read_text(encoding="utf8")
    require(all(p in s for p in phrases), f"Review provenance of {key}")


def table(stem, rows):
    df = pd.DataFrame(rows)
    require(
        not df.empty
        and df.columns.is_unique
        and not np.isinf(df.select_dtypes("number")).any(axis=None),
        f"Bad table {stem}",
    )
    OUT.mkdir(exist_ok=True)
    df.to_csv(
        OUT / (stem + ".tsv"),
        sep="\t",
        encoding="utf8",
        index=False,
        lineterminator="\n",
        float_format="%.9g",
        na_rep="NA",
    )
    return df


def report(stem, contents):
    OUT.mkdir(exist_ok=True)
    (OUT / (stem + ".json")).write_text(
        json.dumps(
            contents,
            indent=2,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
            default=prior.plain,
        )
        + "\n",
        encoding="utf8",
    )
