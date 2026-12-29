"""Recompute the two-arm glutathione analysis from the pinned public inputs."""

import argparse
import importlib
import os
import sys

CORE = (
    "balance",
    "tissue",
    "site",
    "cultures",
    "reference",
    "cells",
    "bulk",
    "reproductive",
    "validation",
    "multilayer",
    "stress",
    "tracer",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="download missing files after reviewing sources and terms",
    )
    parser.add_argument(
        "--screen",
        action="store_true",
        help="also check and rebuild the bounded literature screen",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="verify inputs and analysis notes, leave outputs alone",
    )
    args = parser.parse_args()
    for k in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[k] = "1"
    from .io import verify

    groups = ("main", "screen") if args.screen else ("main",)
    n = verify(args.fetch, groups)
    print(f"Verified {n} input files and six analysis notes.", flush=True)
    if args.verify_only:
        return
    for name in CORE + (("literature",) if args.screen else ()):
        print(f"Running {name}", flush=True)
        importlib.import_module("." + name, package=__package__).main()
    print("Aggregate outputs written to glutathione/results/.")
    if not args.screen:
        print("Archive results left unchanged. Use --screen to reproduce them.")


if __name__ == "__main__":
    sys.exit(main())
