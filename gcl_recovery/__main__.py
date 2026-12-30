"""Reproduce the aggregate results. Run this module from the repository root."""

import argparse

from . import (
    capacity,
    compartments,
    controls,
    evidence,
    examples,
    follicular,
    lesions,
    metabolites,
    mixing,
    observations,
    phase,
    screen,
    specificity,
    staining,
    withdrawal,
)
from .io import verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch", action="store_true", help="Download any missing pinned public inputs"
    )
    parser.add_argument(
        "--texts",
        action="store_true",
        help="Also reproduce the optional article and metabolite study triage",
    )
    args = parser.parse_args()
    count = verify(args.fetch)
    print(f"Verified {count} pinned inputs", flush=True)
    for module in [
        lesions,
        compartments,
        mixing,
        staining,
        controls,
        specificity,
        phase,
        withdrawal,
        follicular,
        observations,
        capacity,
        examples,
    ]:
        print(module.__name__, flush=True)
        module.main()
    print("Scanning archive snapshots", flush=True)
    pools = screen.main()
    evidence.main(pools)
    if args.texts:
        print("Screening additional text snapshots and study headers", flush=True)
        screen.extra(args.fetch)
        print("Screening metabolomics catalogs", flush=True)
        metabolites.main(args.fetch)
    print("Completed. The two human lesion recovery rates remain unresolved.")


if __name__ == "__main__":
    main()
