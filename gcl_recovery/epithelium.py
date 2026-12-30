"""Reference changes and cell-state measurements in human uterine epithelium.

This deliberately never maps organoid states to lesion cells or RNA to flux.
"""

import argparse
import re
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from urllib.parse import unquote

import numpy as np
import pandas as pd

from . import withdrawal
from .cellmix import proportions
from .contrasts import CORE
from .io import (
    EPITHELIAL_PINS,
    expect,
    fetch,
    pin,
    report,
    require,
    source,
    table,
    verify_note,
)


def verify(download):
    verify_note("EPITHELIAL_NOTE")
    for key, sha in EPITHELIAL_PINS["core"].items():
        require(pin(key)["sha256"] == sha, "Changed IVMC bulk input")
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(
            pool.map(
                fetch if download else source,
                [*EPITHELIAL_PINS["core"], *EPITHELIAL_PINS["added"]],
            )
        )


def references():
    lines = withdrawal.study_design()
    v = [withdrawal.read(f"tp{j}")[0].logFC for j in range(7)]
    y = pd.concat(v, axis=1)
    a = withdrawal.recover_contrasts(y, reference=0)
    b = withdrawal.recover_contrasts(y, reference=1)
    require(np.max(np.abs(a - a[:, [1]] - b)) < 1e-10, "Reference translation failed")
    am = pd.DataFrame(a, index=y.index)
    bm = pd.DataFrame(b, index=y.index)
    prior = withdrawal.read("3A")[0]
    delta = withdrawal.read("3C")[0]
    match = prior.logCPM - delta.logCPM
    require(match.notna().all() and match.abs().max() < 1e-9, "Check full-model fit")
    out = []
    for gene in CORE:
        pre = prior.at[gene, "logFC"]
        change = delta.at[gene, "logFC"]
        for j, label in enumerate(withdrawal.STAGES[:4]):
            out.append(
                {
                    "gene": gene,
                    "lines": lines,
                    "stage": j,
                    "label": label,
                    "pre_differentiation_ref": 2 ** am.at[gene, j],
                    "P4_ref": 2 ** bm.at[gene, j],
                    "parallel_ref": {1: 2**pre, 3: 2 ** (pre + change)}.get(j),
                    "parallel_change_ratio": 2**change if j == 3 else None,
                    "parallel_change_BH": delta.at[gene, "FDR"] if j == 3 else None,
                }
            )
    table("epi_reference", out)
    context = pd.DataFrame(
        {"mean": prior.logCPM, "prior": prior.logFC, "change": delta.logFC}
    )
    table("epi_background", background(context))


def background(frame):
    """Match on both reported starting contrast and logCPM, then count lower changes."""
    bg = frame.drop(index=CORE)
    require(
        frame.index.is_unique and np.isfinite(frame).all(axis=None) and len(bg) > 0,
        "Check background coverage",
    )
    results = []
    for gene in CORE:
        target = frame.loc[gene]
        dist = (bg[["prior", "mean"]] - target[["prior", "mean"]]).abs().max(axis=1)
        for width in [None, 0.25, 0.5, 1.0]:
            v = bg.change if width is None else bg.loc[dist <= width, "change"]
            results.append(
                {
                    "gene": gene,
                    "logCPM": target["mean"],
                    "initial_log2": target.prior,
                    "change_log2": target.change,
                    "tolerance_both_log2": width,
                    "other_genes": len(v),
                    "more_negative": int((v < target.change).sum()),
                    "ties": int((v == target.change).sum()),
                    "percent_more_negative": 100 * (v < target.change).mean()
                    if len(v)
                    else None,
                    "background_median_log2": v.median() if len(v) else None,
                }
            )
    return results


def labels(panel):
    require(panel in {"organoid", "atlas"}, "Unknown analysis")
    method = "IV_sc_0_qmd.txt" if panel == "organoid" else "IV_epi_method.txt"
    r = source(method).read_text()
    section = r.split("clust_annot <- stack(", 1)[1].split("dat$", 1)[0]
    states = re.findall(r'"([^"]+)"\s*=', section)
    ttest = r.split("ptts <- pairwiseTTests(", 1)[1].split(")", 1)[0]
    expected = 16 if panel == "organoid" else 14
    require(
        len(states) == len(set(states)) == expected
        and 'direction = "up"' in ttest
        and "subset.row = genes_to_test" in ttest,
        "Check cluster definitions",
    )
    if panel == "organoid":
        expect(method, "dat <- logNormCounts(dat)", 'clc <- "leiden_res0.125_annot"')
        require("block" not in ttest, "Check organoid blocking")
    else:
        expect(method, 'blockvar <- "sample"', 'clc <- "leiden_res0.4_annot"')
        require("block = dat[[blockvar]]" in ttest, "Check atlas blocking")
    return states


def get_matrix(panel, states):
    files = {
        v["state"]: k
        for k, v in EPITHELIAL_PINS["added"].items()
        if v.get("panel") == panel
    }
    require(set(files) == set(states), "Mismatch in state names")
    columns = {s: "logFC." + re.sub(r"[^a-zA-Z0-9.]", ".", s) for s in states}
    genes = None
    matrices = []
    for state in states:
        f = files[state]
        url = unquote(pin(f)["url"])
        require(
            url.endswith("_cluster_" + state + "_markers.txt")
            and (
                "scRNAseq_timecourse/"
                if panel == "organoid"
                else "scRNAseq_invivo_endometrium_epithelial_cell_atlas/"
            )
            in url,
            "Wrong marker file",
        )
        frame = pd.read_csv(
            source(f), sep="\t", keep_default_na=False, na_values=["NA"]
        ).set_index("gene")
        require(
            frame.index.is_unique
            and frame.index.notna().all()
            and list(frame.columns)
            == ["p.value", "FDR", "summary.logFC"]
            + [columns[s] for s in states if s != state],
            "Wrong comparison order or duplicated genes",
        )
        if genes is None:
            genes = frame.index.sort_values()
        require(genes.equals(frame.index.sort_values()), "Inconsistent marker universe")
        frame[columns[state]] = 0.0
        matrices.append(frame.loc[genes, list(columns.values())].to_numpy(dtype=float))
    cube = np.stack(matrices, axis=1)
    require(
        set(CORE).issubset(genes) and not np.isinf(cube).any(), "Check marker genes"
    )
    return cube, genes


def check_matrix(cube, is_organoid):
    n = cube.shape[1]
    require(
        cube.ndim == 3
        and cube.shape[2] == n
        and n > 1
        and (np.diagonal(cube, axis1=1, axis2=2) == 0).all(),
        "Check contrasts",
    )
    rev = cube.transpose(0, 2, 1)
    error = np.nanmax(np.abs(cube + rev))
    require(
        np.array_equal(np.isnan(cube), np.isnan(rev)) and error < 1e-10,
        "Asymmetric cell-state comparisons",
    )
    maxdiff = None
    if is_organoid:
        # Only unblocked pairwise differences should be differences of fixed means.
        expected = cube[:, :, [0]] + cube[:, [0], :]
        maxdiff = np.nanmax(np.abs(cube - expected))
        require(np.isfinite(cube).all() and maxdiff < 1e-9, "Unexplained nonadditivity")
    return {
        "genes": len(cube),
        "states": n,
        "all_gene_missing_unordered_entries": int(np.isnan(cube).sum() // 2),
        "max_reciprocal_error": error,
        "max_additivity_error_unblocked": maxdiff,
    }


def summarize_pairs(panel, states, q):
    out = []
    for i, j in combinations(range(len(states)), 2):
        diff = dict(zip(CORE, q[:, i, j], strict=True))
        c, m = diff["GCLC"], diff["GCLM"]
        direction = (
            "unavailable"
            if not np.isfinite([c, m]).all()
            else "opposed"
            if c * m < 0
            else "same"
            if c * m > 0
            else "tie"
        )
        out.append(
            {
                "panel": panel,
                "left": states[i],
                "right": states[j],
                "GCL_directions": direction,
                **diff,
            }
        )
    return out


def state_analysis():
    audit = {}
    out = []
    counts = []
    omissions = []
    for panel in ("organoid", "atlas"):
        states = labels(panel)
        cube, genes = get_matrix(panel, states)
        audit[panel] = check_matrix(cube, panel == "organoid")
        selected = cube[genes.get_indexer(CORE)]
        pairs = summarize_pairs(panel, states, selected)
        out.extend(pairs)
        df = pd.DataFrame(pairs)
        valid = df.GCL_directions.isin(["opposed", "same"])
        for gap in [0, 0.05, 0.1, 0.2]:
            flag = valid & df.GCLC.abs().ge(gap) & df.GCLM.abs().ge(gap)
            counts.append(
                {
                    "panel": panel,
                    "minimum_absolute_difference_both_genes": gap,
                    "all_pairs": len(df),
                    "unavailable": int(df.GCL_directions.eq("unavailable").sum()),
                    "ties": int(df.GCL_directions.eq("tie").sum()),
                    "eligible": int(flag.sum()),
                    "opposed": int((flag & df.GCL_directions.eq("opposed")).sum()),
                    "same": int((flag & df.GCL_directions.eq("same")).sum()),
                }
            )
            for omitted in states:
                keep = flag & df.left.ne(omitted) & df.right.ne(omitted)
                omissions.append(
                    {
                        "panel": panel,
                        "omitted": omitted,
                        "minimum_absolute_difference_both_genes": gap,
                        "remaining": int(keep.sum()),
                        "opposed": int((keep & df.GCL_directions.eq("opposed")).sum()),
                        "same": int((keep & df.GCL_directions.eq("same")).sum()),
                    }
                )
    table("epi_leave_one_out", omissions)
    table("epi_pairs", out)
    table("epi_directions", counts)
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch", action="store_true", help="Download missing pinned sources"
    )
    args = parser.parse_args()
    verify(args.fetch)
    references()
    audit = state_analysis()

    audit["abundance"] = proportions(labels("organoid"))
    report("epi_audit", audit)
    print("Rebuilt epithelial reference, cell-state and abundance checks.")


if __name__ == "__main__":
    main()
