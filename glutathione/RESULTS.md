# Result guide

[Research summary](README.md) · [Interpretation and equations](METHODS.md) · [Source attribution](SOURCES.md) · [Earlier findings](EARLIER.md)

The 64 files in [results](results/) contain aggregate statistics, coverage audits, study identifiers and mathematical examples. TSV files are tab-delimited. `NA` means unavailable or inapplicable. Empty evidence is never evidence of safety. JSON files preserve the distinction between missing (`null`), zero and false.

## Human evidence

| Question | Tables and checks |
|---|---|
| Do both paired lesion types change in the same direction? | [Study design](results/tissue_design.tsv) · [genes](results/tissue_genes.tsv) · [summaries](results/tissue_scores.tsv) · [uncertainty](results/tissue_uncertainty.tsv) · [joint direction](results/tissue_conjunction.tsv) |
| Do other cells at those sites show similar changes? | [Other cell groups](results/site_scores.tsv) · [individual genes](results/site_genes.tsv) |
| What changes with control selection or pooling? | [Pooled measurements](results/pooled_genes.tsv) · [changes](results/pooled_scores.tsv) · [same-cell bounds](results/detection_bounds.tsv) · [secondary analyses](results/additional_scores.tsv) · [genes](results/additional_genes.tsv) |
| Can the joint result be checked in paired spatial regions? | [Detection limits](results/spatial_visibility.tsv) · [decision](results/spatial_check.json) |
| Does the culture finding depend on preprocessing? | [Design](results/culture_check.json) · [genes](results/culture_genes.tsv) · [all scores and tests](results/culture_scores.tsv) · [other scales](results/culture_scales.tsv) |
| What do whole tissues show? | [Audit](results/bulk_design.json) · [genes](results/bulk_genes.tsv) · [interpretable scales](results/bulk_scores.tsv) · [pairs](results/bulk_pairs.tsv) |
| Does the pattern occur in pathology-negative uterine tissue? | [GSE51981 design](results/reference_design.json) · [genes](results/reference_genes.tsv) · [exact enumeration](results/reference_results.tsv) · [sensitivity](results/reference_sensitivity.tsv) |
| How does the uterine lining change with its state? | [GSE4888](results/cycle_scores.tsv) · [genes](results/cycle_genes.tsv) · [stromal phase](results/stromal_phase.tsv) · [genes](results/stromal_phase_genes.tsv) · [GSE171507 cultures](results/uterine_cultures.tsv) · [time series](results/uterine_time.tsv) · [summary](results/uterine_time_scores.tsv) |
| What is seen in granulosa cells? | [Design](results/granulosa_check.json) · [coverage](results/granulosa_coverage.tsv) · [genes](results/granulosa_genes.tsv) · [tests](results/granulosa_scores.tsv) · [normalizations](results/granulosa_scales.tsv) |
| Are the proteins or RNA present in ovarian cells and eggs? | [Ovary coverage](results/ovary_coverage.tsv) · [genes](results/ovary_genes.tsv) · [within-study contrasts](results/ovary_matched.tsv) · [eggs](results/egg_coverage.tsv) · [egg markers](results/egg_genes.tsv) |

## Model and archive checks

| Question | Tables and checks |
|---|---|
| Can levels identify separate rates? | [Assumptions](results/identification.json) · [artificial trajectories](results/mathematical_witnesses.tsv) · [mathematical ranges](results/mathematical_ranges.tsv) |
| Do the isotope peak pairs contain a labeling signal? | [Candidates](results/tracer_candidates.tsv) · [fractions](results/tracer_pair_fractions.tsv) |
| Does expression track fitness in unrelated human models? | [Recorded coverage](results/model_check.json) · [correlations](results/model_correlations.tsv) · [within-group results](results/model_within_lineage.tsv) · [lineage detail](results/model_lineages.tsv) · [omissions](results/model_omissions.tsv) · [prediction](results/model_prediction.tsv) |
| Does measuring protein or metabolite abundance resolve that question? | [Overlap](results/protein_check.json) · [correlations](results/protein_correlations.tsv) · [prediction](results/protein_prediction.tsv) · [metabolite comparison](results/metabolite_background.tsv) |
| Do components and nonlinear models change the picture? | [Single components](results/component_check.tsv) · [features and parameters](results/nonlinear_design.json) · [all comparisons](results/nonlinear_check.tsv) |
| Which publications and deposits were assessed? | [26 selected records](results/evidence.tsv) · [screen counts](results/archive_counts.json) · [keyword flags](results/archive_leads.tsv) · [GitHub searches](discovery.json) |

## Field definitions

- In expression tables `S` is the mean of GCLC and GSS log2 changes, `R` is the GSR change, and `B` is the difference R minus S. The corresponding `ratio_` columns exponentiate those changes. `B_vs_GCLC` uses GCLC alone as the production reference. `B_two_min` through `B_three_max` are bounds across weightings. `envelope_low` and `envelope_high` are conditional uncertainty ranges on the log2 scale.
- `p_abs` counts assignments at least as extreme by absolute value. `p_two_tails` doubles the smaller inclusive tail. `holm_` uses Holm adjustment over three summaries. Gene-level source corrections use separate families. Omission ranges show sensitivity to individual observations or groups. They are not confidence intervals.
- A positive `DS`, `DR` or `DB` denotes a larger growth cost for the comparison defined in [Methods](METHODS.md). `P_` refers to relative protein measurement. The regression output `one_minus_mse_ratio` is the fractional reduction in mean squared error relative to a training-mean predictor. Negative values mean worse performance. `cluster_low` and `cluster_high` are bootstrap limits. `scope` denotes the inclusion or exclusion of blood lineages.
- `above_limit` counts spatial segments, `donor_codes` counts source groups within study, and `n_eggs` counts egg profiles. A positive mean for each of three markers in a group does not ensure all three occur in a single cell.
- `artificial=True` labels every rate example. Numeric entries are illustrative. A missing upper limit in [the ranges](results/mathematical_ranges.tsv) with `unbounded=True` means the constraints allow arbitrarily large values. No clinical units are assigned.

## Presentation and inspection

The [HTML report](glutathione.html) is a standalone file. Open a downloaded copy in a modern browser with JavaScript enabled. Its controls, table generation and calculations run locally. Only study links require a network connection. The [four-page PDF](glutathione.pdf) contains fixed primary comparisons. Previous reports in [earlier](earlier/) are archived outputs.

Regenerate from the repository root with `python -m glutathione.build_report`. The builder uses only the standard library. To generate the PDF, use ReportLab 4.4.9 plus Open Sans regular and bold and Noto Serif regular installed under `/usr/share/fonts/truetype` or the corresponding folders under `GSH_FONT_ROOT`. Run `python -m glutathione.brief`. The optional local check `python -m glutathione.check_report` uses Python Playwright and a Chromium executable on the path. It checks all 11 comparisons with four production definitions, the prediction table under 16 choices, four rate examples, all 26 records and six viewport widths. No network connection is needed to inspect the downloaded report.

The separate [input manifest](sources.json) covers the public data copies. To check the released files before editing or rerunning, use `cd glutathione && sha256sum -c CHECKSUMS.sha256`.
