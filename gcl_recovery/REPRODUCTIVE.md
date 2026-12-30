# What happens after withdrawal in a human uterine model?

[Study summary](README.md) · [Methods](METHODS.md) · [Sources](SOURCES.md) · [Decisions about timed data](TIMED.md) · [Decisions about tissue comparisons](CONTEXT.md)

**The clearest timing result comes from the uterine lining.** After hormone withdrawal in six human endometrial epithelial organoid lines, estimated RNA for both parts of GCL fell by about half. The starting levels were elevated. By 48 hours, both point estimates were still above the parallel no-hormone comparison. Falling from a high starting level is different from failing to recover a depleted glutathione pool.

This [2026 study by Nikolakopoulou et al.](https://doi.org/10.1016/j.stem.2026.04.005) modeled menstruation and regeneration. It offers a way to check the interpretation of a withdrawal signal in real human uterine cells. It did not provide withdrawal of a ferroptotic stress in lesions, confirm healthy status for our comparison, or report glutathione kinetics in the files analyzed.

## 1. Separate the starting point from what changed

These estimates use the same six organoid lines at different stages. The first two columns compare each stage with the preceding progesterone-differentiated stage (P4) in the hormone schedule. The last three columns use the authors’ wider model with parallel cultures.

| RNA | 24 h / P4 | 48 h / P4 | P4 / parallel | Change to 48 h relative to parallel change | 48 h / parallel |
|---|---:|---:|---:|---:|---:|
| GCLC, catalytic part | 0.488× | 0.472× | 2.808× | **0.449×** | 1.261× |
| GCLM, modifier | 0.528× | 0.438× | 3.551× | 0.513× | 1.823× |
| GSS, next synthetic step | 1.114× | 1.161× | 0.945× | 1.001× | 0.946× |
| GSR, recycling | 0.957× | 0.910× | 1.337× | 0.842× | 1.126× |
| GPX4, lipid peroxide defense | 0.877× | 0.830× | 2.183× | 0.774× | 1.690× |

For GCLC, the ratio of changes to 48 h had a source-adjusted p value of 0.00249. For GCLM it was 0.226. The paper’s plot filter also required an absolute log2 change greater than 2. Neither passed both plot criteria. **The p values apply to the relative changes, not to the final levels.** The last column is calculated. In particular the data available here cannot establish that the final GCLC level differs from parallel cultures. These estimates describe the model average. The individual changes in each line are unavailable.

- [Stages and time points](results/organoid_stages.tsv) come from the [seven S1E tables](https://github.com/fmicompbio/IVMC-protocol/tree/829e5176db42b718facd709bb82d5362a74a4b01/bulkRNAseq_timecourse/paper_tables_IVMC). The authors compared **each stage with the average of the other six** on the log scale. The original estimate at stage $j$ is $b_j=z_j-\sum_{k\ne j}z_k/6$. Therefore $z_j-z_1=(6/7)(b_j-b_1)$. This identity recovers differences of fitted log2 levels while leaving the absolute scale unknown. The reconstructed contrasts match all 16,451 genes within $10^{-10}$. The original adjusted p values do not test those pairwise differences.
- [Parallel comparisons](results/organoid_control.tsv) use S3A and S3C. Both use the same donor-and-condition model fitted to the larger set. S3A compares `tp1_NB_H` with `tp1_NB_NH`. The prose heading appears inconsistent about breakdown, so we followed the explicit [source model](https://github.com/fmicompbio/IVMC-protocol/blob/829e5176db42b718facd709bb82d5362a74a4b01/bulkRNAseq_timecourse/IVMC_analysis_and_plots_for_paper.qmd). S3C subtracts the no-hormone 48 h change from the hormone-schedule 48 h change, both before breakdown. Adding S3A and S3C on their log2 scale gives the 48 h contrast. No standard error for their sum was available. Do not substitute the first two columns for the fourth.
- [Design checks](results/organoid_check.json) verify six donor codes with 19 conditions each, including seven stages per line for the narrower fit. These 114 and 42 profiles overlap. The investigators fitted edgeR quasi-likelihood models using raw counts with expression filtering, normalization and donor terms. Here we audited contrasts, gene alignment, common logCPM within model, figure labels and all adjusted p values. We did not refit raw counts. Time comparisons after breakdown or new hormone schedules are retained separately. There is no time-matched 24-hour change contrast in the selected public tables.

This provides a reason to require time-matched uterine comparators and record endocrine state in any interpretation of antioxidant recovery. It does not tell us if either human lesion class is slower.

## 2. Check ovarian evidence at the level actually measured

[MTBLS8621](https://www.ebi.ac.uk/metabolights/MTBLS8621) profiles fluid collected around an egg during IVF. The 19 ovarian endometriosis profiles and 23 controls with male or tubal factor infertility are separate clinical groups. Ten quality-control entries were kept outside the comparison. One feature is assigned to **γ-glutamylcysteine**, the immediate product of GCL. It is extracellular and its identification is tentative.

| Same feature in 42 fluid profiles | Endometriosis / control | Approximate 95% range for geometric ratio |
|---|---:|---:|
| Geometric means of reported signals | 0.969× | 0.349–2.693 |
| Geometric means after median-ratio scaling | 1.006× | 0.322–3.146 |
| Geometric means after total-signal scaling | 0.995× | 0.350–2.827 |
| Medians of reported signals | 0.777× | — |
| Arithmetic means of reported signals | 1.618× | — |

The two largest signals contributed 49% of the case total and 46% of the control total. A case had the higher signal in about 43% of cross-group comparisons with half weight for ties. Omitting individual profiles moved the unscaled geometric ratio from 0.81 to 1.10. The range is compatible with changes in both directions. **There is no evidence of equivalence or ovarian safety.**

[Chemical audit](results/fluid_check.json) · [Coverage by ion mode](results/fluid_coverage.tsv) · [Scale checks](results/fluid_product.tsv) · [Analysis code](follicular.py)

The positive-mode signal is labeled CHEBI:17515. Its reported mass-to-charge value of 251.0696223 is consistent with the formula C8H14N2O5S under a singly protonated ion assumption. The ion assignment is unverified and other structures can share this mass. An annotation description refers to a database search. The feature lacks an individual score, fragmentation field, charge and reliability in a separate representation of the metabolite annotation file. The conversion software defaults to 4 where the input reliability is missing. No validated reference-standard identification was found. Neither mode supplied an explicit GSH or GSSG name or matching neutral formula. This is a statement about the annotation files, without a claim of chemical absence.

The reported values are in arbitrary units. Check each assay’s group, species, tissue and scan polarity, match sample codes across modes, and verify group means. The feature was positive throughout. The coefficient of variation of the ten QC entries is 24.6%. Timing and analytical drift remain uncertain. The intervals use unequal-variance Welch comparisons on log2 scales under an independent-profile assumption. Age and BMI matching do not establish pair links. The unscaled p value is 0.951, or 0.998 after BH adjustment across 367 positive-mode features with positive values in every clinical sample. Scaling either uses total signal from the other features or median ratios to geometric means among consistently positive others. These are sensitivity checks on processed data. No measure here can separate synthesis, transfer, consumption or degradation.

## 3. Check whether the tissue signal is specific to lesions

In [GSE212787](results/RNA_references.tsv) the primary count comparison uses a common normalization and log2(normalized + 1) scale.

| RNA measure | Lesion / control lining | Affected lining / control lining | Lesion / affected lining |
|---|---:|---:|---:|
| GCLC | 0.071× | 0.320× | 0.221× |
| GCLM | 1.875× | 1.730× | 1.084× |
| Relative M/C | 26.55× | 5.41× | 4.91× |

The final two columns multiply to the first before rounding. The modifier is already elevated in affected uterine lining in this comparison. Its lesion-versus-affected mean change can reverse when leaving out one sample. These are group differences, with no individual pairing assumed. When GCLC is expressed relative to four or eight epithelial-marker RNAs, its lesion-to-affected fold changes from 0.221 to about 1.04 or 1.37. These markers do not measure cell counts or isolate epithelial cells. The [paired tissue checks](results/epithelial_sensitivity.tsv) also vary by panel and study.

**Unknown pairing matters.** If all seven lesion profiles matched the seven affected uterine profiles one to one, 4–5 pairs could show both directions under the primary normalization, or 3–5 under CPM scaling. If only four profiles paired, the ranges widen to 1–4 or 0–4. These are exact [conditional bounds](results/RNA_unknown_pairs.tsv), without identifying or asserting links. On the complete bipartite graph of possible assignments, the upper count for $k$ pairs is the smaller of $k$ and the maximum number of disjoint successes. Subtract the analogous maximum for failures from $k$ for the lower count. [Code](specificity.py)

**Verified tissue pairs give a stricter check.** For GSE11691 no probe combination showed both directions in any of nine people. In GSE37837, 4 of 18 did with median probes. Only 2 had both directions under all probe combinations, and 7 had them under at least one. No individual probe combination implied all seven. [Probe sensitivity](results/paired_consistency.tsv)

**Compare uterine lining at similar times.** In GSE51981, compare endometriosis and negative-pathology groups only within the same menstrual phase and scan date, omitting overlapping controls as in the original analysis. Three strata covered four affected and eight control samples, all early or mid-secretory. Each had only one profile on at least one side. GCLC was 0.403× and GCLM 0.569× when weighting by stratum size. Allowing matching within scan year instead gave 0.655× and 0.762× across 10 affected and 19 control samples, including proliferative tissue. All nine probe choices failed to reproduce lower C together with higher M. Sample inclusion also changed. Additional summaries use equal stratum weights or $n_1 n_0/(n_1+n_0)$ and restore overlapping controls for sensitivity. None supports a general diagnosis rule. [Stratified lining results](results/uterine_diagnosis.tsv)

**Normal cycle changes complicate protein ranking.** Of 7,252 S4 genes matched to annotated GSE51981 RNA profiles, exclude the five study genes. For each remaining gene, use its normal uterine phase log2 difference, estimated by the original within-year method. Among 49 genes within 0.25 log2 units of GCLC’s cycle change, three showed a larger protein decrease in S4. Matching on gland and stromal staining as well leaves two comparators. Requiring identical reliability leaves **only one**. Wider bands and nearest-neighbor ranks include less similar genes. This cannot adjust for the phase of a person in another study. [Background results](results/cycle_matched.tsv) · [Coverage](results/cycle_match_check.json) · [Code](phase.py)

## What this changes

GCL remains worth investigating because of the earlier purified-cell report and the catalytic protein difference. The stronger claim that both lesion cell types have a uniquely slow recovery is **unresolved**. Across these data the clinical comparison, phase, starting point and measurement method all change the answer to narrower questions. Combining an organoid RNA clock with a follicular fluid measurement and a lesion protein fold would create a recovery estimate that no study observed.
