# Why the comparison changes the GCL finding

[Summary](README.md) · [Timed study](REPRODUCTIVE.md) · [Results guide](RESULTS.md) · [Source records](SOURCES.md)

**A single uterine study can yield all three descriptions of the two GCL transcripts at 48 hours.** Both lower, only the catalytic part lower, or both higher. Each answers a different question. None measures new glutathione production or recovery of reduced glutathione (GSH). That distinction matters if a model is meant to recognize a vulnerability specific to lesions.

## 1. The same stage with three references

In [Nikolakopoulou et al.](https://doi.org/10.1016/j.stem.2026.04.005), six lines of human endometrial epithelial organoids underwent differentiation followed by hormone withdrawal. The initial exposure was hormonal. There was no comparable lesion or ovarian arm. We checked the [time-course results](REPRODUCTIVE.md) against an earlier starting stage.

| RNA at 48 h | Compared with immediately before withdrawal | Compared with before differentiation | Compared with no-hormone cultures at 48 h |
|---|---:|---:|---:|
| GCLC, catalytic part | 0.472× | 0.772× | 1.261× |
| GCLM, modifier | 0.438× | 1.132× | 1.823× |
| GSS, next step in synthesis | 1.161× | 1.341× | 0.946× |
| GSR, recycling | 0.910× | 0.693× | 1.126× |
| GPX4, lipid peroxide defense | 0.830× | 2.340× | 1.690× |

The first reference asks how far RNA fell or rose **after hormones were withdrawn**. The second includes the preceding differentiation. The last compares separate cultures at the same stage of the schedule. The first two use a seven-stage model and the last uses the wider parallel model. At 24 h the earlier reference also yields a split, 0.798× for GCLC and 1.365× for GCLM. We lack a usable parallel estimate then. [All five genes](results/epi_reference.tsv)

For the first two columns we multiplied the difference in the published stage-versus-others coefficients by 6/7 on the log2 scale. For the last we added S3A and S3C on the log2 scale within the full model. The full-model GCLC change relative to the parallel change was 0.449× with source-adjusted p = 0.00249. It started at 2.808× the parallel cultures. **No direct significance test is available for any of the derived 48 h levels in this table.** We cannot infer that they differ from 1.

### How unusual was the change?

GCLC showed a pronounced relative fall, but so did other initially elevated transcripts. Among 17,433 full-model genes outside the five studied, 553 (3.2%) had a more negative S3C change. Restricting the comparison to 44 genes similar in starting contrast and average expression yielded 7 (15.9%). For GCLM the corresponding fractions were 760/17,433 (4.4%) and 11/38 (28.9%). With the comparison widened from 0.25 to 0.5 log2 units on each axis, the results were 20/206 (9.7%) and 23/145 (15.9%).

These are ranks within selected sets. They do not replace the source's statistical tests. The matching variables are S3A and mean logCPM. The reference appears in both S3A and the change calculation, so measurement error and regression to the mean can affect this comparison. Genes can also respond together. [All windows and denominators](results/epi_background.tsv) · [Decisions recorded after observing the original ratios](EPITHELIAL_NOTE.md)

## 2. Which epithelial cells are present?

The companion single-cell organoid analysis contains **85,628 cells from three donor codes**, with one sample row per donor and stage. It starts at 48 h of hormone withdrawal. There is no earlier single-cell baseline in this series. A subsequent breakdown step and later estradiol differentiation change the conditions again.

| State label | 48 h of withdrawal | 12 h after breakdown | 24 h of estradiol differentiation |
|---|---:|---:|---:|
| Ciliated | 67.0% | 1.4% | 1.6% |
| Wound responsive 12h | 0.2% | 39.4% | 0.2% |
| Cycling | 0.8% | 0.2% | 53.0% |

These are three of sixteen labels and three of six stages. The ciliated ranges across the three donor curves were approximately 52.5–74.4% at the first stage and 0.5–3.0% at the next. The first three samples are all labeled `pre_psg`, the other fifteen `post_psg` in the study’s passage field. **The first-versus-later comparison therefore also changes passage status.** Percentages describe recovered cells. They cannot track which individual cells changed state, survived, disappeared or proliferated. They cannot explain the change *before* the first measurement. [All states, stages and ranges](results/epi_composition.tsv)

We read total counts and stage labels from the study's printed tables. For proportions we measured each vector bar against its percentage ticks and matched colors using the separate legend. Two more plots show the pooled curves, either in grouped panels or individually alongside three donor curves. After calibrating each axis separately, the maximum disagreement with the bars was 0.0062 percentage points over 96 readings. The pooled percentages fit the 16 reported overall counts with positive stage weights and maximum absolute residual below one cell in a least-squares check. These are checks of chart extraction. They give no biological error bound or exact count by stage. The renderings depict the same data. [Quality checks](results/epi_audit.json) · [Reader](cellmix.py)

### Can the two GCL directions differ between cell states?

We read the authors' marker comparisons between each pair of current labels. In the organoid analysis, 18 of 120 comparisons placed one transcript higher and the other lower. In a separate uterine tissue atlas, 45 of 88 non-tied, available comparisons did so. **These are overlapping pairs of states, not people.** The panels use different states and blocking. These fractions cannot estimate prevalence or the difference between healthy and diseased tissue.

| Minimum absolute difference for both genes, reported log scale | Organoid pairs with opposite signs | Tissue atlas pairs with opposite signs |
|---|---:|---:|
| Any nonzero difference | 18 / 120 | 45 / 88 |
| 0.05 | 8 / 94 | 24 / 35 |
| 0.10 | 6 / 81 | 16 / 18 |
| 0.20 | 1 / 53 | 8 / 8 |

Seven of the eight qualifying tissue comparisons at 0.20 reused the **pre-ciliated** state. Removing it leaves one pair at that cutoff, and 34/76 with opposite signs without a magnitude threshold. In organoids the only opposed pair at 0.20 includes the ciliated state. These cutoffs and omissions were explored after inspecting the marker tables. They have no established biological meaning. [Counts](results/epi_directions.tsv) · [Omit any one state](results/epi_leave_one_out.tsv)

The inputs are pairwise differences in reported log expression from `scran`, pooled over stages for organoids and blocked by sample for tissue. We checked 16,352 genes in 16 organoid states and 16,340 genes in 14 atlas states. Every available comparison reversed sign exactly on reversing the labels. The unblocked differences also added across a common reference within numerical tolerance. In tissue, two comparisons were missing across genes. One more had a tie for GCLC. We preserved them. We excluded nine older organoid marker files whose state labels did not match the current script. We did not use marker p values for donor inference or infer time-specific expression from pooled differences. [Five genes in all 211 state pairs](results/epi_pairs.tsv) · [Analysis](epithelium.py)

## 3. Uterine stroma depends on the comparison too

A separate [secondary analysis of two studies](https://github.com/alesgarces/endometriosis_study/tree/27eb46dc76c3a0006aa6e6ded22f304198e787ae) provides donor-level RNA summaries for early decidualized stromal cells in the uterine lining. Both groups were classified as untreated, natural-cycle samples. The comparisons are between the study's endometriosis and control groups within the **uterus**. Diagnosis and health were not independently verified.

| Source | Affected / control profiles | GCLC ratio (95% interval) | GCLM ratio (95% interval) | GSS | GSR |
|---|---:|---:|---:|---:|---:|
| E-MTAB-14039 | 5 / 3 | 1.065 (0.596–1.901) | 0.840 (0.466–1.517) | 0.867 | 1.316 |
| GSE214411 | 6 / 7 | 1.004 (0.680–1.483) | 1.212 (0.859–1.709) | 0.809 | 1.387 |

Point estimates for the next synthesis step (GSS) were lower and the recycling gene (GSR) higher in both studies. The lowest source-adjusted p value among the ten results was 0.478. The GSR-to-GSS relative changes were 1.52 and 1.71, with conservative ranges of 0.29–7.97 and 0.82–3.58. The direction is uncertain. RNA cannot show which route supplied more glutathione. [Gene intervals](results/state_lining.tsv) · [Relative changes](results/state_balance.tsv)

- The processing used donor-summed counts and a PyDESeq2 model with broad cycle group and disease group. We verified 21 distinct donor labels, 17,689 cells, reported gene identifiers, per-study and pooled copies, test statistics and the Benjamini–Hochberg adjustments on genes receiving them. Only three profiles have an explicit early-secretory fine-stage label. The cell-state name is not a clock. Seven of eight E-MTAB profiles were in broad cycle categories with both groups. All 13 GSE214411 profiles were. [Audit](results/state_audit.tsv)
- The pointwise intervals use the reported estimate ± 1.96 standard errors on the log2 scale. Between-gene covariance was unavailable. For a weighted difference we bounded its standard error by the sum of the absolute weights times the marginal errors. The sensitivity ranges use a normal approximation with the two-sided tail probability divided across six comparisons. They do not capture confounding, annotation error or selection.
- With broader labels and different processing in GSE214411, the GCLC estimates were 0.937× in stroma and 0.912× in epithelium. Excluding one designated reference gave 0.827× and 0.775×. We did not pool the results. These studies overlap earlier sources and sample definitions vary. The freely readable per-state tables cover the specified stromal state. Larger files returned Git LFS pointers here. Other states could have different results. [Broad comparisons](results/state_comparators.tsv) · [Checks](context_check.py) · [Decision note](CONTEXT_CHECKS.md)

## 4. Could glutathione be hiding under another label in the ovarian table?

We searched the processed [MTBLS8621](https://www.ebi.ac.uk/metabolights/MTBLS8621) ovarian follicular fluid tables at retrieval, using 19 ovarian endometriosis and 23 infertility control profiles. We matched ion mass even when a formula was missing. Of 626 features, 19 had no formula. **No feature lay within 10 parts per million of the assumed ion masses for reduced or oxidized glutathione, cysteine or cystine.** This says nothing about their absence from the original specimens.

For all seven targets we checked protonated and deprotonated ions. For GSH and GSSG we also checked two protons added or removed at charge magnitude two. Other adducts, sample handling, detection limits, feature selection, oxidation and missing raw spectra can all matter. The mass windows are search choices. Charge, fragmentation and identification reliability were unreported in the checked fields. [Mass coverage at 5 and 10 ppm](results/ion_check.tsv) · [All candidate labels](results/ion_matches.tsv)

| Tentative fluid signal | Endometriosis / control geometric mean | Welch 95% interval |
|---|---:|---:|
| γ-glutamylcysteine, immediate product of GCL | 0.969 | 0.349–2.693 |
| DL-glutamate | 1.089 | 0.733–1.617 |
| Glycine | 0.938 | 0.730–1.207 |

Each of these three features matched one accepted name, expected formula and ion mass within 10 ppm. The unscaled comparisons use log2 signals. All three adjusted p values were 0.999 across the 571 features with strictly positive signals in all clinical profiles. [Sensitivity to scaling and single-profile omissions](results/ion_context.tsv) · [Fluid study details](REPRODUCTIVE.md)

The glutamate annotation has a specific ambiguity. Four signals had formula C5H9NO4. The signals labeled O-acetyl-L-serine and DL-glutamate in opposite modes had retention readings only 0.532 apart. Their Spearman correlation across 42 profiles was 0.976, with 0.984 in cases and 0.966 in controls. It was 0.953 after separate median-ratio scaling excluding that formula. Acquisition and retention scales could differ. This might involve shared analytical signal, related biology, or other factors. It cannot identify a molecule. We did not relabel or merge the features. Seventeen formulas were shared across modes, seven with more than one feature in at least one mode. [Cross-mode checks](results/ion_labels.tsv) · [Coverage](results/ion_audit.json) · [Code](masssearch.py) · [Decision note](COANNOTATION.md)

## What this changes for the model

Record both the immediate pre-withdrawal state and a time-matched comparison. Track cell composition and sample processing at each measurement. Keep each lesion cell class, uterine match and ovarian population separate. A compositional shift, a change in an RNA ratio and an extracellular fluid signal are all compatible with multiple intracellular histories. **There is still no justified value to enter for production or recovery time in either lesion cell type.** [Evidence required](METHODS.md#endpoints) · [Decision](results/decision.json)
