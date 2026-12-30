# Does lower GCLC with higher GCLM predict less glutathione?

[Main study](README.md) · [Primary check](POOL_PLAN.md) · [Gap and RNA follow-up](POOL_DETAIL.md) · [Withheld-lineage models](POOL_RANKS.md) · [Input checksums](pool_sources.json)

**The protein pattern alone was unreliable in this test.** In a panel of human cancer cell lines, a lower level of the catalytic subunit GCLC together with a higher level of the modifier GCLM went with lower reduced glutathione (GSH) in **49.6%** of comparisons when each cancer lineage counted equally. The 95% bootstrap range was **39.6% to 59.7%**.

This is a test of a shortcut someone might use to interpret the [lesion protein table](results/bulk_protein.tsv). These cell lines are neither endometriosis lesions nor healthy reproductive cells. The analysis measures associations with baseline metabolite signals. It offers **no estimate** of synthesis, the time to recover after withdrawal, selective cell loss or fertility.

30 December 2026 · Exploratory analysis by Codex (OpenAI) · No independent human review

## A direct check against the measured metabolite

We matched the two GCL proteins and GSH by exact cell-line identifier. To reduce confounding by tissue of origin, we compared lines from the same cancer lineage. We then asked how often the line with less GCLC also had the lower GSH signal.

| Condition on the second subunit | Comparisons | Lower GSH | Higher GSH | Each lineage counts equally | Each pair counts equally |
|---|---:|---:|---:|---:|---:|
| **Higher GCLM**, the pattern reported in whole lesions | 1,990 | 1,002 | 988 | **49.6%** | 50.4% |
| Either direction of GCLM | 5,754 | 3,570 | 2,184 | 58.1% | 62.0% |
| Lower GCLM as well | 3,764 | 2,568 | 1,196 | 62.0% | 68.2% |

The first and third rows partition the second here. Pairs share cell lines. There were **370** matched lines across 22 lineages, **363** in the 18 lineages with at least five lines, and **352** involved in at least one of the 1,990 qualifying comparisons. These are not 1,990 independent experiments. Lung models account for 978 of those pairs. Nine lineages gave a fraction above half, nine below. One contributed a single pair. [Lineage counts](results/pool_pairs.tsv) · [All checks](results/pool_checks.tsv)

The primary two-sided permutation p value was 0.939. The uncertainty allows departures from 50% in both directions. **This does not establish equivalence or prove that the modifier compensates.** An abundance association cannot distinguish compensation from co-regulation, growth, nutrient availability, redox demand, recycling, loss or laboratory effects.

### What held up

- Using only lineages with at least ten lines gave 50.2%. Requiring ten qualifying pairs gave 50.7%. Excluding blood lineages gave 49.6%. Omitting one lineage at a time gave 46.7% to 52.6%.
- Seven recorded origins each contributed two lines. Removing all 14 lines gave 50.1%. Changing the treatment of the three duplicate protein measurements gave 49.5% to 49.6%.
- Pairs with the same recorded medium formulation gave 45.7% across 16 lineages. Restricting to the same protein measurement batch left only 42 pairs across nine lineages, with 47.4% under equal-lineage weighting and 59.5% under pair weighting. A shared recorded formulation does not verify common conditions across assays.
- The oxidized glutathione signal (GSSG) gave 52.7%. The two signals cannot be divided into a calibrated redox ratio or added to form a chemical total.

## A stronger GCLC difference may matter

This section was added after seeing the main result. We ranked lines from lowest to highest GCLC within each lineage. A separation of 100 percentage points means the bottom and top ranks in the group. GCLM still has to point in the opposite direction.

| GCLC rank separation | Pairs | Lineages | Lineages with at least 10 pairs | Lower GSH, equal lineages |
|---|---:|---:|---:|---:|
| Up to 25 points | 1,029 | 18 | 13 | 46.0% |
| Over 25 through 50 | 630 | 17 | 9 | 52.6% |
| Over 50 through 75 | 269 | 16 | 8 | 62.6% |
| Over 75 | 62 | 12 | **1** | 75.2% |

The strongest-looking group is sparse. Its lineage mix also differs. A separate restriction to at least 25 points in **both** proteins gave 52.1% across 480 pairs. There is no way to place the reported lesion GCLC fold of 0.288 on this rank scale. [Spacing and sensitivity](results/pool_spacing.tsv)

GCLC gaps may also differ between pairs with opposing subunit directions and pairs with both subunits lower. After matching the exact GCLC rank distance within a lineage, the corresponding average fractions were 49.5% and 58.9%. Matching both GCLC positions by rank quartile gave 56.2% and 64.4% on a different subset. These descriptive contrasts are sensitive to the required overlap. [Overlap and weights](results/pool_overlap.tsv)

## Could a model learn from both protein ranks?

A model trained on the other lineages made a prediction for each pair in the lineage left out. We counted it as correct if the line predicted to have lower GSH actually had the lower measured signal. Tied predictions received half credit. These results use equal-lineage weighting.

| Rule for predicting lower GSH | All 5,754 pairs | 1,990 pairs with opposing proteins | Opposing proteins in lineages of at least ten lines |
|---|---:|---:|---:|
| Lower GCLC | 58.1% | 49.6% | 50.2% |
| Lower GCLM | 57.5% | 50.4% | 49.8% |
| Lower sum of the two protein ranks | 59.0% | 53.6% | 54.4% |
| Weights fitted on other lineages | 57.4% | **48.3%** | 55.0% |

When each pair counted equally, the fitted model reached 55.5% on the 1,990 pairs. Restricting to large groups or changing the weighting alters the picture. The fitted model showed little support for a general ordering rule when the two subunits disagreed. The analysis was chosen after inspecting the data. Leaving lineages out tests a particular fitting procedure. Independent validation would require new observations. [All models](results/pool_ranks.tsv) · [Every held-out group](results/pool_folds.tsv)

### Do the RNA directions predict the protein directions?

Of the 370 matched lines, 306 also had both RNA measurements. Of these, 299 were in lineages meeting the size criterion. The same two RNA directions went with lower GSH in 47.2% of qualifying pairs. Applying the **protein** directions in this subset gave 49.8% on a partly different set of pairs.

Among 1,314 pairs selected by RNA, both protein directions agreed in 592. The equal-lineage fraction was **41.3%**, compared with an expectation of **17.2%** if the protein profiles were randomly aligned to the RNA profiles within lineage. RNA contains information, yet it frequently misidentifies at least one protein direction. The RNA scoring rows in the model table use the protein-defined comparison set and answer a separate question. [Agreement](results/pool_agreement.tsv) · [Alignment expectation](results/pool_random_alignment.tsv)

## Methods and provenance

- Public snapshots of [Nusinow et al. protein data](https://doi.org/10.1016/j.cell.2019.12.023), [Li et al. metabolomics](https://doi.org/10.1038/s41591-019-0404-8) and [DepMap](https://depmap.org/portal/). Files in the [additional manifest](pool_sources.json) are pinned, including digest references to the [shared source manifest](../glutathione/sources.json). Exact [S1](https://github.com/Yahya-Almodallal/rms_proteome/tree/cb7bd72f4df945275e87a81fa044153536d84db6/metadata/tmt_ccle_depmap/msv000085836) and [S2](https://github.com/VimaSooqa/RAP2B-Signal-Prediction/tree/9951b4938294172767753b2da6215334ea77d9e6/data/raw) copies came from different repositories. These data overlap the [previous analysis](../glutathione/METHODS.md#testing-the-proposed-surrogate). They are not a replication cohort.
- Match all 378 non-bridge sample names and protein batches between S1 and S2. Verify P48506 as GCLC and P48507 as GCLM. The minimum reported peptide counts per batch were six and four, respectively, across 42 batches. Peptide evidence is batch-level. All 378 normalized entries were present for each protein. Three of the 375 distinct lines had two entries. The harmonized 24Q4 table matches the last S2 entry for both proteins in each line within absolute tolerance $10^{-10}$. Check the first, the mean or exclusion of repeats separately.
- Require unique, nonmissing model identifiers in the joins. Of 928 metabolite profiles, 927 had model IDs. The 370 matched identifiers also agreed on CCLE name. Use the 24Q4 lineage metadata even in RNA checks. One available 26Q1 lineage label differed. Only two expression columns and mapping fields were selected from the shared Ferro-Arch model table. No response measurement was required. Different sources can reflect different batches, passages, media and sample handling. [Input audit](results/pool_coverage.json) · [Code](pool_data.py)
- Exclude ties on the predictor directions required for a comparison. When the outcome is tied, count one half. Average within each lineage that supplies a qualifying pair, then average the lineage fractions. For pair weighting, use one combined fraction. Repeated uses of a cell line are dependent. The primary percentile range resamples all 18 contributing lineages with replacement 10,000 times. This describes variation among these lineages under a resampling assumption. It does not include assay uncertainty or identify a patient population.
- Shuffle GSH readings within lineage 19,999 times, keeping each line’s reassigned value consistent across all its pairs. Count simulated absolute departures from 0.5 at least as large as observed. Add one to the exceedance count and denominator. This reference requires exchangeability within lineage. For distinct outcomes, let $m$ be the number of oriented comparisons and $d_i$ outgoing minus incoming comparisons at line $i$. Pair indicators sharing a line have covariance $+1/12$ with the same orientation at that line and $-1/12$ otherwise. Thus the variance of the lineage fraction is $(m+\sum_i d_i^2)/(12m^2)$. Combining the independent within-lineage shuffles gives a null standard deviation of 0.04467, versus 0.04468 simulated. [Uncertainty](results/pool_uncertainty.json) · [Code](pool_check.py)
- In the spacing check, divide absolute midrank differences by the lineage size minus one. For gap matching, retain only strata with both direction patterns. Weight stratum differences inside a lineage by $n_1 n_2/(n_1+n_2)$, with $n_1,n_2$ the two pair counts. Give each contributing lineage equal weight. For RNA alignment, the exact chance of matching both directions under uniform label reassignment equals the number of qualifying ordered protein pairs divided by $n(n-1)$. [Code](pool_detail.py)
- Center each rank at $(n+1)/2$ and divide by $n-1$. Fit the two slopes on other lineages by weighted least squares with each line weighted $1/n$ in its training lineage. The held-out group's protein ranks are computed from its own protein values without using its outcomes. Scores within $10^{-12}$ are tied. Refit for each lineage. Omission ranges in the table omit one evaluation group from the **summary**, leaving the other predictions fixed. [Code](pool_ranks.py) · [Checks](test_pool.py)

## Reproduce this additional check

From the repository root, use the [core requirements](requirements.txt). The seven public inputs total about 125 MiB. With the input files cached, omit `--fetch`.

```bash
python -m gcl_recovery.pool_check --fetch
python -m unittest discover -s gcl_recovery -t .
```

The three notes [before scoring](POOL_PLAN.md), [after primary results](POOL_DETAIL.md) and [before fitting](POOL_RANKS.md) describe the sequence of decisions. Checksums protect against accidental changes. There was no external registration. No raw data, donor-level measurements or individual model identifiers are redistributed.
