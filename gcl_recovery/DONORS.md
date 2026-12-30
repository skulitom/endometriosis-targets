# What can the pooled lesion cells tell us about individual people?

[Summary](README.md) · [Results guide](RESULTS.md) · [Sources](SOURCES.md) · [Reproduction](METHODS.md#reproduction-and-audit)

**The average GCLC RNA signal is lower in both peritoneal lesion cell classes than in unrelated uterine controls, even though a larger fraction of the cells registered GCLC.** Which tissue we use as a comparison changes the size of the difference. The available totals cannot establish that the difference holds within individuals. There is no observation of glutathione recovery here.

This is an exploratory reanalysis of [Tan et al., GSE179640](https://pubmed.ncbi.nlm.nih.gov/35864314/). The [public GeneExplorer project](https://github.com/shahdhossam000/endometriosis-gene-expression-ml/tree/4a3d281fb886ab1d0262b1bca29e18a444fdcfea) provides the pooled expression summaries and the number of cells contributed by each person. The study labels are broad. A stromal or epithelial profile from tissue containing a lesion need not belong to the lesion itself. The source assigned classes to cell clusters using markers. These summaries cannot isolate gland subtypes, distinguish all nearby cells or compare equal states across sites.

## Where the lower average comes from

Divide average RNA signal across all captured profiles by the fraction with detectable RNA. This gives the **signal per detection** used below. By arithmetic the detection ratio times the signal-per-detection ratio equals the overall mean ratio. Rounded values may differ slightly. Each ratio uses the peritoneal lesion as numerator. A value of 1 means equal estimates.

| GCLC reference | Cell class | Mean signal | Fraction detected | Signal per detection |
|---|---|---:|---:|---:|
| Control uterine lining | Stromal | 0.809× | 1.290× | **0.628×** |
| Control uterine lining | Epithelial | 0.841× | 1.057× | **0.795×** |
| Uterine lining from people with endometriosis | Stromal | 0.656× | 0.678× | 0.968× |
| Uterine lining from people with endometriosis | Epithelial | 0.865× | 1.034× | 0.836× |
| Adjacent peritoneal tissue from people with endometriosis | Stromal | 1.199× | 1.420× | **0.845×** |
| Adjacent peritoneal tissue from people with endometriosis | Epithelial | 1.043× | 1.044× | **0.999×** |

The first stromal comparison has 656 detections among 6,723 lesion profiles versus 185 among 2,445 controls. The first epithelial comparison has 505 of 1,505 versus 2,082 of 6,560. For the GCL modifier GCLM the corresponding mean ratios were 1.210× and 1.428×. Its signal per detection was 0.728× and 1.035×. In the same comparison, mean GSS and GSR signals were higher in both classes. These enzymes help complete synthesis and recycle oxidized glutathione, respectively. RNA does not resolve the net biochemical effect.

**A useful check on specificity** is to compare adjacent tissue itself with uterine controls. That also gives low GCLC signal per detection in both classes at 0.743× and 0.796×. The nearly equal epithelial estimate of 0.999× in the table follows from dividing 0.795 by 0.796 before rounding. It cannot establish equivalence. Adjacent tissue and affected lining are disease-associated references. Neither is a healthy ovary. No difference here can be assigned solely to disease, site, RNA capture, cell state or the lesion.

The ovarian lesion comparison is especially fragile. There were 15,288 stromal profiles and only 30 epithelial profiles. Compared with uterine controls, **overall means** were 0.582× in stroma and 1.109× in epithelium, with signal per detection of 0.834× and 0.704×. With affected uterine lining as the reference, the latter two ratios become 1.286× and 0.740×. Ovarian lesions cannot serve as a healthy ovarian comparison.

[All five genes and eight site comparisons](results/donor_site.tsv) · [Counts behind the ratios](results/donor_components.tsv) · [Source labels and contributors](results/donor_sources.tsv)

## How distinctive is the GCLC pattern?

We compared GCLC with genes that look similar in the **reference**. We excluded all five study genes. Matching on reference expression and detection in each class separately, within 0.25 on the log2 scale, 20 of 955 other genes in stroma and 21 of 994 in epithelium had lower signal-per-detection ratios for peritoneal lesions versus control lining.

Using the **same 200 genes for both classes**, one had a smaller ratio in stroma and six in epithelium. None had smaller ratios in both. This is an unusual combination in this comparison, with two important qualifications.

1. Six of the 201 points including GCLC also had no other point strictly below them in both classes. A count of zero does not single out one gene. These correlated genes provide context, with no valid probability of a biological difference or measure of sampling error.
2. With affected uterine lining, four of the nearest 200 had lower ratios in both classes. With adjacent peritoneal tissue the count was 53 of 200. **Adjacent tissue versus control lining also returned zero of 200.** The rank therefore gives little reason to attribute the pattern uniquely to lesion cells.

The common match uses the largest absolute log2 difference across four features, mean and detection in each of the two reference classes. We retain ties at the selection boundary. Zero reference values cannot be matched on a log scale. A gene with zero detections on the other side has no signal-per-detection ratio there. Tables show how many comparisons remain. For GCLC versus control lining, fixed windows of 0.10, 0.25 and 0.50 yielded 0, 39 and 284 common matches. No ranking is possible in the empty window. None of the 39, 284 or nearest 500 had smaller ratios in both classes. We also report matching on the reference quotient in place of its mean and adding the detection change as a matching criterion. That last comparison conditions on an outcome. These checks were prompted by the data and do not validate a predictive model.

[Separate matches](results/donor_background.tsv) · [Common genes and alternate criteria](results/donor_common.tsv) · [Analysis choices](MATCHING_NOTE.md) · [Implementation](donor_matching.py)

## Do the same people show the same pattern?

The composition file and GeneExplorer agree on all 30 site-by-class cell totals, spanning 104,343 profiles, 14 donor codes and 30 donor-by-site groups. The peritoneal lesion group has eight stromal contributors and seven epithelial contributors. The control lining has just three of each. Nine people contributed affected lining. Six people contributed adjacent peritoneal tissue, five of whom contributed epithelial profiles. A separate sample inventory confirms the adjacent label. We used no person-level expression estimates from these totals.

**Seven people contributed both cell classes at both the peritoneal lesion and their own uterine lining.** The observed pooled detection counts allow every one of the seven to have lower GCLC detection in both lesion classes than in their own lining. The same totals also allow every one of the seven to have higher detection in both. These are alternative allocations compatible with the counts alone. Neither is an observation or a statement that the possibilities are equally likely. The totals include contributions outside the seven. Requiring 10 or 50 profiles in each of the four groups leaves six people and still allows either direction for all six. Only two people contributed both classes at both an ovarian lesion and their lining.

For the unrelated controls, the table shows how little the cell-weighted detection rates fix the averages we would get by giving each person equal weight. Each person with at least one cell in that class counts once.

| GCLC detection | Possible lesion average | Possible control average | Possible difference in percentage points |
|---|---:|---:|---:|
| Peritoneal stroma | 3.4–48.2% | 4.9–34.0% | −30.6 to +43.3 |
| Peritoneal epithelium | 16.4–60.9% | 23.2–42.3% | −25.9 to +37.7 |

These ranges include extreme allocations. **They are mathematical limits on the available counts, not confidence intervals.** Among 215 comparisons with enough profiles across five genes, two sites, different reference groups, donor selections and cell thresholds, only one forced a particular direction of the average detection difference. Ovarian lesion epithelial GCLM detection was higher by at least 10.3 percentage points versus controls after requiring 10 cells per contributor, leaving two versus three people. No joint direction for both subunits in both cell classes was necessary.

The cell mix also matters. Counting just these two cell classes, epithelial profiles account for 18.3% of pooled peritoneal lesion cells versus 72.8% of controls. Averaging each contributor’s share instead gives 23.3% versus 74.0%. We count a person observed in only one class in this composition calculation. Within a class, people with no profiles are missing.

[Cell mixtures](results/donor_mix.tsv) · [Coverage and concentration](results/donor_coverage.tsv) · [Bounds](results/donor_bounds.tsv) · [Paired directions](results/donor_pair_directions.tsv) · [Joint checks](results/donor_joint.tsv)

### What another donor analysis says

The same source provides a [paired stromal RNA summary](results/donor_stromal.tsv) for eight people. Its GCLC estimate for peritoneal lesion versus affected lining is 0.820× (pointwise 95% interval 0.586–1.147) and GCLM is 0.797× (0.567–1.120). GSS, GSR and GPX4 estimates are 0.864×, 1.227× and 1.163×. Each of the five intervals includes 1, with source-adjusted p values above 0.46. These results come from a separate summary file. We cannot infer them from detection bounds.

We checked the reported log2 changes, standard errors, Wald statistics and two-sided p values for 21,099 genes. We reproduced Benjamini–Hochberg adjustment on the 17,008 rows with adjusted values and verified the separate 810-row subset using adjusted p below 0.05 and absolute log2 change at least 1. We exponentiated log2 changes and their pointwise normal intervals. We did not refit the original counts. Another [processing of this cohort](results/cell_subunits.tsv) gave 0.980× and 0.738× for stromal GCLC and GCLM with wider, simultaneous ranges. The two analyses share a study and use different cell assignments. They cannot count as independent replications.

### How much individual variation would matter?

Using only the number of cells per contributor and the pooled signal, restrict every individual class mean to within a fraction of its pooled mean, with a floor of zero. Equal weighting first permits the peritoneal lesion and unrelated control averages to coincide at a symmetric allowance of **22.2% for stromal GCLC and 25.6% for epithelial GCLC**. For example, at 25% the pooled means could coexist with equal donor averages for stroma while the epithelial lesion average would still have to be lower under this assumption. These percentages describe hypothetical limits on variation in *both* groups. We do not know the actual between-person variation. This calculation relaxes constraints on detection and the distribution of RNA counts.

[All thresholds and four sensitivity settings](results/donor_heterogeneity.tsv) · [Weighting assumptions](WEIGHT_NOTE.md) · [Independent optimization check](verify_donors.py)

## How the calculations work

- **Detection.** For each site, gene and class, recover the integer total from cell count times detection fraction. A detection in a selected contributor with $n$ profiles contributes $1/(nD)$ to the average over $D$ contributors. Outside the selection it contributes zero. Assign the available detections to slots in ascending and descending coefficient order to get both extrema. A person cannot have more detections than profiles. The concentration diagnostic is the reciprocal of the sum of squared contributor cell shares.
- **Paired directions.** For a proposed strict order $j/a < k/b$ within a person, the smallest feasible $k$ is $1+\lfloor bj/a\rfloor$. Account for outside contributors by requiring the fewest necessary inside detections on the low side and allowing the largest available inside count on the high side. Dynamic programming minimizes the sum of the required $k$ over feasible allocations of $j$. More detections on the high side preserve the ordering. Reverse the sides to test the opposite direction. The two cell classes have disjoint slots, so each can be checked separately. Joint checks across genes use only marginals and impose no restrictions on co-expression. We do not reconstruct joint RNA matrices.
- **Signal.** Distribute a fixed signal sum over the reported number of detections in the same order, allowing a floor and ceiling for each positive value. With only nonnegativity, the limits may require positive values arbitrarily close to zero. A second calculation applies the conditional scale limits below. These are continuous outer bounds for possible donor means. Spanning zero cannot establish that an actual count matrix under a full sequencing model exhibits both signs.
- **Restricted means.** Keeping the pooled total fixed, start each donor at the allowed lower mean. Assign remaining signal first to the smallest or largest contributors to maximize or minimize the average over individuals. Find the allowance where the intervals first overlap by bisection. A second implementation solved for equal donor averages directly with linear programming. Across 40 comparisons the largest difference from the saved allowance was below $10^{-8}$. An independent integer program agreed with all 100 directional checks, including infeasible cases. Exhaustive small examples check both the algorithms and boundary conditions.

[Calculation code](allocation.py) · [Source checks](donor_check.py) · [Additional checks](donor_sensitivity.py) · [Unit tests](test_donor.py) · [Audit](results/donor_audit.json)

### Why we use the term signal per detection

The [source R code](https://github.com/shahdhossam000/endometriosis-gene-expression-ml/blob/4a3d281fb886ab1d0262b1bca29e18a444fdcfea/scripts/01_r_pipeline/01_endometriosis_pipeline.R) describes log normalization with scale 8,855 and a cell library cutoff at 100,000. The final averaging script was unavailable. We tested whether the reported averages are consistent with means over all profiles on that scale, across 831,660 rows for 27,722 genes in 30 groups.

For a gene detected once among $N$ cells with reported mean $m$, the implied ratio of library size to gene count under that interpretation is $8855/(\exp(Nm)-1)$. Single-molecule detections should give integers. Among 55,761 one-detection rows, 54,833 (98.34%) gave a value within 0.000001 of an integer. Only 17 did so with scale 10,000. Zero did so treating the mean as already conditional on detection. All positive quotients lie between $\log(1+8855/100000)$ and $\log(1+8855)$. This supports the interpretation without proving it. Only aggregate diagnostics are released.

The RNA quotient is **not a molecule count**. Its value can vary with sequencing depth even when a cell contributes one detected molecule. The mean number of genes detected per stromal profile was 3,338 in peritoneal lesions versus 2,639 in control lining. For epithelium the values were 4,432 and 4,240. A separate processing yielded summed library counts per stromal cell of approximately 14,917 versus 8,334, and 20,358 versus 21,741 for epithelium. We did not adjust the pooled estimates with those different cells and library totals. Capture, dropout, transformation of the data and cell composition can all change the ratios.

[Scale check](results/donor_scale.tsv) · [Library complexity](results/donor_complexity.tsv) · [Scale assumptions](SCALING_NOTE.md) · [Initial analysis decisions](DONOR_NOTE.md)

## What remains missing for ovarian health

We extended the [original 24 comparisons](results/estimability.tsv) with 12 more covering theca and ovarian epithelium. With at least 10 profiles per contributor in the selected normal atlas categories, five of six theca and four of six ovarian epithelial donor codes had positive means for both GCL genes. These are group means. The atlas contains no compatible post-treatment follow-up. [All 12 additional kinetic comparisons remain unresolved.](results/donor_ovary.tsv)

No detection rate, rank, cell mixture or RNA fold change estimates how quickly a person’s cells make glutathione or recover after treatment stops. Such estimates need direct measurements over time. Whether lesions clear, whether they recur, and whether healthy tissue and fertility are preserved remain separate questions.
