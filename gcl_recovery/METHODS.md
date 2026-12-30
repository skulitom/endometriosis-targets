# Methods and checks

[Summary](README.md) · [Results guide](RESULTS.md) · [Sources](SOURCES.md) · [Prior analysis methods](../glutathione/METHODS.md)

The unit of evidence is a human donor when the identifiers and design allow it. We distinguish an individual, a labeled sample, a cell, a gene, a stored series and an annotation. The analysis is exploratory. [PLAN](PLAN.md), [FOLLOWUP](FOLLOWUP.md), [MIXING](MIXING.md), [CONTEXT](CONTEXT.md) and [TIMED](TIMED.md) record which results were visible when decisions were made. The hashes check file integrity only. There was no external registration or blinded validation.

## Endpoints

A direct comparison needs both human lesion cell classes evaluated separately against appropriate unaffected uterine cells and healthy ovarian comparators. We distinguished ovarian stroma, epithelium, granulosa and oocyte evidence where available. The [comparison grid](results/estimability.tsv) lists the comparisons checked. Healthy ovary safety requires more information than that grid. A uterine sample from a person with endometriosis controls some personal factors but cannot substitute for a disease-free reference.

A common exposure and verified withdrawal, including residual action, are necessary to interpret a delay as recovery. A later rise during ongoing exposure or with active rescue is a separate outcome. Data need sufficient baseline and follow-up to distinguish the following.

- **New production** measures gross formation per unit time with a consistent biological denominator. It cannot be read off a glutathione concentration.
- **Replenishment** measures net return of the reduced pool after a resolved deficit. Report the absolute change, fraction of the initial deficit and the interval in which a return is observed. Keep total equivalents separate.
- **Population outcome** includes viability and cell number. Cells that disappear can change which cells contribute to later observations.
- **Clinical outcomes** include recurrence, ovarian reserve, endometrial function and fertility. None of the preceding quantities validates any of these.

The screen is a targeted review of selected accessible sources. See [coverage](SOURCES.md#what-the-search-could-miss), [term patterns](screen.py) and [manual assessments](evidence.py). A program checks that selected terms and records are present. It cannot verify the judgments made about the papers.

## What the model can identify

In [kinetics.py](kinetics.py), let $H$ denote reduced glutathione in amount units and $D$ the number of glutathione disulfide molecules on the same molar scale. Then $T=H+2D$ counts glutathione equivalents in these two pools. Do not double a GSSG measurement already reported in equivalents. An assay labeled “total” needs its own definition. In a fixed accounting boundary, over a follow-up interval,

$$
\Delta T = P + I - L, \qquad \Delta H = \Delta T - 2\Delta D.
$$

$P$ is new production, $I$ other input, and $L$ loss, all integrated over time in equivalents. Account for transfers to other pools, secretion, uptake, cell loss and denominator changes. Redox cycling cancels in $T$. The change in $D$ alone cannot give gross recycling. The code bounds $P$ by intersecting $[\Delta T+L_{\min}-I_{\max},\ \Delta T+L_{\max}-I_{\min}]$ with the nonnegative line and divides by duration. Unknown losses or other inputs stay unknown. A net gain is a lower bound on production only under additional restrictions such as zero other input.

The labeling check uses $Z=P e r$. $Z$ counts newly incorporated label still present across the defined pools, $e$ is effective incorporation averaged over production, and $r$ is retained fraction of incorporated label. This requires correction for pre-existing label, labeled import and analytical background, with all quantities on compatible scales. Unknown effective incorporation or retention can leave the upper bound infinite. The program rejects inconsistent bounds. It fits no tracer kinetics to the target cells.

For a measured pre-exposure amount $B$, amount $H_0$ at removal and later $H_t$, the return fraction is

$$
F(t)=\frac{H_t-H_0}{B-H_0}.
$$

The starting gap must exceed a user-supplied resolution limit justified independently of the series. A separate check uses matched test-to-reference ratios at all times, including baseline. Negative values and overshoots remain visible. Measurement ranges evaluate every corner of an error box when all possible deficits clear the threshold. These are deterministic bounds. A zero gap, unresolved gap or invalid denominator prevents a return calculation.

The first observed transition to 0.5 or 1 has interval $(t_{i-1},t_i]$. A crossing might have happened earlier between samples if the true path changed direction. We flag later falls and require at least two consecutive terminal observations at or above the threshold to describe persistence through the last sample. Unseen transitions are open after the last time under monotonicity. The ordering helper requires a separate audit of comparability and monotonicity, plus disjoint time brackets. It does not estimate a population effect. The shared claim needs every required comparison. Missing data and overlapping times cannot establish equivalence.

[Artificial examples](examples.py) check the logic. With constant supply $v$, first-order loss $kH$ and common fractional depletion $d$ from the prior steady state, $H_t=(v/k)(1-d\exp(-kt))$. Initial net gain is $vd$, but half-return takes $\ln(2)/k$. With a different starting pool or loss process, this relationship can change. A second example fixes $H=2+4t$ and $D=2-t$ over the example interval. It gives $T=6+2t$ even when production and loss both change by the same arbitrary amount. Multiplying amount per living cell by viable count relative to the original count illustrates why measuring survivors alone can hide population loss. All simulated values have arbitrary units. No virtual clock was calibrated to lesion or control cells.

## Human checks on those assumptions

[observations.py](observations.py) uses the embedded 1,778 by 2,285 pixel image on page 8 of Yiew et al., Figure 4C. The plotting window is x = 900–1569, y = 15–814, starting at the upper left. Within it the 150, 100, 50 and 0 ticks have approximate y coordinates 225, 393, 562 and 730.5. The analysis finds strokes of the three selected mean bars, checks inner tick spacing and calibrates to the outer ticks. Thresholds of 65, 128 and 195 on an 8-bit grayscale and all independent ±2 pixel shifts of the two outer ticks and three bars give reading sensitivity. This excludes biological uncertainty. The original figure is not distributed.

The three groups are parallel vehicle, depleted at removal and vehicle during the subsequent 24 hours. Exclude the active rescue group. Distinguish later value / parallel vehicle from (later value − depleted) / (parallel vehicle − depleted). The latter closes a group gap only. The figure does not supply individual baseline trajectories, a verified simultaneous 48-hour untreated group, proof of loss of residual action, reduced GSH specifically or gross production. Technical replicates are not human donors.

In a separate supplementary metabolite table from Nemkov et al., restrict to six AS3 control series with explicit day labels. Compare each metabolite only to itself in the same series starting on day 7. Retain all six times. No summing relative signals, labeling inference, therapy withdrawal or donor linkage beyond the series codes.

## Catalytic and modifier protein

[lesions.py](lesions.py) verifies the transcribed column mapping, checks GCLC and GCLM by gene, Ensembl and UniProt identifiers and recalculates Benjamini–Hochberg (BH) values for all 7,979 rows before any matching. It retains 7,965 unambiguous symbol, gene and protein rows for cross-table comparisons. Table S8 has only 517 rows selected for fibrosis. The absence of either subunit there is uninformative. The original workbook, intensity matrix, per-person variation and model for protein p values could not be independently checked.

The whole-tissue Table S4 comparison is ectopic (EC) versus control uterine (NC). Its common reference makes the difference of reported log2 changes a relative M/C contrast. It cannot identify a molar ratio, complex formation or covariance. No p value for a protein ratio is derived. Subtract the mean log2 fold of each marker panel from a subunit's reported log2 fold to describe marker sensitivity. Include individual and leave-one-marker-out results. Markers may be regulated and may not identify a single class.

[capacity.py](capacity.py) asks a conditional question. Assume the tissue folds $c$ and $m$ apply to a single homogeneous compartment and reflect concentration folds. Suppose free catalytic activity per unit is unchanged, binding increases it by factor $r\ge1$, and $f_0,f_1$ are bound fractions before and after a difference in abundance. At fixed assay conditions the possible capacity ratio is

$$
R=c\frac{1+(r-1)f_1}{1+(r-1)f_0}.
$$

For the observed $c<1$, matching capacity would require $1/c$ times the mean activity per catalytic unit. Since $f_1\le1$, a finite enhancement can achieve this only if $f_0<c$. In an additional extreme model with complete one-to-one binding, use unknown control molar ratio $x$ and set $f_0=\min(1,x)$ and $f_1=\min(1,xm/c)$. For these folds, $R$ peaks at $x=c/m$ and spans $c$ to $cr/[1+(r-1)c/m]$. Matching is possible only when $r\ge (m-c)/[c(m-1)]$, about 6.18 under those specific assumptions. The simpler 3.48-fold result concerns **average activity per unit**, whereas 6.18 concerns **bound versus free** activity in the extra model. Neither is measured. Substrate supply, feedback, the second synthetic step, recycling and demand can all decouple capacity from flux.

## RNA contrasts and weighting

- **GSE212787.** Check the 61,668 nonnegative integer rows and 20 columns against the accompanying labels, with six NC, seven EU (affected uterine lining) and seven EC. The supplied grouping differs from a reported study grouping. Do not match by numeric suffix, infer phase or assume that individual protein samples correspond to RNA columns. For each sample use the median of ratios to row geometric means across 20,213 features positive in every column. Use log2(normalized counts + 1). Check log2(CPM + 0.5), both transformations with zero offset, omission of each sample and restriction to the P suffix. All observed raw subunit counts were at least 99. With zero offset a common library factor cancels exactly from log M minus log C. Across 7,965 shared genes the rank correlation with the RNA effects transcribed in S4 was 0.813, and 6,399 had matching sign. GPX4 changed sign. This is a reanalysis of linked material and does not reproduce every step of the original processing.
- **Unpaired summaries.** In [contrasts.py](contrasts.py), change is the arithmetic difference of group means on the stated log2 scale. `relative_fold` is 2 to that power, a geometric ratio **including any stated offset**. M minus C is the within-profile log difference. Also report the difference in medians, omission range and fraction of all cross-group comparisons in which the first is larger, giving ties half weight. Count all same-size label assignments with an absolute mean difference at least as large (tolerance $10^{-10}$). Treat the ranks as descriptive because of unknown linkage, prior inspection, possible confounding and selection. Withhold them for EC versus EU.
- **GSE87809 and GSE192636.** Compare four ovarian lesion stromal cultures with five uterine stromal cultures from separate people, and five granulosa profiles per clinical group respectively. Use median-ratio counts and CPM transformations as above where possible. Check log2(FPKM + 1) for stromal cultures and size factors excluding duplicate identifiers for granulosa profiles. Tubal infertility cannot be recoded as confirmed health.
- **Paired tissue.** In [compartments.py](compartments.py), GSE11691 uses log2(1 + MAS5) and GSE37837 keeps the source's median-normalized scale. Use the median across available annotated probes per gene per sample before within-pair subtraction. Show marginal two-sided 95% Student t intervals for mean differences, leave-one-pair-out ranges and counts. Also check every choice of one probe per gene. Do not exponentiate a processed array difference of uncertain units. GSE105764 and GSE86534 use prior source estimates only.
- **Donor-level cell contrasts.** For GSE179640, use EndoTarget's donor-by-site aggregated estimates for peritoneal lesion (EcP) versus the same person's EuE. The source uses precision weighting and empirical Bayes moderation. Seven people have both cell groups represented. For GSE213216, 12 lesion and nine uterine stromal profiles include four pairs, with two non-ENDO uterine donors. The source uses a correlation model. Check gene and donor identities, site, source model text and BH adjustments. The available coefficients cannot recover the direction in each donor. No refitting of original single-cell counts.
- **Uncertainty.** For a reported coefficient $b$ and t statistic $t$, use an upper standard error approximation $(|b|+\epsilon)/(|t|-\epsilon)$ with rounding allowance $\epsilon=0.0000005$. The radius adds $\epsilon$ to that quantity times a two-sided t critical value. Use 7 and 6 reference degrees of freedom for the paired strata, 15 for the partially paired study, and Bonferroni for four or two coefficients respectively at family level 0.05. For M minus C, subtract opposite endpoints, then exponentiate. These conservative sensitivity ranges rely on the source models, with unknown cross-gene covariance. They are neither direct donor intervals nor formal equivalence tests.
- **Pooled single cells.** [mixing.py](mixing.py) uses the separate GeneExplorer export of GSE179640. For mean expression and fraction detected, analyse Ctrl and EuE references separately, with EcP and ovarian lesions (EcO) as tests. For a vector of class means $x$ and cell-count proportions $w$, pool with $w\cdot x$. Compare as observed and under common reference or test weights. The exact difference is $\bar w\cdot\Delta x+\Delta w\cdot\bar x$, with bars denoting two-group arithmetic averages. The first term captures changes within broad classes, the second composition. Repeat with the two target classes and all six classes. These are weights of captured cells. Reassignment of cell subtypes and differences within each class remain possible. No donor inference from pooled cells.
- **RNA matching.** From the five named Ctrl classes, match on Euclidean distance for mean expression or detection, either at the observed magnitude or after dividing each gene profile by its sum. Exclude all-zero profiles and GCLC, GCLM, GSS, GSR and GPX4 from comparison sets. Include ties at the 50th, 200th or 500th distance. Compare corresponding S4 protein effects by rank only. Matching uses another study and cannot measure tissue composition in S4.

## Normal tissue context

[staining.py](staining.py) checks three overlapping Human Protein Atlas snapshots. Collapse duplicate annotations within gene and cell category to number of entries, minimum and maximum staining level and evidence rating. The ordered categories are Not detected, Low, Medium and High. Missing entries remain missing. For the S4 background require two gland entries and two uterine stromal entries and identical extrema to each target in each class. Repeat requiring the same reliability. Match by Ensembl identifier and exclude the five core genes. Staining location and intensity cannot give quantitative activity.

[controls.py](controls.py) reuses the [published processing notes](../glutathione/METHODS.md). In GSE51981 keep 34 endometrial samples labeled negative for both endometriosis and other pelvic pathology, then exclude seven identified as overlapping GSE4888. The main comparison uses the median across three uniquely annotated GCRMA probes for each subunit. Compute secretory minus proliferative means within scan year and weight by 15/27 and 12/27. Enumerate 1,415,700 assignments keeping seven and three secretory samples in those years. Use absolute tails with Holm correction across C, M and M minus C. Permutation inference assumes exchangeability within years. These contrasts were selected after examining previous results. Also check all nine probe choices, individual omissions, early and mid-secretory subsets and same-scan-day comparisons with both phases represented.

The uterine time series subtract their own hour-zero log2 TPM with offsets 0, 0.1 or 1, counting each of four biopsy codes once at each time. GSE171507 uses regular paired EP and E2 schedule groups in controls and PCOS separately, with CPM and grouped technical observation checks. The two stromal phase models use separate phase and diagnosis interaction terms as labeled by EndoTarget. These are contexts for changes of cell state, without a treatment-stop clock.

For Ovary Atlas Explorer, use source normal categories in age bands 12–39 and 40–49 with at least 10 profiles per study, donor code and class. Repeat at 50 and 100. Distinguish cells and nuclei. Health metadata are incomplete, with some default normal labels. For each rounded detection code $q$ and sample size $n$, retain feasible integer counts between $n(q-0.5)/254$ and $n(q+0.5)/254$ inclusive, clipped to $[0,n]$. If the marginal intervals are $[l_C,u_C]$ and $[l_M,u_M]$, the overlap lies between $\max(0,l_C+l_M-n)$ and $\min(u_C,u_M)$. Positive averages for two genes need not indicate co-detection.

## Additional reproductive analyses

The [follow-up report](REPRODUCTIVE.md) contains the equations, design checks, assumptions and results for the organoid contrasts, follicular-fluid signal, tissue matching bounds, cycle matching and same-phase uterine comparisons. These checks were added after the first release. The [catalog notes](SOURCES.md#additional-reproductive-sources) specify annotation coverage and the limits of the supplemental search.

## Baseline GCL check in human cancer cell lines

[Comparison, design and sensitivity checks](POOL.md) · [Data assembly](pool_data.py) · [Ordering](pool_check.py) · [Rank matching](pool_detail.py) · [Out-of-lineage evaluation](pool_ranks.py)

The separate optional check tests a surrogate assumption without filling any missing recovery rates. It uses seven more pinned files and generates ten aggregate result files. A clean download and a fresh Python environment reproduced them byte for byte. The three exploratory analysis notes are separate from the core five.

## Comparison groups and single-cell checks

[Results and detailed methods](REFERENCES.md) describe the earlier reference, background genes, single-cell summaries and matched figure readings, donor-level uterine models and ion mass coverage. The two additional commands use [39 epithelial inputs](epithelial_sources.json) and [40 inputs for the remaining checks](context_sources.json), alongside shared files. The latter include 33 secondary search files, used only for triage. The [analysis note](CONTEXT_CHECKS.md), [annotation note](COANNOTATION.md) and [epithelial note](EPITHELIAL_NOTE.md) record when the checks were chosen. The size cutoffs on marker differences, state omissions and passage audit were added after looking at the data.

## Donor weights and RNA detection

[Donor results and methods](DONORS.md) cover RNA detection, reference selection, matching, partial identification from the pooled counts, sensitivity to variation across people and additional ovarian comparisons. The [donor check](donor_check.py) uses seven more source files, three earlier pinned files and the saved ovarian coverage and comparison grid. Run after the core analysis. The [independent optimization](verify_donors.py) checks the paired direction and heterogeneity results in memory, with no saved individual solutions.

## Broader search and expression sensitivity

The [second archive screen](ARCHIVES.md) uses [rescreen.py](rescreen.py) with the original archive results, 142 additional source files, the [review of direct and indirect matches](search_review.tsv) and [additional cell and redox records](search_cells.tsv). It verifies row coverage, record anchors and the original abstract values used in the peritoneal fluid calculation. The review is exploratory. The corrected PMID is documented alongside the calculation.

The [study design checks](sdrf.py) use 36 additional files, together with prior RNA data, the donor estimates and the earlier [tissue scores](../glutathione/results/tissue_scores.tsv). This command also computes the [sensitivity of the tissue and cell findings](PROFILES.md) to hypothetical additional profiles, marker denominators and relative expression weights. [Integer arithmetic](exact_ranks.py) checks the full range of median ratios. The [new tests](test_extensions.py) also compare small examples against exhaustive enumeration and verify a case where the optimum lies inside the weight triangle.

## Registered outcomes

The [registration analysis](REGISTRIES.md) checks outcome descriptions separately from full-record mentions, eligibility and the available posted results. It uses [60 archived input files](registry_sources.json) and [field-specific extraction](registry.py). The [registration tests](test_registry.py) check protocol and results separation, counts, links, alternative descriptions of the cumulus-cell denominator and overlapping records. The study IDs are public. No contact details or participant rows are in the release.

## Reproduction and audit

Run in a clean copy of the repository. Tested on Linux with Python 3.12.14 and curl. The core run with text screening caches about 500 MiB under `data/upstream`, including shared inputs. Check [rights and access](SOURCES.md) first. The command line never fetches live search results. It reads archived files at fixed revisions.

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r gcl_recovery/requirements.txt
python -m gcl_recovery --fetch --texts
python -m gcl_recovery.pool_check --fetch
python -m gcl_recovery.context_check --fetch
python -m gcl_recovery.epithelium --fetch
python -m gcl_recovery.donor_check --fetch
python -m gcl_recovery.verify_donors
python -m gcl_recovery.rescreen --fetch
python -m gcl_recovery.sdrf --fetch
python -m gcl_recovery.registry --fetch
python -m unittest discover -s gcl_recovery -t .
(cd gcl_recovery && sha256sum -c CHECKSUMS.sha256)
```

The core build verifies 358 core inputs, plus 494 text files and 352 metabolite table headers if `--texts` is selected. Omitting `--texts` skips regeneration of the two `supplement_*.tsv` files and the three `metabolite_*` files. Remove `--fetch` for a cached rerun. Files are checked for length and SHA-256. Missing, changed or unexpected data trigger errors. Input scripts are inspected as text. Never run a retrieved study script. The metabolite catalog connection is read-only with external access and extension autoloading disabled. The specialized HPA 25.1 reader accepts only the pinned object. To independently verify the 76,086 endometrium and ovary rows before category filtering, install `rdata==1.1.0` and run `python -m gcl_recovery.verify_staining` with several GiB of free memory.

TSV output uses nine significant digits unless the source reading is rounded more coarsely. Digest comparisons can be sensitive to numerical libraries and platform. Any discrepancy merits review. Running the eight analyses in a clean environment with 1,542 downloaded input files (about 886 MiB on disk) reproduced all 127 result files byte for byte on the tested system. The first command produced 62 of those outputs. This checks implementation and reproducibility, leaving evidence quality and biological interpretation open for independent review.

## Reading copies

[Illustrated PDF](gcl-recovery.pdf) · [Interactive HTML](gcl-recovery.html) · [HTML generator](reports.py) · [PDF generator](brief.py) · [Browser checks](check_reader.py)

The two reading copies use the aggregate results at [revision 1bb2738](https://github.com/skulitom/endometriosis-targets/tree/1bb2738d51740f89db586aeba9fff4a4b42681da/gcl_recovery). Both readers use the earlier [paired uncertainty results](../glutathione/results/tissue_uncertainty.tsv) and show how the choice of synthesis markers affects the RNA estimates. The PDF also reads the earlier [egg protein coverage](../glutathione/results/egg_genes.tsv). The registry view combines 30 candidate records, 11 further endpoint readings and 11 title leads. It collapses repeated study IDs into 47 distinct identifiers, prioritizing the candidate reading and retaining the separate granulosa cell note for IRCT20261023071526N1. The interactives reproduce estimates and test arithmetic assumptions. No patient-specific predictions are made. All tables and graphics work offline. Only following a source link needs internet access.

To rebuild the HTML from the checked-in results, run `python -m gcl_recovery.reports` with standard Python 3.12. For the optional PDF build and local browser checks, run the following from the repository root.

```bash
python -m pip install -r gcl_recovery/report-requirements.txt
python -m gcl_recovery.brief
python -m gcl_recovery.check_reader
```

The PDF uses ReportLab and static fonts. The tested build used the Debian packages `fonts-open-sans` 1.11-2 and `fonts-noto-core` 20201225-2 under `/usr/share/fonts/truetype`. Use `GCL_FONT_ROOT` to specify an equivalent parent directory. The default creation date is fixed at 30 December 2026 UTC. Changing the fonts, libraries or `SOURCE_DATE_EPOCH` can change the output digest. Open Sans is © 2010–2011 Google Corporation ([Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0)). Noto Serif is © Google Inc. and Google LLC ([SIL Open Font License 1.1](https://openfontlicense.org/open-font-license-official-text/)). The original report text and graphics are available under [CC BY 4.0](../LICENSE-docs.md). Third-party rights and source terms remain with the respective owners.

The [optional Playwright check](check_reader.py) uses a locally installed `chromium` or Playwright’s Chromium. If neither is present, `python -m playwright install chromium` installs the latter. It tests all five genes, three references, 16 epithelial states, nine study views, cell weighting, 30 gene, site and reference combinations for pooled RNA detection, four paired or pooled expression contrasts with two denominator choices, two tissue normalizations, the 43 main records, 358 follow-up matches and 47 registry leads, three fluid comparisons, two choices for weighting cancer cell lines, simulation controls, search results, links, text bounds and attempted network requests at seven widths between 320 and 1,440 pixels. Passing a directory as the final argument saves screenshots there. The [standard tests](test_reports.py) verify the embedded data, PDF estimates and local source links without running a browser.
