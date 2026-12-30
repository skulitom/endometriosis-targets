# Does the GCL difference survive a change of sample or reference?

**The large GCLC difference is real in the available whole-tissue RNA table. Its size changes when GCLC is measured relative to epithelial markers. The two types of lesion cell do not give a common signal for recycling relative to synthesis.** This follow-up checks measurement and study design. It cannot date a return of glutathione after treatment.

[Archive follow-up](ARCHIVES.md) · [Donor comparisons](DONORS.md) · [Previous expression analysis](../glutathione/README.md) · [Caveats on the transcription of Table S4](SOURCES.md#where-the-new-protein-result-comes-from)

## Start with the two cell types

The question is whether both the stromal cells and the epithelial cells lining glands behave differently from unaffected cells. In [GSE179640](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179640), a paired RNA analysis compares peritoneal lesions with each donor’s uterine lining. The reference comes from people who have endometriosis.

For a descriptive comparison, consider **GSR**, which helps recycle oxidized glutathione, relative to the geometric mean of **GCLC** and **GSS**, the two catalytic components used here to represent the steps of new production. A result above one means GSR expression was relatively higher in the lesion. It can also happen if expression in the denominator fell. The modifier **GCLM** can alter GCL activity, so a separate column gives it equal weight with each of the other two genes.

| Peritoneal versus own uterine lining | Pairs | GSR relative to GCLC and GSS | Approximate uncertainty range | With GCLM included | Range over all three-gene weights |
|---|---:|---:|---:|---:|---:|
| Stromal cells | 8 | 1.264× | 0.500–3.195 | 1.382× | 1.245–1.652 |
| Glandular epithelial cells | 7 | 0.687× | 0.279–1.688 | 0.677× | 0.659–0.704 |

**The point estimates disagree for every weighting tested, including every intermediate weighting.** Changing weights cannot reconcile these particular estimates. Sampling and model uncertainty could. The approximate ranges in the fourth column include one and come from the [earlier conservative calculation](../glutathione/results/tissue_uncertainty.tsv) allowing uncertain covariance. They do not test the difference between cell types. The final column only varies weights with the data fixed.

An alternate processing of the same stromal study gave 1.458× for the two-gene denominator. It shares data with the first analysis. Comparing pooled cells to unrelated uterine controls instead gave 1.035× and 1.081×. Comparing them to adjacent peritoneal tissue gave 0.991× and 0.758×. The [donor analysis](DONORS.md) explains why pooling answers a different question. There is no common-exposure comparison to healthy ovarian cells in these contrasts.

[Expression estimates](results/balance_means.tsv) · [Paired model inputs](../glutathione/results/tissue_scores.tsv) · [Uncertainty method](../glutathione/README.md)

## A clue about what the protein study measured

A public [PXD036497 sample sheet](https://github.com/bigbio/sdrf-annotated-datasets/blob/1d8c3d30c163b63814b29b82f33997733d1fe643/datasets/PXD036497/PXD036497.sdrf.tsv) identifies the ectopic specimens as **ovarian tissue**. The samples contain a mixture of cells. All 20 column names in the archived [GSE212787](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212787) RNA table match labels in this protein study annotation.

| Tissue in the annotation | Unpooled labels | Exact RNA column matches | Additional labels |
|---|---:|---:|---:|
| Ectopic tissue in the ovary | 11 | 7 | 4 |
| Uterine lining with endometriosis | 7 | 7 | 0 |
| Normal uterine lining | 6 | 6 | 0 |

The other 34 of 58 files come from two pooled labels. One has 30 fractions and the other four technical replicates. Treating those files as additional people would overstate the evidence. Individual identities were unavailable. Matching names cannot establish identical donors, explain how samples were selected, prove four more RNA libraries exist or determine the protein measurements actually included in Table S4. The source's different sample counts remain unresolved. [Counts](results/sdrf_overlap.tsv) · [Checks](results/sdrf_audit.json)

## Could four unseen profiles erase the RNA finding?

As a sensitivity analysis, keep the observed seven ovarian lesion profiles, their normalization and the six control uterine profiles fixed. Suppose four more lesion values could be anywhere. The median of 11 is the sixth value. Even putting all four additions at either extreme can only move that median between the **second and sixth** of the original seven. No individual values were filled in. These ranges are mathematical possibilities, without sampling error or adjustment for confounders.

Each row shows the median of a log-scale quantity in lesions minus the corresponding control median, transformed back to a ratio. A value of 1 means equality on that scale. In particular, a marker row compares the within-sample ratio to the marker panel across the two tissue groups.

| RNA quantity | Observed ratio, primary scale | Possible with four more, primary | Possible with four more, CPM |
|---|---:|---:|---:|
| GCLC | 0.057 | **0.053–0.082** | **0.064–0.082** |
| GCLC relative to four epithelial markers | 0.513 | 0.270–1.165 | 0.274–1.069 |
| GCLC relative to eight epithelial markers | 0.543 | 0.164–1.200 | 0.167–1.044 |
| GCLM | 2.085 | 1.841–2.218 | 1.511–1.856 |
| GSS | 0.664 | 0.552–0.934 | 0.550–0.773 |
| GSR | 1.271 | 1.035–1.475 | 1.006–1.350 |
| GPX4 | 1.432 | 0.894–1.564 | 0.823–1.357 |

All seven observed ovarian lesion GCLC values were below every uterine control on both scales before using markers. The possible medians still lie below every control. **The conclusion changes when accounting for the epithelial signal.** For both epithelial panels, the observed ratio is around half, and adding four arbitrary values can move it past one. Matrix, vascular and immune panels did not have this effect. Markers themselves can change with cell state. Dividing by markers cannot isolate epithelial cells or prove how much of the change comes from tissue composition.

Separate median directions can conceal whether the same profile has both changes. Six of seven ovarian profiles had lower GCLC and higher GCLM than every control on the primary scale, but only four of seven did on the CPM scale. The first count guarantees a majority even if all four additional values fail that joint condition. The second does not.

A shared marker denominator cancels from the log ratio of GCLM to GCLC within each sample. The strong difference in that ratio is therefore insensitive to this specific arithmetic change. Shifts in cell composition can still change the relative expression of the two subunits. A high ratio can result from very little GCLC.

[All gene and reference choices](results/label_bounds.tsv) · [Both conditions in the same sample](results/label_joint.tsv) · [Study note](LABEL_NOTE.md)

## Does higher relative GSR in mixed tissue resolve the cell result?

No. In the transcribed Table S4 comparing lesions to normal uterine tissue, GSR protein was 1.222× and the geometric mean of the two catalytic protein ratios was 0.490×. Their quotient was **2.495×**. Adding GCLM with equal weight reduces that quotient to 1.584×. Giving GCLM 67.1% of the weight, with the rest split equally, brings it to one. No such value has been established biologically. The analogous ratios based on mean log RNA expression were 6.091× and 2.962×.

A second calculation uses the **median of within-sample ratios** for the RNA data, with no offset added to the counts. These are different quantities from the mean log contrasts above. All counts used here were positive. The common unit of measurement in a sample cancels from the log contrast. With four arbitrary extra ovarian values, these comparisons remain possible.

| Choices in the synthesis denominator | Versus normal lining | Versus affected lining |
|---|---:|---:|
| Equal GCLC and GSS | 5.626–7.104 | 2.275–2.873 |
| Equal GCLC, GSS and GCLM | 2.930–3.459 | 1.851–2.185 |
| Every weighting of GCLC and GSS | 1.836–26.091 | 1.338–4.980 |
| Every weighting of GCLC, GSS and GCLM | **0.669–26.091** | 1.070–4.980 |

Against normal lining, whether relative GSR is higher depends on how much weight is assigned to the modifier. Against affected lining it stays higher in this particular all-sample median analysis. Restricting labels to the P suffix also allows a value below one against affected lining. The suffix alone does not verify menstrual phase.

The mixed-tissue findings do not show that recycling compensates for production. GSR expression does not measure GSR activity, NADPH availability or substrate supply. Increased recycling could maintain reduced GSH while new production fell. Faster oxidation or loss could produce the reverse pattern.

[Fixed choices](results/balance_fixed.tsv) · [Every weighting](results/balance_medians.tsv) · [Mean contrasts](results/balance_means.tsv) · [Decision record](BALANCE_NOTE.md)

## Other human data that warranted a closer look

A sample annotation, also called a Sample and Data Relationship Format (SDRF) sheet, describes the design and assays. It can flag a candidate without documenting every measurement.

| Accession | What the records show | Limitation |
|---|---|---|
| [PXD002845](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD002845) · [PMID 26654049](https://pubmed.ncbi.nlm.nih.gov/26654049/) | The 115 files have 16 study labels for stromal cells, five peritoneal, five uterine with disease and six control uterine. Each light sample has a heavy SILAC protein standard. | The heavy channel is pooled reference material. It does not measure incorporation into newly made glutathione. Individual protein intensities were unavailable for this check. |
| [PXD066685](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD066685) | Nineteen stromal labels include four endometriomas and five each from deep lesions, superficial peritoneal lesions and uterine lining. | The sheet lacks usable person identifiers. It cannot establish recovery or independent sample counts. |
| [PXD022354](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD022354) | Nine labels in three conditions and 17 files in a study of inflammatory stimulation of the 12-Z epithelial line. | A cell line and an exposure comparison do not supply follow-up across both primary cell types. |
| [PXD027648](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD027648) · IPX0003337000 | The project describes paired uterine tissues before and after two months of treatment. The sheet lists three pre-treatment codes and two post-treatment codes. None match across time and all also appear among the five control codes. Each code within condition occurs twice. | Pairing cannot be reconstructed reliably from the sheet. A post-treatment label cannot establish when an exposure ended or when its effect wore off. |
| IPX0004595000 | Positive and negative ion measurements on follicular fluid share the same 25 case and 25 normal-labeled samples. | Do not double the sample count or assume confirmed health or independence from other fluid studies. |

[Sample annotation inventory](results/sdrf_coverage.tsv) · [Protein standard](results/sdrf_standard.tsv) · [Project descriptions](results/sdrf_projects.tsv) · [Source pins](sdrf_sources.json) · [Design checks](PROTEOME_NOTE.md)

Of the 25 annotation tables covering 24 accessions, seven had treatment fields and one had a time-related field. The latter concerned follow-up in a different setting. None matched the specified glutathione or stop terms. In nine archived project descriptions, a glutathione hit concerned mammary fibroblasts and a recovery hit concerned ovarian cancer. Absence of a keyword in a sample sheet cannot rule out a measurement in another file.

## Technical checks and limits

- The [label calculations](label_limits.py) use log2(count divided by a median-ratio size factor plus 1) and log2(counts per million plus 0.5). Both use the [previous normalization and marker panels](lesions.py). An even-sample median averages the two middle log values. The four-marker panel contains EPCAM, KRT8, KRT18 and KRT19. The extended panel adds CDH1, KRT7, MUC1 and PAX8. The estimates are conditional on fixed normalizations. Fitting a new normalization to an expanded cohort could change them.
- The all-pairs statistic counts the fraction of test versus reference comparisons with the test higher, giving half credit for ties. Appending arbitrary log scores gives the widest bounds by making all those comparisons losses or wins. The mean-tie column gives the average log2 difference from the reference required in the extra profiles to erase the observed mean contrast. This algebraic value need not be biologically attainable.
- The [relative expression calculations](balance.py) take log2 GSR minus a weighted sum of log2 GCLC, GSS and GCLM, with weights nonnegative and summing to one. For mean log contrasts the extreme results occur at single-gene weights. For medians, rank order can change in between. Therefore evaluate all intersections of rank boundaries within each group and the weight domain. Inside a region of fixed order the median gap is linear. The [geometric argument](WEIGHT_REGION.md) also applies to extended median limits.
- A second [integer calculation](exact_ranks.py) checks the minima and maxima using the exact binary inputs to the ranking step, independently representing each intersection by a cross product. All 16 comparisons agreed within 0.0000000001 on the log2 scale and passed a separate grid check. This verifies arithmetic on the selected data. It supplies no biological precision.
- All sensitivity checks were exploratory, with the core findings already known. We did not compute a clinical threshold, infer a recovery rate or assume efficacy or safety from any expression score. See [what would identify the outcome](METHODS.md#endpoints).
