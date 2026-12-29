# How the question changed

[Current analysis](README.md) · [Data sources](SOURCES.md)

These four earlier research briefs document exploratory work from 28 and 29 December 2026. Codex (OpenAI) produced them without independent human review. The project has no patient intervention or evidence of a cure. They are archived here to make negative results and changes of direction public. The new code reproduces the glutathione study. It does not rerun these four earlier projects.

## 1. Can a virtual cell reliably predict a response?

[Read the two-page pilot](earlier/endometriosis-pilot.pdf)

A model using static [scGPT](https://doi.org/10.1038/s41592-024-02201-0) features distributed by [PertFuse](https://github.com/AI4VirtualCell/PertFuse/tree/151bb14efa7135301c11878891dbc75c544c9afa) predicted [LINCS](https://doi.org/10.1016/j.cell.2017.10.049) gene suppression responses. Of 4,326 consensus profiles from the [Himmelstein et al. release](https://github.com/dhimmel/lincs/tree/726793b5ce36576f6f17a0e015a4196113da270c), 4,194 mapped to embedding features. Overall prediction error on withheld genes was 2.31% higher than the training-mean baseline. It was higher in every fold. Across 3,369 shared genes, the rank correlation for reversing a lesion expression pattern was 0.085. The model failed the pilot's 0.20 criterion.

Even the list based on measured responses changed with the reference tissue. Of ten leading responses, seven held up in a comparison with uterine lining, zero in one with patient peritoneum and one in another stromal cohort. A separate ridge model sometimes distinguished lesions from uterine samples but failed the local specificity check. Neither list advanced. A predicted expression change alone cannot establish selective loss of a lesion.

## 2. Can clearance and regrowth be distinguished?

[Read the lesion and fertility report](earlier/endometriosis-model.pdf)

Only one of 18 matched ovarian lesion and uterine pairs in [GSE37837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37837) had both predicted directions for the iron-related genes TFRC and SLC40A1. A study of [HSD11B1](https://pubmed.ncbi.nlm.nih.gov/42151966/) motivated a second check. HSD11B1 RNA was higher in 15 of those 18 lesions and also rose in all four uterine differentiation series. Interference with a process used in uterine preparation could have consequences for fertility. These observations cannot estimate injury.

The broader report distinguishes shrinkage, temporary inactivity, loss of viable cells, regrowth at the same site and disease at a different site. It also considers tissue composition, vascular support, attachment, reproductive function and how different endpoints change a conclusion.

## 3. Does a temporary stress work in a simulation?

[Read the ferroptosis simulation](earlier/ferroptosis-model.pdf)

Changing one unmeasured assumption about how quickly gland cells recover changed simulated clearance from roughly 97% to between 12% and 51%, depending on the loss rule. In a different scenario, nearly a quarter of apparently quiet sites still contained viable cells. These are **conditional outputs of an artificial model**. They give no probability of treatment success and cannot guide exposures.

The model prompted a search for information about recovery after stress ends. The [human stromal response study](https://doi.org/10.1093/humrep/deaa363) did not supply both gland and stromal recovery curves. The lesion regression finding came from mice.

## 4. Does human evidence resolve the recovery times?

[Read the corrected human recovery report](earlier/human-recovery.pdf)

No verified comparison in that search measured post-exposure restoration across both lesion compartments, unaffected uterine cells and ovarian cells. In [GSE263897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263897), paired spatial signals for GPX4 were lower in four of five stromal comparisons and three of five gland comparisons, yet only two of five people had lower values in both. Processing affected the stromal result. GPX4 RNA also fell then rose during ordinary uterine differentiation in vitro. Neither observation is an enzyme recovery rate.

**Correction.** In [GSE213216](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213216), seven of the nine uterine profiles in the stromal contrast are labeled ENDO and two non-ENDO. The original description in the earlier technical notes misclassified the group as all affected. The correction is based on the [source manifest](https://github.com/NingyuSUN/endotarget-evidence/blob/414d8f53ca5a08ed4446d7577fd8c870c1cc89ad/v2/manifests/m0_GSE213216_samples.tsv). It changes the interpretation of the control group and leaves numerical results intact.

The RNA finding for GSR in four lesion cultures and five uterine controls led to the present question about production and recycling. These studies have been examined repeatedly. Any future confirmatory work should treat their results as already known.

Earlier briefs include their own citations. Original analysis and reporting are subject to the [project license](../LICENSE-docs.md). Credit the LINCS consensus release and [EndoTarget Evidence v2](https://github.com/NingyuSUN/endotarget-evidence/tree/414d8f53ca5a08ed4446d7577fd8c870c1cc89ad/v2) for the respective input summaries used in these comparisons.
