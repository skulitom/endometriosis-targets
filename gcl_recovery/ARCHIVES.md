# What did a broader search add?

**Human cells can raise glutathione during an exposure. We still cannot tell which cells recover first when exposure stops.** The distinction matters for endometriosis. A high reading at one time could reflect the baseline, synthesis, recycling, lower consumption, differences in survival or a combination of these.

This follow-up dropped the requirement that a record mention withdrawal. It also checked for studies that used broader language about oxidative stress. [Search decisions](SEARCH_NOTE.md) · [Additional checks](OMISSION_NOTE.md) · [Selected records](results/search_reviewed.tsv) · [Other cell and redox records](results/search_omissions.tsv) · [Sample annotations](PROFILES.md)

## What was measured in people or human cells

The readings below refer to accessible archived descriptions. Follow the links to check the originals. GSH usually refers to reduced glutathione. Some abstracts use the same abbreviation for total or unspecified glutathione. The distinction is preserved here where possible.

| Study | What the accessible record adds | What remains missing |
|---|---|---|
| [PMID 19895372](https://pubmed.ncbi.nlm.nih.gov/19895372/) | Human uterine stromal cultures had higher GSH under some hormonal and inflammatory conditions at 48 hours. | A value during exposure cannot time a return after removal. |
| [PMID 31439975](https://pubmed.ncbi.nlm.nih.gov/31439975/) | Cultures from 10 people with endometriosis and 10 controls. Some treatment conditions increased GSH. | I could not verify separate trajectories for lesion glands and stroma after treatment ended. [PMID 33678318](https://pubmed.ncbi.nlm.nih.gov/33678318/) reports oxidative markers in a similar design. Independence is unclear. |
| [PMID 28457937](https://pubmed.ncbi.nlm.nih.gov/28457937/) | The original lead concerns lower GCL protein in both classes of purified lesion cells. | The archived abstract leaves subunit identity and GSH production rates unresolved. |
| [GSE247695](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247695) | The study description highlights a glutathione metabolism pathway in paired peritoneal lesions and uterine lining from four people. | An RNA pathway score cannot distinguish new synthesis from recycling. |
| [PMID 20153468](https://pubmed.ncbi.nlm.nih.gov/20153468/) | Red cells in a 45-person surgical study had a greater fall in total glutathione under oxidative challenge in the endometriosis group. | Sensitivity during challenge in blood does not establish subsequent recovery in reproductive tissues. |
| [PMID 24746440](https://pubmed.ncbi.nlm.nih.gov/24746440/) | In 30 cases and 27 controls, endometriosis was associated with lower red-cell cytosolic total glutathione and more glutathione attached to membrane proteins. | The compartment and endpoint differ from free GSH in lesion cells. |

### Implications for ovarian comparisons

- [PMID 25376627](https://pubmed.ncbi.nlm.nih.gov/25376627/) reported lower glutathione in **follicular fluid** in 31 patients with endometriosis compared with 34 IVF controls. One follicle was sampled at retrieval. [PMID 30377403](https://pubmed.ncbi.nlm.nih.gov/30377403/) reported lower total GSH in the endometriosis group among 117 infertility patients overall. The abstract also uses the term “activity”. I could not establish a comparable group effect size from those records.
- [PMID 27250533](https://pubmed.ncbi.nlm.nih.gov/27250533/) reported higher **serum** glutathione at retrieval in the endometriosis group. [PMID 20945013](https://pubmed.ncbi.nlm.nih.gov/20945013/) describes differences by stage in early follicular serum. Differences in compartment, timing, eligibility and assay make a single pooled direction misleading.
- In the [separate MTBLS8621 analysis](REPRODUCTIVE.md), an extracellular signal tentatively assigned to the immediate GCL product was imprecise. These additional fluid reports do not validate that assignment. None establishes how fast an egg, granulosa cell or ovarian stromal cell would restore its intracellular GSH.

The findings give a reason to take ovarian vulnerability seriously. Neither fertility impairment nor protection by an intervention follows from them. Infertility controls should not be treated as a general healthy population.

### Check on the fluid surrounding lesions

[Polak and colleagues](https://doi.org/10.1016/S0301-2115(03)00076-9) reported **no significant difference** among four groups for peritoneal fluid glutathione. I combined the two stages and the two non-endometriosis cyst groups as an exploratory arithmetic check on the extracellular environment.

| Peritoneal fluid group | People | Mean ± sample SD in µmol/mL |
|---|---:|---:|
| Stage I or II | 11 | 0.22 ± 0.01 |
| Stage III or IV | 10 | 0.21 ± 0.05 |
| Follicular cyst | 17 | 0.24 ± 0.03 |
| Dermoid cyst | 12 | 0.23 ± 0.05 |
| Combined endometriosis, derived | 21 | 0.215 ± 0.035 |
| Combined other cysts, derived | 29 | 0.236 ± 0.039 |

The derived ratio of means was **0.913**. Moving each reported mean by up to 0.005 in either direction, consistent with rounding to the nearest hundredth, permits ratios of 0.873 to 0.954. **This range only describes rounding. It excludes sampling uncertainty** and cannot establish a population difference. The groups with other cysts do not supply a healthy control. A peritoneal fluid concentration provides no rate of cellular uptake, synthesis or return.

The pooled mean weights each stratum by its sample size. For the variance, add each within-stratum sum of squares and each stratum size times its squared deviation from the pooled mean, then divide by the combined sample size minus one. No participant records were reconstructed. [Numbers](results/search_fluid.tsv) · [Rounding calculation](results/search_audit.json)

**Correction to the frozen decision note.** The [omission note](OMISSION_NOTE.md) transposed the record identifier for the fluid question. The four reported strata are in [PMID 12860343](https://pubmed.ncbi.nlm.nih.gov/12860343/). [PMID 12875700](https://pubmed.ncbi.nlm.nih.gov/12875700/) concerns a different endpoint. The source check rejected the mismatch. The analysis now verifies the ID, group labels, group sizes, means, SDs, units and authors’ conclusion before calculating the contrast. The original decision note and digest are retained.

## How the search was checked

1. In the [four original archives](SOURCES.md#what-the-search-could-miss), inspect every match to an expanded list of glutathione and enzyme terms, including matches without endometriosis, timing or human terms. These archives contain 29,548 older PubMed records, 424 selected updates, 2,493 human GEO descriptions and 10,000 PMC titles.
2. In 10,742 DOI records from selected citation exports and 607 and 155 human entries in two ferroptosis indexes, require a reproductive term as well for that rule. The citation exports overlap. Human classification comes from the index field. The two indexes also overlap.
3. In all seven sources include records combining a reproductive term, an oxidative term and a timing term. Review the union of these rules. All 11 originally flagged records were among these **146 rows**. Primary classifications were 67 different endpoints, 31 animal studies, 21 other settings, 12 titles alone, eight extracellular records, four blood cell records, two measurements in reproductive cultures during exposure and one unclear specimen.
4. Two relevant records in the original ledger, [PMID 19498006](https://pubmed.ncbi.nlm.nih.gov/19498006/) and [PMID 33378529](https://pubmed.ncbi.nlm.nih.gov/33378529/), had escaped those rules. Add a check for oxidative terms with endometriosis and cell terms, even without glutathione or timing. This added **212 rows** including the two known omissions. They motivated the check and cannot measure its sensitivity.

Together the 358 rows cover 356 distinct identifier strings. Some studies have several identifiers. Twenty-one rows have identifiers in the original ledger. The follow-up adds no verified comparison of new production and reduced-pool return after common withdrawal across the target human groups. **This is a bounded search.** Some records are only titles. Archive text can be truncated, contain unrelated material or omit measurements. The dispositions are AI judgments based on available records, excerpts and titles, without independent human adjudication. The shorter topical labels in the fourth step are for finding leads. A record without supporting detail stays unresolved.

[Full patterns and checks](rescreen.py) · [Archive totals](results/search_counts.tsv) · [Selection audit](results/search_audit.json) · [Supplementary GitHub queries](expanded_queries.tsv) · [Source attribution](SOURCES.md#additional-archive-and-sample-annotations)

The recorded 163 GitHub searches helped locate terms, citations and sample sheets. Five reached their requested result limit. GitHub search is mutable and does not cover every file. The checks can reproduce the analysis of the archived inputs, not an identical future search ranking.
