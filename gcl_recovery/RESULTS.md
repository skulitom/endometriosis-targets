# Results guide

[Study summary](README.md) · [Methods](METHODS.md) · [Data sources](SOURCES.md)

Every number below describes a specific comparison. A study that measured only expression cannot answer which cells survived withdrawal. The symbols C and M in tables stand for GCLC and GCLM. A relative M/C change divides their respective fold changes. It does not count bound enzyme complexes. NA indicates a missing, inapplicable or deliberately withheld value.

## The question directly asked

| Files | Interpretation |
|---|---|
| [Decision](results/decision.json) · [Required comparisons](results/estimability.tsv) | Both cell types have missing recovery and production estimates across like-for-like uterine controls and ovarian cell groups. A 0 in the study count is a statement about the screen. A missing rate remains unknown. |
| [Evidence ledger](results/evidence.tsv) | 43 manually assessed leads and contextual studies with the exposure status, cell type, measurement, limitation and link. |
| [Human example at removal](results/human_removal.tsv) · [Figure audit](results/human_removal_design.json) | HepG2 cells illustrate why one later observation of total glutathione cannot give an individual recovery time or new production. |
| [Six-time storage example](results/storage.tsv) · [Direction counts](results/storage_directions.tsv) | In six stored red-cell series, the median within-series change from day 7 to 41 was 1.33× for the GCL product and 0.69× for glutathione. Five series showed opposite directions. Neither signal measures flow through a reaction. |

## Timed uterine evidence and ovarian fluid

The [follow-up report](REPRODUCTIVE.md) explains the source contrasts and their reconstruction. These results are different parts of the question. They cannot be joined to infer a time course.

| Files | Interpretation |
|---|---|
| [Organoid stages](results/organoid_stages.tsv) · [Parallel conditions](results/organoid_control.tsv) · [Validation](results/organoid_check.json) | Human uterine epithelium at 24 and 48 hours of hormone withdrawal. Each source test has its own reference. |
| [Fluid signals](results/fluid_product.tsv) · [Coverage](results/fluid_coverage.tsv) · [Chemical audit](results/fluid_check.json) | The candidate precursor in 19 ovarian endometriosis and 23 control profiles has a highly skewed distribution. |
| [Three references](results/RNA_references.tsv) · [Unknown links](results/RNA_unknown_pairs.tsv) · [Probe robustness](results/paired_consistency.tsv) | The difference in lining from affected versus control groups contributes to the total tissue contrast. The possible pairing counts are conditional bounds. |
| [Marker sensitivity](results/epithelial_sensitivity.tsv) · [Diagnosis in uterine lining](results/uterine_diagnosis.tsv) · [Cycle-matched background](results/cycle_matched.tsv) · [Matching audit](results/cycle_match_check.json) | Strict matching by menstrual phase and scan date leaves sparse strata. Few genes resemble GCLC in both phase response and normal tissue staining. |
| [Metabolite catalogs](results/metabolite_catalogs.tsv) · [Flags](results/metabolite_flags.tsv) · [Coverage](results/metabolite_search.json) · [Further searches](additional_queries.tsv) | Six endometriosis matches in the selected public metabolite resources. Workbench annotation sets were available for only 734 of 1,890 human titles. |

## Further tests of a uterine or ovarian reference

[Read the interpretation and methods](REFERENCES.md). The comparisons remain separate from the [lesion decision](results/decision.json).

| Files | Interpretation |
|---|---|
| [Three references](results/epi_reference.tsv) · [Other genes](results/epi_background.tsv) | At 48 hours both GCL RNAs were lower, split or both higher depending on the comparison. |
| [Pairwise differences](results/epi_pairs.tsv) · [Directions](results/epi_directions.tsv) · [State omissions](results/epi_leave_one_out.tsv) · [Composition](results/epi_composition.tsv) · [Panel audit](results/epi_audit.json) | The tissue atlas and organoid time course use distinct epithelial labels. Time-specific fractions cannot recover time-specific gene expression. |
| [Stromal estimates](results/state_lining.tsv) · [Contrasts](results/state_balance.tsv) · [Design](results/state_audit.tsv) · [Broader cells](results/state_comparators.tsv) | Early decidualized stroma in the uterine lining, with no withdrawal times. |
| [Ion coverage](results/ion_check.tsv) · [Candidates](results/ion_matches.tsv) · [Group results](results/ion_context.tsv) · [Cross-mode readings](results/ion_labels.tsv) · [Audit](results/ion_audit.json) | The processed fluid tables did not resolve GSH or GSSG. |
| [Search log](context_queries.tsv) · [Secondary triage](results/secondary_leads.json) | Discovery only. No kinetic estimates from generated summaries. |

## Donor contributions and peritoneal references

[Results, assumptions and verification](DONORS.md)

| Files | Interpretation |
|---|---|
| [Contributor counts](results/donor_sources.tsv) · [Coverage](results/donor_coverage.tsv) · [Mix](results/donor_mix.tsv) · [Audit](results/donor_audit.json) | GSE179640 has only three control donors. Both classes in lesion and own lining are represented for seven peritoneal and two ovarian lesion donors. |
| [Components](results/donor_components.tsv) · [Sites](results/donor_site.tsv) · [Scale check](results/donor_scale.tsv) · [Gene counts](results/donor_complexity.tsv) | A lower average with more detections means less average signal per detection on the reported scale. Capture and normalization can change this quantity. |
| [Separate matches](results/donor_background.tsv) · [Common matches](results/donor_common.tsv) | The epithelial GCLC quotient is close to 1 against adjacent peritoneal tissue. The ranking depends on the reference. |
| [Limits](results/donor_bounds.tsv) · [Joint](results/donor_joint.tsv) · [Paired](results/donor_pair_directions.tsv) · [Variation](results/donor_heterogeneity.tsv) | Individual directions are unidentified from pooled RNA. Mathematical bounds describe feasible allocations under stated assumptions. |
| [Stromal model](results/donor_stromal.tsv) · [Additional ovarian comparisons](results/donor_ovary.tsv) | A second processing of the same study gives an eight-pair stromal RNA estimate. Twelve more kinetic comparisons for theca and ovarian epithelial cells remain unresolved. |

## Whole tissue versus a cell type

| Files | Interpretation |
|---|---|
| [Protein and RNA](results/bulk_protein.tsv) · [Subunit contrast](results/protein_split.json) · [Audit](results/bulk_audit.json) | The reported protein effects on the log2 scale are −1.797 and +0.937. Adjusting the 7,979 reported p values gives 0.00010 and 0.03388. The modifier-to-catalytic fold ratio is 6.65. |
| [Count reanalysis](results/bulk_RNA.tsv) | The unoffset count ratio differs by a geometric factor of 26.67 for ectopic versus control. Only 1 of 1,716 same-size label assignments gives an absolute mean log-ratio contrast at least this large. This post hoc rank lacks verified independent donor labels and cannot validate a classifier. |
| [Marker panels](results/marker_sensitivity.tsv) | Comparing the GCLC protein fold with the geometric mean of four or eight epithelial markers gives 1.45× or 0.95× respectively. Marker levels can vary within cells. This sensitivity analysis does not estimate epithelial protein. |
| [Pooled classes](results/pooled_cells.tsv) · [Subunit split](results/pooled_split.tsv) · [Composition](results/mixing.tsv) | Separating cell capture proportions from average signals changes the result, especially in ovarian lesions. The source contains very few ovarian epithelial cells. |
| [Cell-specific estimates](results/cell_subunits.tsv) · [Joint uncertainty](results/cell_split.tsv) | The paired GCLC RNA estimates in stroma and epithelium have conservative simultaneous ranges of 0.60–1.60 and 0.63–1.58. A separate, partially paired stromal comparison gave 0.60× (range 0.42–0.86), with GCLM at 0.74×. No comparable epithelial estimate there. |
| [Primary cultures](results/primary_cultures.tsv) | In GSE87809, four lesion stromal and five uterine cultures give a relative M/C shift of 1.61×, with overlapping profiles. In GSE192636, ovarian endometriosis versus tubal infertility gives 1.05× in granulosa cells. |
| [Matched tissue](results/paired_tissue.tsv) · [Probe choices](results/paired_probes.tsv) | In GSE37837, 4/18 people showed both directions. The mean M minus C difference becomes negative for one of four probe combinations. For GSE11691 both combinations give a negative difference. |
| [Additional ovarian studies](results/ovarian_tissue.tsv) | GSE105764 and GSE86534 have the two directions in their aggregate ovarian lesion versus uterine contrasts. Only the GSE105764 GCLM comparison passes a source-adjusted 0.05 cutoff. Group means do not identify how often both changes occur in the same person. Adjacent ovarian tissue is not a disease-free control. |

## Controls and alternative explanations

| Files | Interpretation |
|---|---|
| [Staining](results/staining.tsv) · [Background](results/staining_floor.tsv) · [Paired annotations](results/staining_paired.tsv) · [Atlas audit](results/staining_audit.json) | In HPA 25.1, all available stains fall below detection for 59% of genes in uterine stroma and 64% in ovarian stroma. Among 7,581 genes with two positive uterine gland annotations and two stromal annotations, 2,690 have both stromal stains below detection. |
| [Staining-matched proteins](results/staining_matched.tsv) · [RNA-matched proteins](results/RNA_matched_protein.tsv) | Only 2 of 194 staining- and rating-matched proteins fell further than GCLC. Among the nearest 200 matches using control RNA, 2–6 fell further, depending on the distance measure. Matched proteins are comparisons, not additional study participants. |
| [Pathology-negative controls](results/cycle_controls.tsv) · [Cycle sensitivity](results/cycle_sensitivity.tsv) | The 5.20× relative M/C difference persisted in direction for all nine probe combinations and after omitting each sample. The early and mid-secretory comparisons gave 3.32× and 7.66×. |
| [Uterine differentiation](results/uterine_series.tsv) · [Separate schedules](results/uterine_schedules.tsv) · [Stromal phase](results/phase_stroma.tsv) | The four biopsy series show the split at hours 9 and 12. In a separate two-schedule comparison, 3/6 control donors have both changes. Two additional stromal models give lower secretory GCLC RNA (0.44× and 0.53×). |
| [Ovarian coverage](results/ovarian_coverage.tsv) | An average positive for both genes does not imply both were observed in the same cell. The rounded frequencies require some co-detection in one granulosa donor code. No ovarian recovery or oocyte tolerance can be inferred. |

## A baseline assumption tested in human cancer cell lines

[Read the interpretation and methods](POOL.md). The outputs below concern ordering baseline glutathione in other human cells. The lesion recovery fields remain empty.

| Files | Interpretation |
|---|---|
| [Coverage](results/pool_coverage.json) · [Within-lineage counts](results/pool_pairs.tsv) · [Uncertainty](results/pool_uncertainty.json) · [Alternate checks](results/pool_checks.tsv) | Matched protein, expression and metabolite measurements. Pairs can share the same line. |
| [Separation](results/pool_spacing.tsv) · [Rank matching](results/pool_overlap.tsv) · [RNA to protein](results/pool_agreement.tsv) · [Chance expectation](results/pool_random_alignment.tsv) | Exploratory dependence on the size of the rank gap and agreement across measurement levels. |
| [Ordering models](results/pool_ranks.tsv) · [Held-out results](results/pool_folds.tsv) | Comparisons within withheld lineages, without a lesion prediction. |

## Assumptions and identifiability

| Files | Interpretation |
|---|---|
| [Conditional capacity limits](results/capacity_limits.json) · [Hypothetical binding examples](results/capacity_examples.tsv) | Group protein contrasts inserted into two explicitly hypothetical models. Neither estimates enzyme activity or treatment response. |
| [Artificial example definitions](results/artificial_metadata.json) · [Clocks](results/artificial_clocks.tsv) · [Curves](results/artificial_curves.tsv) | Lower production is compatible with a faster, equal or slower fractional return. All times are arbitrary. |
| [Artificial paths](results/artificial_indistinguishable.tsv) · [Limits](results/artificial_limits.tsv) | Identical reduced and oxidized pools throughout follow-up can hide opposite orderings of gross production. The last two rows of the limits table are separate labeling examples. |
| [Artificial denominators](results/artificial_denominators.tsv) | Full recovery per surviving cell coincides with closure of only one sixth of the original population’s deficit. This illustrates a possible selection effect. |

## Search record

[Discovery summary](results/discovery.json) · [Search terms](searches.tsv) · [Archive counts](results/archive_counts.tsv) · [Archive flags](results/archive_flags.tsv) · [Additional text counts](results/supplement_counts.tsv) · [Additional text flags](results/supplement_flags.tsv)

A flag means the words appeared in the same record. It does not place those measurements in the same experiment. [Screening notes](SOURCES.md#what-the-search-could-miss) explain close calls and constraints.

## Additional human records and study design

[Archive follow-up](ARCHIVES.md) · [Design and weighting analysis](PROFILES.md)

| Files | Interpretation |
|---|---|
| [Screen counts](results/search_counts.tsv) · [Selection audit](results/search_audit.json) · [First review](results/search_reviewed.tsv) · [Other redox records](results/search_omissions.tsv) | Removing the recovery term requirement and adding cell and redox terms yielded 358 rows. Two records reported changes during exposure in reproductive cell cultures. None established the target comparison. |
| [Peritoneal fluid](results/search_fluid.tsv) | Glutathione concentration in groups with endometriosis or other cysts. The last two rows combine published summaries. The source is PMID 12860343. |
| [Sample sheets](results/sdrf_coverage.tsv) · [Project descriptions](results/sdrf_projects.tsv) · [Audit](results/sdrf_audit.json) · [SILAC standard](results/sdrf_standard.tsv) | Check what a treatment label, technical replicate or heavy standard means before inferring a time course. |
| [Tissue labels](results/sdrf_overlap.tsv) · [Median sensitivity](results/label_bounds.tsv) · [Joint directions](results/label_joint.tsv) | All 20 RNA column names matched unpooled labels. Four additional labels belonged to ovarian lesions. GCLC remained lower across arbitrary additions on fixed scales, but the direction became uncertain relative to epithelial markers. |
| [Mean scores](results/balance_means.tsv) · [Fixed denominators](results/balance_fixed.tsv) · [Changing weights](results/balance_medians.tsv) | The paired stromal and epithelial point estimates for relative GSR expression go in opposite directions for all weights. No enzyme activity, compensation or speed is implied. |

## Registry outcomes and availability

[What the registered measurements mean](REGISTRIES.md) · [Selection and overlap](results/registry_audit.json)

| Files | Interpretation |
|---|---|
| [Coverage by registry](results/registry_coverage.tsv) · [66 disease records](results/registry_named.tsv) · [Other follow-up endpoints](results/registry_timing.tsv) | Among the 1,843 fertility registrations, 66 named endometriosis or related lesion terms in title or condition. All 66 had outcome text. Three mentioned broader oxidative measures. None listed the glutathione or related enzyme terms. |
| [Candidates](results/registry_candidates.tsv) · [Other titles](results/registry_titles.tsv) | Protocol summaries, eligibility, outcome text and posted results can give different answers. A keyword hit does not verify measurement. Dates and specialty coverage differ. |
| [Cumulus cell expression](results/registry_cumulus.tsv) | Seventy people started the study. The result description refers to 109 samples. The assay concerns GPX3 RNA. No participant-level test or GSH recovery estimate follows. |
