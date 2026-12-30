# Would a registered outcome answer the recovery question?

**I could not verify a study that measured how fast either lesion cell type makes or restores glutathione after treatment ended.** Registered outcomes did help clarify the GCL question. One study planned to look at both GCL subunits in human ovarian cells. A different one posted a related antioxidant gene measurement. Neither supplies a healthy ovarian recovery curve.

This is an exploratory check of selected archived records. A protocol can describe a measurement that never takes place. The linked live records may have changed. I could not verify them directly in this environment.

[Study IDs](results/registry_named.tsv) · [Outcome review](results/registry_candidates.tsv) · [Coverage](results/registry_coverage.tsv) · [Title leads](results/registry_titles.tsv) · [Design and limitations](#what-the-registration-search-can-miss)

## The strongest ovarian leads

### GCL in granulosa cells

[IRCT20191226045899N1](https://en.irct.ir/trial/44573) mentions **GCLC and GCLM expression in granulosa cells** in its protocol summary. These cells support the developing egg. The participants have polycystic ovary syndrome (PCOS). The primary outcome field names hormonal and oxidative stress indices with a 40-day time entry. That time cannot automatically be assigned to each gene measurement.

This is a lead for gene expression in another ovarian condition. It cannot establish GCL activity, new glutathione production or recovery after withdrawal. Assuming PCOS is a healthy comparator would also be inappropriate.

### Posted RNA results in cells surrounding the egg

[NCT02606500](https://clinicaltrials.gov/study/NCT02606500?tab=results) reports gene expression in **cumulus cells** around mature oocytes. The listed enzyme was glutathione peroxidase 3 (GPX3). Peroxidases use reducing equivalents to counter peroxides. An RNA measurement of this enzyme does not measure the rate at which GCL makes its product.

| Registry group | People enrolled in group | Cumulus samples described | Mean GPX3 RNA ± SD in relative units |
|---|---:|---:|---:|
| Study group, obesity | 35 | 53 | 0.66 ± 1.31 |
| Control group, normal weight | 35 | 56 | 0.33 ± 0.25 |

The result field labels 53 and 56 as participants. The population description calls them **samples**. The enrollment and participant flow fields agree on 70 people starting the study. There cannot be 109 independent participants from these groups. How many people contributed samples to this particular assay and which samples came from the same person remain unclear. We therefore report the summaries without calculating a person-level test.

The comparison concerns groups having fertility treatment. Normal weight cannot establish a healthy ovarian reference. A reporting window for a gene endpoint cannot be converted into elapsed time since treatment stopped. [Aggregate table](results/registry_cumulus.tsv)

### An actual timing clue concerns whole blood

[NCT04160611](https://clinicaltrials.gov/study/NCT04160611) mentions total glutathione in **whole blood**. It describes blood collection before medication, immediately before the procedure and two hours after it, while the outcome time field says three hours after surgery. Follicular fluid was sampled at the procedure. I could not verify repeated intracellular GSH measurements in ovarian cells, a time at which drug effects ended or posted values in this snapshot. Even sequential blood measurements would not determine a lesion cell’s production rate.

## What the search found in endometriosis

In the fertility collection, 66 of 1,843 registrations had an endometriosis, endometriotic or endometrioma term in the supplied title or condition. All 66 had some structured outcome text. Three had a broader oxidative term among those outcomes. None matched the glutathione or related enzyme terms there, including GCL and GPX.

| Source in the fertility collection | Registrations | Named in title or condition | Named with oxidative outcome term | Glutathione or enzyme outcome term, any condition |
|---|---:|---:|---:|---:|
| ClinicalTrials.gov | 1,049 | 33 | 1 | 2 |
| Iranian Registry of Clinical Trials (IRCT) | 612 | 23 | 2 | 10 |
| Clinical Trials Information System (CTIS) | 61 | 4 | 0 | 0 |
| ISRCTN | 9 | 0 | 0 | 0 |
| EudraCT | 112 | 6 | 0 | 0 |
| **Total** | **1,843** | **66** | **3** | **12** |

**Three records illustrate why a simple keyword search can mislead.** Searching the entire record found 646 registrations with a disease term and 19 with a glutathione or related enzyme term. Only three records matched both. In [NCT05393011](https://clinicaltrials.gov/study/NCT05393011), [IRCT20170923036334N7](https://en.irct.ir/trial/87649) and [IRCT20210207050279N1](https://en.irct.ir/trial/74508), the eligibility language excludes endometriosis or requires its absence. The enzyme mentions concern peroxidase. Across the full collection, 563 registrations mentioned the disease in eligibility without naming it in the title or condition. Those mentions can indicate inclusion, exclusion or other restrictions.

Of the 12 glutathione-related protocol outcome matches, eight referred to peroxidases. Three were PCOS studies listing glutathione before and around eight weeks of intervention ([one](https://en.irct.ir/trial/67098), [two](https://en.irct.ir/trial/6150), [three](https://en.irct.ir/trial/6130)). The remaining match was the whole-blood protocol above. None supplied the common follow-up we were looking for.

### The three broader oxidative matches

- [NCT05460858](https://clinicaltrials.gov/study/NCT05460858) and [IRCT20210619051619N1](https://en.irct.ir/trial/56973) list total antioxidant capacity and superoxide dismutase in plasma and follicular fluid. The plasma schedule mentions six weeks after intervention. The ClinicalTrials.gov description also specifies six weeks during treatment. That wording cannot verify a six-week interval after exposure stopped. The fluid endpoint is around egg retrieval.
- These two registrations may describe the same study. Both give a target of 140. All nine normalized outcome names and primary or secondary roles match, including six exact timing fields. Neither archived record contains the other’s identifier. The two registrations are kept separate without claiming replication. A broader check returned 17 cross-registry pairs with identical sorted outcome names using at least two distinct names. Common outcomes can coincide by chance.
- [IRCT20261023071526N1](https://en.irct.ir/trial/94295) lists total antioxidant capacity, total oxidant status and an oxidative stress index in serum or follicular fluid. These measurements near the end of the intervention or egg retrieval do not isolate either glutathione pool.

Two of the 33 named ClinicalTrials.gov entries had posted outcome text in the archive. [NCT04173169](https://clinicaltrials.gov/study/NCT04173169?tab=results) and [NCT04039204](https://clinicaltrials.gov/study/NCT04039204?tab=results) report clinical outcomes including live births. They do not establish fertility safety for the mechanism being considered here. They supplied no verified joint glutathione comparison. We did not estimate an effect on pregnancy or live birth.

### Was there follow-up after treatment or evidence about recurrence?

After seeing those results, I searched the 66 named records again for alternative assay words and terms for cells, treatment completion, withdrawal or recurrence. I checked [11 matches to this additional rule](results/registry_timing.tsv), including the three oxidative records above.

- [IRCT20261023071526N1](https://en.irct.ir/trial/94295) also lists granulosa cell gene expression, including DR5, on the day of retrieval after intervention completion. The same registration’s fluid measurements cannot be interpreted as GSH inside those cells.
- [IRCT20091012002576N26](https://en.irct.ir/trial/62177) specifies ultrasound assessment of uterine lining thickness five days after the intervention ends. [IRCT20251221068398N2](https://en.irct.ir/trial/88235) lists safety and tolerability checks including six and twelve months after the last injection. Neither schedule supplies the requested biochemical measurements.
- [NCT04481321](https://clinicaltrials.gov/study/NCT04481321) lists imaging follow-up for lesion changes or recurrence over ten years. It is an example of a relevant longer-term endpoint. Its archived record does not establish a link between recovery of glutathione and recurrence, or a recurrence rate after temporary treatment.

Some records simply list biochemical factors. These descriptions cannot rule out additional assays. The review counts registration records, without inferring anyone received an intervention or completed a follow-up visit.

## What the registration search can miss

**The detailed fertility collection covers only part of the relevant research.** A separate 6,198-entry women’s health title collection labeled 975 entries with an endometriosis search domain. The titles of 775 contained a disease term. Only 25 of those 775 IDs occurred in the detailed fertility collection. Different dates, query criteria, countries and types of research affect overlap. The title set cannot estimate recall or prevalence across all registrations.

[The title leads](results/registry_titles.tsv) include [NCT07182643](https://clinicaltrials.gov/study/NCT07182643) on tissue and fluid biomarkers, [NCT05496218](https://clinicaltrials.gov/study/NCT05496218) and [NCT02337816](https://clinicaltrials.gov/study/NCT02337816) on metabolomics, and [NCT02058212](https://clinicaltrials.gov/study/NCT02058212) on antioxidants. The snapshot did not flag posted results for the 11 title leads. The titles alone leave assay, timing, tissue and publication details unresolved. Three stromal cell title hits concern adenomyosis, a different condition.

An older, separate set of 1,567 Pan African Clinical Trials Registry records, with registration years from 2008 through 2018, yielded one disease match in a title or condition, PACTR201602001467322. Its primary outcome concerned implantation. There were five hits in outcome fields for glutathione-related terms, including transferases, without overlap with that disease match.

In a further check, 57 individual study files covered 52 distinct NCT numbers. [NCT05628766](https://clinicaltrials.gov/study/NCT05628766) mentioned glutathione in context. The listed thiol and disulfide measure cannot quantify reduced glutathione specifically. This was a text check on selected files only. Do not add any of the collections together as independent studies.

### Reproduction and field definitions

[Initial note](REGISTRY_NOTE.md) · [Decisions after inspecting sources](REGISTRY_SCOPE.md) · [Queries](registry_queries.tsv) · [Source pins](registry_sources.json) · [Code](registry.py) · [Audit](results/registry_audit.json) · [Tests](test_registry.py)

- The [fertility collection](https://github.com/obeybasedata/fertility-trials-platform/tree/2e2317de05551747a74e8c05626fec8da8869eef) carries retrieval dates of 23–30 December 2026. The [title collection](https://github.com/corydugan/clinical-trials-womens-health-radar/tree/afc04f26f29b8c7b135df43d93d4e00903603cb6) is dated 20 December 2026. The [older PACTR export](https://github.com/samyama-ai/clinicaltrials-etl/tree/253288793fbe60e5b014e3d9225f1292ddf310a3/batch/pactr) is line-delimited JSON. These are third-party archives. The public analysis includes study IDs, aggregate summaries, classifications and links. It does not republish trial files or contact lists.
- A registration is one distinct identifier per registry. Use the supplied title and condition fields for disease names. Keep full-record matches separate from eligibility, summaries, protocol outcomes and posted outcome fields. Count records with a hit, irrespective of repetitions. Remove case, Unicode and whitespace differences before matching. The headers ending in `GSH` denote the full set of glutathione and enzyme search terms in [the code](registry.py), including GPX. No such column is a concentration. Broader oxidative terms are separate. A timing flag is a text cue only. The additional_terms field records the broader, post hoc check for wording about cells, assays, follow-up and recurrence. The [readings](registry_timing.tsv) concern the matching records, some of which are also in the primary review. These English-language patterns can miss translations or uncommon abbreviations.
- For ClinicalTrials.gov, use the protocol outcomes module separately from the results outcome measures module. Among the 1,049 records, 56 had a results module with outcome text. That is the only source in the main set for which we checked structured posted results. Check IRCT primary and secondary outcome sections, ISRCTN outcomes, EudraCT E.5.1 and E.5.2 fields and their timing subfields, and CTIS endpoint fields. Two EudraCT entries lacked text in the selected fields. In the PACTR export use primary and secondary outcomes and the separate results field. A blank, a missing field and a negative assay have different meanings.
- Keep every record with a glutathione or related enzyme term anywhere in the detailed collections. Also keep disease names in title or condition with any oxidative term anywhere in the record. The [review](registry_review.tsv) covers these 30 records across the fertility and PACTR collections. For titles, keep every direct term and broaden within the disease domain to include redox, cell, biomarker and metabolism terms. Individual NCT files were selected by recognizable registration filenames from searches AK and AM. Ten of the 109 discovery queries reached the requested result limit. Other files and live records may contain additional information.
- The review was performed by an AI assistant, with no independent human review. I could not directly confirm the registry entries at ClinicalTrials.gov or IRCT because requests were denied. The matching and arithmetic checks verify what is in these snapshots. They do not verify data entry accuracy, recruitment, actual measurements or study conduct.
