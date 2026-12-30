# Does glutathione recover more slowly in endometriosis lesions?

**We cannot yet tell for either cell type.** Human data support a closer look at glutamate–cysteine ligase (GCL), the enzyme that starts glutathione production. No comparison I could verify measured both new production and recovery of reduced glutathione after the same temporary treatment ended in lesion cells, unaffected uterine cells and healthy ovarian cells.

**30 December 2026 · Exploratory analysis by Codex (OpenAI) · No independent human review**

[Read the eight-page brief](gcl-recovery.pdf) · [Download the interactive report](https://raw.githubusercontent.com/skulitom/endometriosis-targets/main/gcl_recovery/gcl-recovery.html) · [Rebuild the reports](METHODS.md#reading-copies)

Save the HTML file and open it in a browser to change the reference group, see RNA detections, compare synthesis and recycling genes, examine the cell mix or try a mathematical example. The controls and tables work offline.

[Trial registry findings](REGISTRIES.md) · [Synthesis and recycling checks](PROFILES.md) · [Wider search and human cultures](ARCHIVES.md) · [Lesion cells and donor comparisons](DONORS.md) · [Timed uterine study and ovarian fluid](REPRODUCTIVE.md) · [Cell states and choice of reference](REFERENCES.md) · [Results and data tables](RESULTS.md) · [Methods and reproduction](METHODS.md) · [Sources and coverage](SOURCES.md) · [Earlier work on synthesis and recycling](../glutathione/README.md)

## How the synthesis and recycling signals compare

In the paired peritoneal lesion study, expression of GSR, which helps recycle glutathione, relative to two genes involved in making it was **1.26 times as high in stroma and 0.69 times as high in glandular cells** as in each person’s own uterine lining. The point estimates disagree even if we vary the importance of GCLM. Both estimates have wide uncertainty. This comparison gives no shared direction for the two cell types and cannot measure either rate. [See the expression and sample checks](PROFILES.md)

A wider review flagged 358 archive rows, including two reports from the original study list in which human reproductive cell cultures increased glutathione under some treatment conditions. Neither verified how the cells recovered after withdrawal. Other studies found lower glutathione in ovarian follicular fluid with endometriosis. Those results leave the safety of ovarian cells unresolved. [Read the broader archive search](ARCHIVES.md)

**Trial records help explain the gap.** In a selected fertility collection, 66 registrations named endometriosis or related lesion terms in the title or condition. Three listed oxidative outcomes. None listed the glutathione or related enzyme terms we checked. A separate ovarian protocol named both GCL genes in granulosa cells from patients with PCOS. The [registry review](REGISTRIES.md) explains why this cannot supply a healthy ovarian recovery time. Other studies could still have measured it.

## What the human lesion cells show

In one single-cell study, a larger fraction of peritoneal lesion cells had detectable GCLC RNA than in unrelated uterine controls, yet average GCLC was lower. Dividing the average by the fraction with a detection gave **63% of the control signal in stromal cells and 80% in epithelial cells**. Using adjacent peritoneal tissue from people with endometriosis instead gave **84% and nearly 100%**. Adjacent tissue itself showed a similar reduction against uterine controls.

Seven people contributed both cell classes in both peritoneal lesions and their own uterine lining. The pooled counts permit lower GCLC detection in both lesion classes for all seven and also the opposite for all seven. These are possible allocations of RNA detections. They leave the actual individual patterns unresolved. [See the counts, comparison tissues and donor checks](DONORS.md)

## What a real withdrawal experiment showed

In [six human uterine epithelial organoid lines](https://doi.org/10.1016/j.stem.2026.04.005), estimated GCLC RNA fell to **49% at 24 hours and 47% at 48 hours** relative to the stage just before hormone withdrawal. Yet the parallel comparison put it at **126% of the no-hormone cultures at 48 hours**, down from 281%. A fall from an elevated starting point can be mistaken for a deficit. The study measured a response to hormones. These data cannot establish recovery after ferroptotic stress or the amount of glutathione produced.

When compared with the stage **before differentiation**, the same study at 48 hours gives a third picture. GCLC was 0.77× and GCLM was 1.13×. That resembles the opposing directions in the whole-tissue lesion result below. This example in uterine cells shows why we cannot read a disease-specific vulnerability from the two signs. The companion single-cell series begins at 48 hours, too late to observe the initial fall. [Three references, epithelial states and two stromal cohorts](REFERENCES.md)

In an [IVF study](https://www.ebi.ac.uk/metabolights/MTBLS8621), a signal tentatively attributed to the immediate product of GCL had a geometric mean ratio of **0.97×** in ovarian endometriosis versus infertility controls. The 95% interval spanned **0.35 to 2.69**. This is fluid around the egg. No intracellular rate, equivalent response or fertility protection can be inferred. [See the time points, chemical checks and control comparisons](REPRODUCTIVE.md).

## What changed in lesion tissue

An [earlier human study](https://doi.org/10.1016/j.freeradbiomed.2017.04.362) reported lower GCL protein in both purified lesion cell types. The study compared stromal support cells and gland-lining epithelial cells separately with uterine cells from controls. Its accessible abstract leaves open which part of the enzyme changed.

I found a [public transcription of a second study’s protein table](https://github.com/rinaden/endometriosis-ECM/blob/61ce0d632f7356fb8aa43ec9b72b8f9dbc28d4ee/results/protein/EC_vs_NC_DEPs.csv). It separates the part that catalyzes the reaction, GCLC, from the part that can increase its activity, GCLM. They went **in opposite directions** in whole tissue.

| Human comparison | GCLC | GCLM | What was measured |
|---|---:|---:|---|
| Lesion vs control uterine tissue, supplementary Table S4 | **0.288×** | **1.915×** | Protein, cell types mixed |
| Lesion vs control uterine tissue, 7 vs 6 profiles from the linked RNA study | 0.071× | 1.875× | RNA, cell types mixed |
| Peritoneal lesion stroma vs own uterine stroma, 8 pairs | 0.980× | 0.738× | Donor-level RNA estimate |
| Peritoneal lesion glands vs own uterine epithelium, 7 pairs | 1.000× | 1.068× | Donor-level RNA estimate |
| Uterine lining without reported pelvic pathology, secretory vs proliferative, 10 vs 17 samples | 0.272× | 1.415× | RNA across menstrual phases |

Each row is relative to its own reference. A value of 1 means no estimated change. Do not divide across rows. The matched uterine samples came from people with endometriosis. The first two rows share a study context. The original spreadsheet and individual protein data were unavailable for independent confirmation.

[Protein and RNA](results/bulk_protein.tsv) · [RNA sensitivity checks](results/bulk_RNA.tsv) · [Paired estimates and uncertainty](results/cell_subunits.tsv) · [Cycle effects](results/cycle_controls.tsv)

## Why the result deserves attention

- All seven lesion profiles showed a higher GCLM-to-GCLC RNA ratio than all six control profiles in [GSE212787](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212787). The result survived different normalizations. These are sample labels, with no inferred donor pairing. This small, already inspected comparison cannot establish a diagnostic marker.
- GCLC declined more than most proteins with a similar pattern of staining in normal uterus. Only 2 of 194 comparison proteins declined further when matched on both staining and the atlas evidence rating. This is a descriptive rank in a selected set. [Atlas matching](results/staining_matched.tsv)
- [Human enzyme biochemistry](https://doi.org/10.1021/bi200708w) shows why both parts matter. If the 0.288× catalytic abundance applied within one cell type, activity per remaining catalytic unit would have to rise **3.48-fold** to preserve the same GCL capacity. We have no cellular measurement of that compensation. Capacity can differ from actual flux.

## Why we cannot call it selective

**Cell mix changes the estimate.** In a separate single-cell study, I pooled just the stromal and epithelial classes. The peritoneal lesion GCLC signal was 49% of the unrelated uterine control signal. Giving both groups the control class proportions raised it to 84%. For ovarian lesions the corresponding estimates were 27% and 104%, with just 30 epithelial cells. These weights describe captured cells. They cannot correct the separate protein study. [Decomposition](results/mixing.tsv)

**The reference changes the answer.** Both peritoneal cell classes had lower average GCLC and higher GCLM RNA in a cell-weighted comparison with unrelated uterine controls. The proportion of cells with detectable GCLC actually rose in both. The paired RNA estimates above gave no consistent subunit pattern. Their uncertainty intervals include 1. Different weighting, processing and comparison groups all matter. [Cell-weighted estimates](results/pooled_split.tsv) · [Within-person estimates](results/cell_split.tsv)

**The pattern occurs elsewhere.** With median probes, only 4 of 18 and 0 of 9 people in two paired tissue studies showed both lower GCLC and higher GCLM in lesions than in their own uterine lining. In four uterine biopsy series, all four showed both directions at 9 and 12 hours during differentiation. In the pathology-negative uterine comparison, the relative subunit RNA ratio changed about 5.2-fold with cycle phase. Those observations do not involve a ferroptosis treatment ending. Only 2 of the 18 and none of the 9 had both directions under every probe choice. [Paired tissue](results/paired_tissue.tsv) · [Probe checks](results/paired_consistency.tsv) · [Uterine series](results/uterine_series.tsv)

**Ovarian safety is unresolved.** Both genes had positive average expression in all six granulosa and nine stromal donor codes in the selected normal ovary atlas. The protein atlas had no GCLC result for follicle cells in the selected categories. A missing value, a stain below detection and absent enzyme activity have different meanings. None shows that oocytes, ovarian reserve or fertility would be spared. [Ovarian coverage](results/ovarian_coverage.tsv) · [Staining](results/staining.tsv)

## Does this pattern even predict baseline glutathione?

I matched protein and metabolite data for **370 human cancer cell lines** to test a modeling assumption. Among pairs from the same cancer lineage, lower GCLC together with higher GCLM went with lower reduced glutathione **49.6%** of the time when each lineage counted equally. The 95% bootstrap range was 39.6% to 59.7%. With both proteins lower, the descriptive fraction was 62.0%.

Larger GCLC rank differences gave higher fractions in a follow-up analysis, but the extreme group was sparse. A model using both protein ranks and trained on other lineages ordered only 48.3% of the opposing-protein pairs correctly under equal-lineage weighting. These cancer models cannot stand in for lesions or healthy tissues. The results caution against turning the reported protein directions into a recovery time. [Results, alternate processing and withheld-lineage models](POOL.md)

## Why production and replenishment need different measurements

A cell can make new glutathione, turn oxidized glutathione back into reduced glutathione (GSH), import material or lose it. The same GSH curve can result from very different production rates. Even halving production can leave the time to recover half the initial deficit unchanged if turnover stays constant and the starting pool scales with supply. [Mathematical checks](METHODS.md#what-the-model-can-identify)

A [real human liver cancer cell-line example](https://doi.org/10.1016/j.molmet.2023.101808) illustrates the measurement problem. At 24 hours after removal, total glutathione reached about 27% of a parallel control level. Only about 23% of the gap between the depleted and control groups had closed. It was one subsequent time in separate cultures, with no direct measurement of new synthesis. **No value was transferred to lesions.** [Figure estimates](results/human_removal.tsv)

## Decision

Keep GCL as a hypothesis. Leave the [post-treatment rates](results/decision.json) unset. A shared delay requires directly comparable observations in both types of lesion cell and the appropriate healthy references. The missing information includes a verified end of exposure, time-resolved new synthesis, reduced and oxidized pools, viable cell counts and follow-up for regrowth and tissue function. The [evidence ledger](results/evidence.tsv) explains which available observations fall short.

The study reporting low GCL also found larger, more fibrotic implants in a mouse model lacking NRF2. That involved a different biological change. It warns against assuming that weaker antioxidant defenses will eliminate lesions. This study establishes no cure, safe treatment, fertility protection or prevention of recurrence.

## Reproduce the analysis

From the repository root with Python 3.12 and curl, run

```bash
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
```

The additional analyses check baseline glutathione in cancer cell lines, uterine stroma and ovarian fluid, epithelial references and cell states, and donor contributions. Independent optimization verifies the donor calculations. The last three analyses broaden the archive search, check study annotations and expression contrasts, and inspect trial registrations. Omit `--texts` to skip the optional manuscript and metabolomics catalog searches. Omit `--fetch` for an offline rerun with cached data. The package depends on shared code and selected input pins from the sibling `glutathione` folder. The [methods](METHODS.md) explain assumptions, units, uncertainty and validation. GitHub holds code, manifests and aggregate results. Source records stay outside the release.

[Study note](PLAN.md) · [Follow-up decisions](FOLLOWUP.md) · [Mixing checks](MIXING.md) · [Reproductive evidence](TIMED.md) · [Reference checks](CONTEXT.md) · [Code licence](../LICENSE) · [Original reports and results](../LICENSE-docs.md)
