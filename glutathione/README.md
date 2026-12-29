# Do endometriosis lesions depend on glutathione recycling?

**Exploratory research · 29 December 2026 · Codex (OpenAI) · No independent human review**

**We found a lead shared by two types of lesion cells, but no demonstrated selective vulnerability.** A human study reported less of the first enzyme for making glutathione in both the cells that support lesions (stroma) and those that line their glands (epithelium). The best available paired RNA estimates for recycling went in opposite directions. Neither observation tells us which cells would die after a temporary treatment.

[Read the illustrated brief](glutathione.pdf) · [Download the interactive report](https://raw.githubusercontent.com/skulitom/endometriosis-targets/main/glutathione/glutathione.html) · [Methods](METHODS.md) · [Study sources](SOURCES.md) · [Earlier findings and four reports](EARLIER.md)

The interactive report works offline. Save the linked HTML file and open it in a browser. GitHub's file view displays the source code. The [result index](RESULTS.md) links directly to the underlying tables.

## What was compared

Glutathione protects cells against damage, including the damage to membrane fats involved in ferroptosis. Cells can **make** reduced glutathione from amino acids or **recycle** oxidized glutathione. The chemical model separates these processes. Human RNA data provide much narrower clues about the enzymes.

| Within-study comparison | Independent units or profiles | Production RNA | Recycling RNA | Recycling / production |
|---|---:|---:|---:|---:|
| Peritoneal lesion stroma vs the same person's uterine stroma | 8 pairs | 0.965× | 1.220× | **1.264×** |
| Peritoneal lesion glands vs the same person's uterine epithelium | 7 pairs | 1.025× | 0.704× | **0.687×** |
| Another peritoneal stromal study vs mixed uterine references | 12 vs 9, 4 paired | 0.586× | 1.407× | 2.400× |
| Cultured ovarian lesion stroma vs separate uterine control stroma | 4 vs 5 people | 0.761× | 2.280× | 2.995× |
| Uterine biopsies without reported pelvic pathology, secretory vs proliferative phase | 10 vs 17 samples | 0.495× | 1.188× | 2.401× |
| Granulosa cells in ovarian endometriosis vs tubal infertility | 5 vs 5 people | 0.993× | 1.190× | 1.198× |

Each row has its **own reference**. A value of 1 means no estimated change. Production is the geometric mean of the GCLC and GSS RNA fold changes. Recycling uses the GSR RNA fold change. The last column divides these summaries. These are unitless RNA comparisons, with no direct conversion to production rate, recycling rate, sensitivity or drug dose. Comparing absolute levels or ranking effect sizes across these studies would be misleading.

Results from [paired and mixed tissue](results/tissue_scores.tsv), [stromal cultures](results/culture_scores.tsv), [uterine controls](results/reference_results.tsv) and [granulosa cells](results/granulosa_scores.tsv).

### What supports the idea

- [Marcellin et al.](https://doi.org/10.1016/j.freeradbiomed.2017.04.362) reported lower GCL and NRF2 protein in both purified lesion compartments than in control endometrium. GCL carries out the first step of new production. The abstract does not identify which GCL subunit accounts for the change or establish a dependence on recycling. A separate mouse result linked NRF2 loss with larger, more fibrotic implants.
- In [GSE87809](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87809), all four ovarian lesion stromal cultures exceeded every control culture for the RNA ratio. Only one of 126 possible group assignments gave an absolute difference at least as large. The three-score Holm-adjusted value was 0.024, or 0.048 using doubled tails. This small, previously examined study mixes disease, site and culture differences. It includes no gland cells.
- A [second stromal study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213216) had lower GCLC and GSS RNA, both passing the source's gene-level correction. **Correction to the earlier report.** Its nine uterine profiles include seven labeled ENDO and two non-ENDO. The numerical contrast is unchanged. It cannot be treated as nine affected references or a fully paired result.

### What limits the idea

- **The two cell types diverged.** In [GSE179640](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179640), the paired RNA ratio rose in the stromal estimate and fell in the epithelial estimate. That pattern held for every nonnegative weighting of GCLC, GSS and GCLM summing to one. The [uncertainty ranges](results/tissue_uncertainty.tsv) include no change for both. Opposite estimates cannot establish a difference between cell types. Seven people contributed to both models, but their individual responses were unavailable.
- **The choice of control matters.** The matched uterine tissue came from people with endometriosis. A separate, cell-weighted analysis versus unrelated controls gave small increases in both cell types. The epithelial direction reversed with a different summary. The samples overlap the first analysis and cannot provide replication. [Pooled estimates](results/pooled_scores.tsv)
- **Uterine physiology can produce a similar pattern.** Among 27 [uterine control biopsies](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51981), a high ratio was associated with menstrual phase, largely through lower expression of production genes. The result persisted across 12 probe choices. The samples came from different people. Biopsy composition and handling could contribute. This challenges specificity of the *ratio* without establishing how healthy cells respond to a treatment.
- **Ovarian safety remains open.** The granulosa comparison involved infertility patients and was imprecise. All three corresponding proteins had recorded values together in [25 of 26 immature and 28 of 28 mature human eggs](results/egg_coverage.tsv) in the authors' analysis sets. Protein presence alone establishes neither injury nor safety. Eggs are not independent donors.

## Can a prediction model bridge the gap?

As a check on the **method**, we used human cancer cell lines with existing fitness measurements. We kept each tissue lineage entirely out of training in turn. A fitness cost after loss of an individual gene is a different endpoint from a chemical reaction rate or ferroptotic death.

| Prediction from the two separate RNA summaries | Lines | Linear model | Tree ensemble |
|---|---:|---:|---:|
| Measured reduced glutathione signal | 649 | 16.63% lower error | 14.05% lower error |
| Fitness cost of losing recycling | 1,140 | 0.09% lower error | 0.66% higher error |
| Recycling cost relative to production costs | 1,140 | 1.81% higher error | 1.96% higher error |

The baseline predicts the training mean. Error is mean squared error with each tissue lineage weighted equally. The results support keeping the two arms separate when estimating glutathione abundance in this panel. Production alone gave a 15.9% reduction in error for that endpoint, so much of the signal was already there. In 308 matched lines, the RNA ratio tracked the corresponding protein contrast (Spearman 0.752), while the protein contrast tracked relative fitness cost poorly (0.045). No prediction was transferred to a lesion, a healthy reproductive cell or a person. [All model comparisons](results/nonlinear_check.tsv) · [Protein check](results/protein_correlations.tsv)

## What would change the conclusion?

The [mass balance](balance.py) explains why even repeated measurements of reduced and oxidized glutathione can leave recycling unknown. Increasing oxidation and recycling equally produces identical pool histories. There are [four worked examples](results/mathematical_witnesses.tsv), all artificial. We found no human dataset in the [bounded search](results/evidence.tsv) with enough information to estimate both rates and compare recovery across the required groups. Live literature and primary archive access was limited. This is not a systematic review.

The useful next evidence would connect separately measured production and recycling to irreversible loss of both lesion populations, persistence after withdrawal, and preserved function of unaffected uterine and ovarian cells under the same conditions. A durable result would also have to distinguish surviving lesions from new ones. Fertility and pregnancy require direct evidence. No treatment, preventive effect or cure has been demonstrated here.

## Reproduce

From the repository root, use Python 3.12 in an isolated environment. Review [input sources and terms](SOURCES.md) first. The analysis reads public snapshots by fixed revision, size and SHA-256. It does not execute downloaded scripts.

```bash
python3.12 -m venv .venv/glutathione
source .venv/glutathione/bin/activate
python -m pip install -r glutathione/requirements.txt
python -m glutathione --fetch --screen
python -m unittest discover -s glutathione -t .
```

Omit `--screen` to leave the archived literature tables unchanged. Use `--verify-only` to verify inputs without analysis. Once cached, omit `--fetch` for an offline rerun. The repository distributes code, reports, source manifests and aggregate results. Third-party matrices, article copies and individual sample records stay outside the release. [Complete run instructions](METHODS.md#reproduction)

This project is separate from the genetic claim checks in the parent repository. No replication outcome enters this analysis. The reused studies are no longer unseen validation sets. [Code license](../LICENSE) · [Original reports and results](../LICENSE-docs.md)
