# Exploratory checks chosen after source discovery

30 December 2026 UTC · companion to [PLAN.md](PLAN.md). These are post hoc analyses. This is an analysis log, not a preregistration.

## Information available when making these choices

- An article abstract previously screened (PMID 28457937) reported lower GCL protein in purified human lesion stroma and epithelium. The accessible abstract did not resolve subunits.
- A public transcription of supplementary Table S4 linked to GSE212787 contained lower GCLC and higher GCLM protein and RNA in bulk lesion versus control tissue. I saw the effects for both subunits, several redox genes, epithelial and stromal markers and results from a secondary RNA analysis before choosing these checks. GCLM and GCLC also showed opposite directions in a previously studied menstrual-phase comparison. Tissue composition and phase are immediate alternative explanations.
- A Human Protein Atlas snapshot showed stronger GCLC staining in uterine glands than in stroma. I saw its levels before deciding on the other snapshots and the background calculation. Earlier pooled single-cell results and previously studied reproductive tissues were known.
- A post-removal example in human HepG2 cells was selected because it has a labeled withdrawal and an accessible primary figure. I saw the plotted means and text before planning the image estimate. It uses separate cultures, total glutathione and one post-removal time.

## Planned sensitivity checks

1. Recompute protein false-discovery adjustments for all rows of the available table. Check identifiers and whether the incomplete second table covers the targets. Do not infer individual variation, subunit binding or enzymatic capacity from group means. Independently process the accompanying RNA count table. Retain ectopic, eutopic and control labels. Do not infer matched donors or menstrual status solely from column names. Compare normalizations and omissions. Check strata based on the sample suffix as a limited sensitivity analysis.
2. Examine GCLC and GCLM separately relative to an explicit set of lineage markers and across reference cell types. Use simple mixing bounds as conditional checks only. Epithelial markers EPCAM, KRT8, KRT18 and KRT19 were visible when chosen. Their abundances can change within cells. Check additional independent definitions if available. A marker-normalized estimate cannot stand in for a sorted-cell measurement. Look for evidence of the subunit pattern in both compartments of the same study.
3. Compare normal uterine and ovarian staining to the background frequency of low detection within each cell type. Compare releases, if possible. Check the RNA pattern within longitudinal uterine series and reproductive controls. Never interpret a tissue atlas category as an independent person. Differences across whole organs, single cells and the menstrual cycle address different comparisons.
4. Extract the post-removal total pool from Figure 4C in PMID 37716594. Use coarse precision with a sensitivity analysis to reading errors, distinguish the fraction of the reference *level* from the fraction of a *gap* closed, and check which longitudinal measurements are missing. Exclude active post-treatment from unassisted recovery. No estimate transfers from HepG2 to the target cells.
5. Use the observed numbers to stress-test claims the data could support. Preserve the null result if the key measurements are missing. Additional discoveries and analyses are explicitly exploratory.
