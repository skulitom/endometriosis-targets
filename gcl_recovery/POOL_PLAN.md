# Can the two GCL measurements even order baseline GSH?

30 December 2026 UTC. Exploratory decision record made after the lesion and reproductive analyses. The earlier [cancer-line analysis](../glutathione/METHODS.md#testing-the-proposed-surrogate), its correlations and model performance, and availability of GCLC and GCLM in the 375-line matrix were known. The comparisons below were selected before calculating their results. There is no external registration, blinding or independent validation.

## Why do this check?

The lesion protein table suggests **lower GCLC together with higher GCLM**. A natural shortcut is to assume this profile implies less reduced glutathione (GSH). Test only that shortcut, not lesion biology. Even perfect ordering of steady levels would not validate a synthesis flux or a time to recover. Opposite ordering could reflect modifier action, consumption, transport, recycling, shared regulation, sampling or confounding. No causal estimate is possible.

## Fixed choices for the primary check

1. Use the previously pinned harmonized Gygi protein matrix, CCLE metabolomics and broad cancer lineage metadata. Match on exact, unique DepMap model ID. Require finite values for both GCL proteins and the reduced-glutathione signal, plus a lineage. Do not require a particular growth response, gene effect or RNA value. Validate the protein identifiers. Do not convert across units. These releases can represent different cultures of the same named line.
2. Within a lineage with at least five eligible models, form each unordered pair once. Orient by lower versus higher GCLC. Keep pairs where the lower-GCLC line has strictly higher GCLM. A success means lower GSH in the lower-GCLC line. Count GSH ties as half and exclude pairs tied on either protein. Give each lineage with at least one such comparison equal weight after averaging its pairs. Report how many models and lineages contributed and how often the rule failed. Do not treat overlapping pairs as independent samples.
3. Quantify variability with 10,000 whole-lineage bootstrap draws and omission of each lineage. Assess a two-sided departure from 50% under random reassignment of entire GSH readings within lineage, conditioning on the protein pairs, with 19,999 shuffles and a plus-one correction. The null assumes exchangeability in each lineage. This is a check on a selected association, with no biological equivalence claim.

## Other checks to report separately

- Compare ordering by lower GCLC regardless of the modifier and by lower values of both proteins. Compare lower GCLC and higher GCLM using RNA. Check the oxidized glutathione signal separately. Do not calculate a chemical ratio from the platform signals.
- Repeat the protein comparison with minimum group sizes of two and ten, pair weighting, exclusion of blood lineages and a restriction to differences of at least a quarter of the within-lineage percentile range in both subunits. Assess whether assay handling or an alternative source version could account for apparent direction. Preserve inconclusive or missing results.
- If a non-imputed or alternate protein table can be verified, require traceable mapping of lines before using it. Check agreement on common lines and qualifying pairs. Treat alternate processing of the same measurements as a sensitivity analysis. Report additional choices as exploratory.
- Keep this analysis separate from the 24 unfilled lesion comparisons. Publish aggregate results and methods only. Do not transfer any cancer-cell estimate to uterine cells, ovarian cells, lesions, fertility, treatment response or recovery.
