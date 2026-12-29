# Sources, credits and reuse

[Summary](README.md) · [Methods](METHODS.md) · [Per-file links and checksums](sources.json) · [Research records](results/evidence.tsv)

## How to read these sources

Each input in the manifest has a public repository URL fixed to a commit, a role, a size and a SHA-256 digest. The studies below identify the underlying work. The repository table identifies the copies and derivative analyses actually used. A mirror does not imply endorsement, permission to republish the source, completeness or equivalence to a current primary release. Model labels and version names follow the source. Cite both the primary investigators and anyone whose processing you use.

Direct live searches of major medical and omics databases were limited by network access in this environment. The analysis used accessible public GitHub snapshots. Links to the original studies are provided for verification. No medical record system, private participant database, restricted dataset, unapproved click-through agreement or new enrollment was used. No raw matrices, downloaded abstracts, individual records or article copies are included.

## Primary human data and derivative analyses

| Study or resource | Use and limitations |
|---|---|
| [Tan et al.](https://pubmed.ncbi.nlm.nih.gov/35864314/) · [GSE179640](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179640) | Paired peritoneal lesion and affected uterine lining contrasts by cell group. A separate pooled export has control lining, ovarian lesion and adjacent-tissue groups. The comparisons overlap. |
| [Fonseca et al.](https://pubmed.ncbi.nlm.nih.gov/36624343/) · [GSE213216](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213216) · [related publication](https://pubmed.ncbi.nlm.nih.gov/38370978/) | Peritoneal stromal contrast with a mixed uterine reference. |
| [GSE263897 study](https://pubmed.ncbi.nlm.nih.gov/38798560/) · [related article](https://pubmed.ncbi.nlm.nih.gov/39935459/) | Paired spatial measurements in five people. Study-specific limits are retained. |
| [GSE87809 study](https://pubmed.ncbi.nlm.nih.gov/28125717/) | Primary human stromal cultures, counts, metadata and FPKM. |
| [GSE183837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183837) · [GSE214411](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214411) | Additional sources of control or affected uterine profiles. The latter source is a secondary contrast. |
| [GSE11691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE11691) · [GSE37837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37837) · [GSE25628](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25628) · [GSE7305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7305) · [GSE141549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141549) · [GSE105764 study](https://pubmed.ncbi.nlm.nih.gov/29357938/) · [GSE86534 study](https://pubmed.ncbi.nlm.nih.gov/30496345/) | Whole-tissue comparisons with study-specific tissues and processing. GPL96, GPL570 and GPL6480 annotations are checked. A [GSE15852](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852) derivative contributes probe annotations only. |
| [GSE51981 study](https://pubmed.ncbi.nlm.nih.gov/25243856/) · [GSE4888](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4888) | Explicit negative-pathology control subset and overlapping cycle data. Credit Drake H. Harbert for the public scan-date and cross-series intensity audit that allowed duplicated controls to be excluded. We recomputed the phase comparisons. |
| [GSE266265](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266265) · [HECA, E-MTAB-14039](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14039) | Uterine stromal phase and phase-by-diagnosis estimates from EndoTarget. |
| [PavleV decidualization data](https://github.com/PavleV/DecidualisationTimecourse) · [GSE171507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171507) | In vitro preparation of the uterine lining and independent hormone-state contrasts. |
| [GSE192636](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE192636) · [GSE138518](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138518) · [GSE168404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168404) | Ovarian granulosa cell count data and expression coverage in comparison groups. |
| [Suh et al.](https://doi.org/10.1101/2022.05.18.492547) · [Jones et al.](https://doi.org/10.1126/sciadv.adm7506) · [Tabula Sapiens](https://doi.org/10.1126/science.abl4896) | Ovary Atlas Explorer summaries, donor codes within study, cells and nuclei. Health labels have limitations. |
| [Slavov Lab single-oocyte study](https://github.com/SlavovLab/single_cell_oocyte) | Relative proteomic coverage in retained and extended stage groups. |
| [DepMap](https://depmap.org/portal/) · [CCLE metabolomics](https://doi.org/10.1038/s41591-019-0404-8) · [CCLE proteomics](https://doi.org/10.1016/j.cell.2019.12.023) | DepMap gene effects, expression and CTD2 and PRISM summaries via Ferro-Arch, CCLE metabolite signals and a Gygi protein matrix. Cross-release ID matches do not guarantee equivalent cultures. Refer to the exact copies below. |
| [RMA tracing](https://github.com/krdav/RMA_tracing) | Cancer-line isotope peak pairs, an analytical check on the limits of the labeling data. |

Ningyu Sun's [EndoTarget Evidence v2](https://github.com/NingyuSUN/endotarget-evidence/tree/414d8f53ca5a08ed4446d7577fd8c870c1cc89ad/v2) is an AI-assisted secondary source, with original reports designated [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made here include a new gene panel, study-design checks, weighted summaries, derived bounds, direction and multiplicity checks, and comparison across tissues. We did not reproduce its original cell annotation or refit raw counts. Attribution to a source does not transfer that license to underlying data.

## Human literature

The [evidence ledger](results/evidence.tsv) distinguishes archived study abstracts, article copies, secondary summaries and study designs. Its 26 selected records include cautions and irrelevant matches. Read the underlying article before using any observation as a claim. In particular, the abstract of [Marcellin et al.](https://doi.org/10.1016/j.freeradbiomed.2017.04.362) supports the direction of reported GCL protein abundance in both lesion groups. It supplies no functional recycling estimate. [Ngô et al.](https://pubmed.ncbi.nlm.nih.gov/19498006/) examined both cell groups. A secondary source gives a GSH direction that the archived primary abstract does not verify. [Jamali et al.](https://pubmed.ncbi.nlm.nih.gov/31439975/) considered antioxidant responses. [Singh et al.](https://pubmed.ncbi.nlm.nih.gov/23994512/) measured reductase in fluid, which is different from the rate inside a granulosa cell.

Evidence for response and evidence for persistence must be distinguished. [Li et al.](https://doi.org/10.1093/humrep/deaa363) concern human stroma and a separate mouse experiment. [Liang et al.](https://doi.org/10.1002/advs.202408220) describe stromal resistance. A review's cell label was checked against the [Luo et al. abstract](https://doi.org/10.1016/j.biocel.2024.106553) and was not counted as a second epithelial result. [Zhu et al.](https://pubmed.ncbi.nlm.nih.gov/37302615/) and [Ye et al.](https://doi.org/10.1093/molehr/gaaf027) illustrate why fibrosis and immune or vascular effects need independent attention.

[Archive counts](results/archive_counts.json) cover 29,548 historical PMID records, 424 additional PMID records, 10,000 PMC titles, 10,742 DOI-indexed citation records, 2,493 human GEO designs and two specialized human indexes. The sources overlap. These counts do not describe independent studies, eligible experiments or a systematic review. [Flags](results/archive_leads.tsv) are keyword-based retrieval leads. Automated checks for selected terms guard against source mismatch and do not validate interpretation. The [discovery log](discovery.json) covers 266 selected GitHub code and repository searches. Repository search is not a replacement for a current literature review. A suitable study outside this collection could change the conclusion.

## Terms

Use the [MIT license](../LICENSE) for original code and [CC BY 4.0](../LICENSE-docs.md) for original reporting. Credit this project as *Endometriosis and glutathione production and recycling*, endometriosis-targets contributors, 29 December 2026, AI-assisted by Codex (OpenAI). Give the revision used and describe changes. All third-party rights, citation requirements and data-use restrictions remain with their owners. Review the relevant repositories, depositors and data portals, including [DepMap terms](https://depmap.org/portal/about/terms), before fetching or using their files. No license to redistribute upstream material is implied.

## Pinned source repositories

The links refer to the exact revisions used. Multiple entries from a single project may support different parts of the analysis.

| Project and revision | Files | Roles |
|---|---:|---|
| [aakritis0212/pcos-transcriptomic-profiling · 515f58fc](https://github.com/aakritis0212/pcos-transcriptomic-profiling/tree/515f58fc43e568970c71fb9a9b0966fce8965ec5) | 2 | Granulosa and endometrial stromal cell RNA tables and study metadata |
| [aarya-choudhary/endometriosis_gene_expression · 9c5bb8c7](https://github.com/aarya-choudhary/endometriosis_gene_expression/tree/9c5bb8c7dd8e5c2d0d08ed19545c8a39add59432) | 3 | Whole-tissue array measurements and mappings |
| [abhiyushS/drug_dicov_platform · e387271d](https://github.com/abhiyushS/drug_dicov_platform/tree/e387271d65241c934702b4982b1a4e743addddb2) | 1 | Supporting literature and design checks |
| [Achraf-Saidi/Achraf-Saidi.github.io · b9ac7053](https://github.com/Achraf-Saidi/Achraf-Saidi.github.io/tree/b9ac705331afe53a51a9ae655bbac2857831c24f) | 6 | Additional bulk tissue design and comparator contrasts, GSE263897 spatial signal and detection limits, Whole-tissue RNA context |
| [bilgeiremgoc/thesis_dgea · 468ef6e5](https://github.com/bilgeiremgoc/thesis_dgea/tree/468ef6e5f71bef999a03164658c5a74b0a1003e4) | 3 | Primary stromal culture data |
| [deekshavenky/endometrium-cycle-transcriptome · 47e6df86](https://github.com/deekshavenky/endometrium-cycle-transcriptome/tree/47e6df8656f2213f33a526f8a9e3b9012a2f34c2) | 3 | GSE4888 uterine samples, Secondary uterine phase processing details |
| [Hawyoo/SOGEN_GEO · 0bfa611d](https://github.com/Hawyoo/SOGEN_GEO/tree/0bfa611d6b55b02397f754226268b59598c73f29) | 225 | Bounded archive screen, Study descriptions for cell identity and comparators |
| [HuangLabAtUAB/translationalError · 8cb5bb32](https://github.com/HuangLabAtUAB/translationalError/tree/8cb5bb3263ddf8f99bf2c77ebcc6541d57ac72fb) | 1 | Human NCBI Gene and protein identifiers |
| [ishahrouzt/GSE15852-breast-cancer-analysis · 6e1124c4](https://github.com/ishahrouzt/GSE15852-breast-cancer-analysis/tree/6e1124c429f58172ce0fe66918aca1b1cb4133c0) | 1 | Whole-tissue array measurements and mappings |
| [jorgevallejo/endometriosis-text-mining · 3576f045](https://github.com/jorgevallejo/endometriosis-text-mining/tree/3576f045c0d0cd71b141bd0178a95e0615a27820) | 1 | Supporting literature and design checks |
| [JustAlex058/endometriosis_project · a08054e3](https://github.com/JustAlex058/endometriosis_project/tree/a08054e380178de5c82133233145c3367e95aed3) | 6 | GSE179640 stroma and pooled controls, methods checked as inert text |
| [kinzaR/metabopathia · 79462ddf](https://github.com/kinzaR/metabopathia/tree/79462ddf92e699be62111d552f15add9c043847b) | 1 | CCLE metabolomics 2019 |
| [krdav/RMA_tracing · c1c4cc72](https://github.com/krdav/RMA_tracing/tree/c1c4cc729e703d831a4ec30a2d846f06c3179664) | 4 | RMA isotope peak pairs and metadata, two human model lines |
| [Li-Hongmin/ferro-arch · 3ba91516](https://github.com/Li-Hongmin/ferro-arch/tree/3ba91516e01b20873cfe6554f5e9a0617ba7d094) | 4 | Human model data and methods, Ferro-Arch |
| [MaybeBio/Daily-Paper-Agent-tf-dna-ai · feb702a1](https://github.com/MaybeBio/Daily-Paper-Agent-tf-dna-ai/tree/feb702a1ef0bbf5e57448fce37094facf205ca7c) | 1 | Supporting literature and design checks |
| [MilesPourb/FerroFlux · c90a9af4](https://github.com/MilesPourb/FerroFlux/tree/c90a9af49b6db3416b027fddb6958dd43fab5301) | 2 | Supporting literature and design checks |
| [monarch-initiative/dismech · 5bae0cb8](https://github.com/monarch-initiative/dismech/tree/5bae0cb8fd9654cfdff635349f909aa51b04ea7e) | 1 | Supporting literature and design checks |
| [monarch-initiative/dismech · bf5d993e](https://github.com/monarch-initiative/dismech/tree/bf5d993e1749d879fb3d16c6f959e44efcc1c3d7) | 1 | Supporting literature and design checks |
| [mr-highball/beat-parkinsons · e24c9a62](https://github.com/mr-highball/beat-parkinsons/tree/e24c9a62e257446e7a346e37a9cca9bfd7a961a6) | 1 | Supporting literature and design checks |
| [NingyuSUN/endotarget-evidence · 414d8f53](https://github.com/NingyuSUN/endotarget-evidence/tree/414d8f53ca5a08ed4446d7577fd8c870c1cc89ad) | 28 | Study design, pseudobulk and tissue contrasts, uterine phase estimates and model descriptions |
| [nwharbert8-ui/endometriosis-gse51981-scan-campaign · 775bf5d9](https://github.com/nwharbert8-ui/endometriosis-gse51981-scan-campaign/tree/775bf5d9117ab12253e2baa32dd4b69cc68b33eb) | 4 | GSE51981 pathology-negative uterine control subset, scan dates and overlap audit |
| [omygene/endometriosis-cross-cohort-transcriptomics · 2579d4fe](https://github.com/omygene/endometriosis-cross-cohort-transcriptomics/tree/2579d4fecceda09155fffc05db0540e1ad99d972) | 7 | Eutopic uterine comparison and study design |
| [opxie1/Ovary-Atlas-Explorer · ad719288](https://github.com/opxie1/Ovary-Atlas-Explorer/tree/ad719288ab31735e4a74479bf9334ce4794fca44) | 18 | Ovary atlas bins, Ovary atlas source documentation and metadata |
| [palautatan/endometriosis · b7b13932](https://github.com/palautatan/endometriosis/tree/b7b13932fca8df7e9efa6f008684550898a5d8b9) | 1 | GSE51981 pathology-negative uterine control subset, scan dates and overlap audit |
| [PavleV/DecidualisationTimecourse · 379e8a8a](https://github.com/PavleV/DecidualisationTimecourse/tree/379e8a8a1ffdb7a9ec2177d08ac61aff0fb3748d) | 3 | In vitro uterine time course |
| [rmaitra/endometriosis-researcher · 286b59f5](https://github.com/rmaitra/endometriosis-researcher/tree/286b59f5fd85903abaab16a6b911fecec9f00679) | 1 | Supporting literature and design checks |
| [sakshidhage23/gyne-deg-atlas · 188285a8](https://github.com/sakshidhage23/gyne-deg-atlas/tree/188285a859440ce8c6e88efcc3d3ca0025439f19) | 4 | Granulosa and endometrial stromal cell RNA tables and study metadata |
| [shahdhossam000/endometriosis-gene-expression-ml · 4a3d281f](https://github.com/shahdhossam000/endometriosis-gene-expression-ml/tree/4a3d281fb886ab1d0262b1bca29e18a444fdcfea) | 1 | GSE179640 pooled site and cell-class means |
| [SlavovLab/single_cell_oocyte · d633fa4c](https://github.com/SlavovLab/single_cell_oocyte/tree/d633fa4c565fb01fec83b8c61fad2a15c526273e) | 4 | Human oocyte protein coverage |
| [stevensusas/SciSketch-Summer · 13b06d17](https://github.com/stevensusas/SciSketch-Summer/tree/13b06d17056bc946f69b9e19f38fb2a92c8219f9) | 140 | Bounded archive screen, Supporting literature and design checks |
| [Theyasna/endometriosis-transcriptomic-analysis · 55e1b2cc](https://github.com/Theyasna/endometriosis-transcriptomic-analysis/tree/55e1b2ccd0d433e4663258f32576ecc376d7fddb) | 2 | Whole-tissue array measurements and mappings |
| [WCKDai/openendo · 5a76bfdb](https://github.com/WCKDai/openendo/tree/5a76bfdb53b73de8b669ddcc1f034d261d963140) | 14 | Bounded archive screen |
| [Yahya-Almodallal/rms_proteome · cb7bd72f](https://github.com/Yahya-Almodallal/rms_proteome/tree/cb7bd72f4df945275e87a81fa044153536d84db6) | 1 | CCLE relative protein intensities, DepMap 24Q4 |
