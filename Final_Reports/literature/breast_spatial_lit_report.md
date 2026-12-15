# Spatial heterogeneity and tissue organisation in breast cancer: literature survey for extending Wu et al. 2021

Scope: breast cancer spatial transcriptomics/proteomics 2018–2026 plus seminal methods. I retrieved 55 records via CrossRef, PubMed (Arca connector) and Europe PMC. Every DOI below resolved in one of these lookups, and first authors and titles come from the retrieved record. Accessions were parsed automatically from Europe PMC open full text where it was available. 'Not extracted' means the paper must be checked by hand.

## Synthesis

**Datasets.** Since Wu et al. 2021 profiled 6 Visium sections, breast spatial data have grown in three directions. (i) Larger ST cohorts with outcome: the 92-patient TNBC Visium series of [Wang 2024](https://doi.org/10.1038/s41467-024-54145-w) (nine archetypes and a TLS signature predictive of ICB response), the diverse TNBC cohort of [Bassiouni 2023](https://doi.org/10.1158/0008-5472.can-22-2682), and the HER2+ ST data of [Andersson 2021](https://doi.org/10.1038/s41467-021-26271-2). (ii) Single-cell-resolution in situ platforms: Xenium, Visium and Flex on a shared FFPE block ([Janesick 2023](https://doi.org/10.1038/s41467-023-43458-x)), the multi-modal metastatic atlas ([Klughammer 2024](https://doi.org/10.1038/s41591-024-03215-z)), and pan-cancer Visium+CODEX with spatial subclones ([Mo 2024](https://doi.org/10.1038/s41586-024-08087-4)). (iii) Protein imaging at cohort scale: IMC on METABRIC ([Jackson 2020](https://doi.org/10.1038/s41586-019-1876-x), [Ali 2020](https://doi.org/10.1038/s43018-020-0026-6), [Danenberg 2022](https://doi.org/10.1038/s41588-022-01041-y)), 3D IMC ([Kuett 2022](https://doi.org/10.1038/s43018-021-00301-w)), MIBI of TNBC and DCIS ([Keren 2018](https://doi.org/10.1016/j.cell.2018.08.039), [Risom 2022](https://doi.org/10.1016/j.cell.2021.12.023)), and CAF classification by IMC ([Cords 2023](https://doi.org/10.1038/s41467-023-39762-1)). The searches surfaced no breast-specific Visium HD, CosMx-scale, spatial-ATAC or Slide-seq primary cohort with open data; Visium HD methodology is represented here by colorectal cancer ([Oliveira 2025](https://doi.org/10.1038/s41588-025-02193-3)). This is provisional and reflects search coverage.

**Clinical associations.** Spatial organisation is now linked to outcome and therapy response in breast cancer. In IMC of the NeoTRIP trial, MHCII+ cancer cells, proliferating CD8+TCF1+ T cells and B-cell/GzmB+ T-cell contacts predicted ICB response ([Wang 2023](https://doi.org/10.1038/s41586-023-06498-3)). A baseline MHC-high/TLS responder trajectory was described under pembrolizumab ± RT ([Shiao 2024](https://doi.org/10.1016/j.ccell.2023.12.012)). Early on-treatment spatial proteomic changes predicted pCR in HER2+ disease ([McNamara 2021](https://doi.org/10.1038/s43018-021-00190-z)). Border and ECM-remodelling niches were associated with TNBC recurrence ([Ranek 2026](https://doi.org/10.1038/s43018-026-01122-5)). METABRIC TME structures were tied to genomics and survival ([Danenberg 2022](https://doi.org/10.1038/s41588-022-01041-y)), and Keren's compartmentalised versus mixed TNBC archetypes predicted survival ([Keren 2018](https://doi.org/10.1016/j.cell.2018.08.039)).

**Methods.** Deconvolution successors to stereoscope ([Andersson 2020](https://doi.org/10.1038/s42003-020-01247-y)) include cell2location, RCTD, CARD and Tangram; a benchmark ranked cell2location/RCTD among the best ([Li 2022](https://doi.org/10.1038/s41592-022-01480-9)). Pairwise colocalisation has been superseded by domain and niche methods: BayesSpace, GraphST, CellCharter, NicheCompass, Schürch cellular neighbourhoods and QUICHE differential niches. Spatial CCC now has distance- and target-aware options: COMMOT, LIANA+/MISTy, NicheNet, CellChat v2 and Renoir. Spatial clone inference: SpatialInferCNV ([Erickson 2022](https://doi.org/10.1038/s41586-022-05023-2)), STARCH, CalicoST (allele-aware, requires BAMs) and Tumoroscope (mutation-based). Histology integration: ST-Net, iStar, TESLA, the UNI foundation model, HEST-1k and a translational benchmark ([Wang 2025](https://doi.org/10.1038/s41467-025-56618-y)). Squidpy provides the standard spatial statistics (Ripley's, Moran's I, neighbourhood enrichment).

**Reuse of Wu 2021 data.** Europe PMC full-text search for the Wu Visium Zenodo ID ('4739739') returned 76 records (open-access full text only, so the count is provisional and a lower bound). Most are deconvolution or method benchmarks. Biology-oriented reanalyses include: drug-response gradients and clone-level therapeutic heterogeneity ([Jiménez-Santos 2024](https://doi.org/10.1093/narcan/zcae046)); a systematic test showing weak agreement between LR predictions and colocalisation ([Pareja-Lorente 2025](https://doi.org/10.1186/s13059-025-03677-5)); grade-associated stromal–immune niches ([Kuang 2025](https://doi.org/10.1038/s41746-025-01967-7)); and TLS-associated regions ([Fan 2025](https://doi.org/10.1186/s12935-025-03635-y)). Method demonstrations on Wu data include Starfysh, CytoSPACE, Renoir, stKeep and LIANA+. The searches found no reanalysis that: (a) maps spatial CNV clones against the GM modules; (b) links Wu ecotypes to IMC tissue structures; (c) builds a harmonised multi-subtype niche atlas; (d) audits Wu's LR claims; or (e) transfers GM modules to H&E-only cohorts.

## Proposed research directions

### 1. Spatial subclone maps of the Wu Visium sections and their link to GM modules
**Question.** Do the spatially mutually exclusive GM3 (EMT/IFN/MHC) and GM4 (proliferation) programmes in Wu Visium correspond to distinct copy-number subclones (genetic) or to different niches within one clone (microenvironmental)?

**Rationale.** Wu used inferCNV only on scRNA. Spatial CNV methods (SpatialInferCNV, STARCH, CalicoST) and Mo 2024 'tumour microregions/spatial subclones' make it possible to place clones in tissue. Jiménez-Santos 2024 showed genetically identical clones with distinct TME-driven predicted drug responses in the same data, but did not test the GM modules. Key papers: [Erickson 2022](https://doi.org/10.1038/s41586-022-05023-2), [Elyanow 2021](https://doi.org/10.1088/1478-3975/abbe99), [Ma 2024](https://doi.org/10.1038/s41592-024-02438-9), [Mo 2024](https://doi.org/10.1038/s41586-024-08087-4), [Jiménez-Santos 2024](https://doi.org/10.1093/narcan/zcae046), [Shafighi 2024](https://doi.org/10.1038/s41467-024-53374-3).

**Data.** Wu Visium counts and H&E (Zenodo 10.5281/zenodo.4739739, open); Wu scRNA with inferCNV-defined malignant cells (GSE176078, open) as a CNV reference. Allele-aware CalicoST needs BAM/FASTQ, which are controlled (EGA EGAS00001005173). Replication: HER2ST (Zenodo 10.5281/zenodo.4751624).

**Methods/tools.** inferCNV / SpatialInferCNV or STARCH on spot counts. Optional CalicoST if BAMs are obtained via an EGA DAC. Clone–module association via spatial mixed models; Moran's I on module scores within versus between clones.

**Compute.** Laptop for the expression-only CNV on 6 sections (~thousands of spots each). CalicoST with BAM processing: HPC (alignment and allele counting).

**Novelty check.** Europe PMC full-text search for Zenodo 4739739 plus CNV/clone terms gave 27 hits. The visible ones are generic deconvolution/biomarker papers and Jiménez-Santos 2024 (clone-level drug response). No dedicated spatial-clone × GM-module analysis surfaced (provisional: search covers only open-access full text).

**Risks.** Only 6 sections (2 ER+, 4 TNBC). Expression-based CNV at 55 µm spots is confounded by stromal admixture. Without BAMs, CalicoST's allele signal is unavailable.

### 2. Bridging Wu METABRIC ecotypes to IMC tissue structures in the same patients
**Question.** Do the 9 transcriptomic ecotypes Wu inferred by deconvolving METABRIC bulk RNA correspond to the 10 spatial TME structures Danenberg 2022 measured by IMC in METABRIC tumours, and does adding spatial structure improve survival prediction?

**Rationale.** Wu ecotypes were defined without spatial information. Danenberg 2022 and Ali 2020 profiled METABRIC tumours by IMC, so ecotype calls and spatial structures can be compared patient by patient. This tests whether ecotypes are real tissue units or deconvolution abstractions. Key papers: [Danenberg 2022](https://doi.org/10.1038/s41588-022-01041-y), [Ali 2020](https://doi.org/10.1038/s43018-020-0026-6), [Jackson 2020](https://doi.org/10.1038/s41586-019-1876-x), [Risom 2022](https://doi.org/10.1016/j.cell.2021.12.023).

**Data.** METABRIC expression and clinical data (processed on cBioPortal, open; raw EGAS00000000083 controlled); Danenberg single-cell IMC tables (Zenodo 10.5281/zenodo.6036188 / 5850952, open); Wu ecotype gene signatures and CIBERSORTx reference from Wu supplementary/GSE176078.

**Methods/tools.** CIBERSORTx or BayesPrism re-deconvolution to recompute ecotypes; cross-tabulation and multinomial models of ecotype versus TME structure; Cox models with both; cellular-neighbourhood re-analysis of IMC.

**Compute.** Laptop (tabular IMC single-cell data; ~1,900 bulk profiles). The CIBERSORTx web or Docker version is acceptable.

**Novelty check.** No paper linking Wu ecotypes to Danenberg/Ali IMC structures surfaced in PubMed or Europe PMC searches (provisional).

**Risks.** Patient-ID overlap between the IMC subset and the expression set must be confirmed. The IMC panel lacks many Wu-defining markers (e.g., LAM/TREM2), so the mapping is coarse.

### 3. Cross-cohort breast niche atlas anchored on Wu fine cell states
**Question.** Which multicellular niches (beyond pairwise colocalisation) recur across ER+, HER2+ and TNBC spatial cohorts when every cohort is deconvolved with the Wu 'subset'-tier reference, and are LAM2/APOE PD-L1+ macrophages part of a conserved immunosuppressive niche?

**Rationale.** Wu used Pearson colocalisation only. Since then the field has moved to niche discovery: CellCharter, NicheCompass, Schürch cellular neighbourhoods, and QUICHE for differential niches. Wang X 2024 (92 TNBC) and Bassiouni 2023 report conserved TNBC architectures; HER2ST covers HER2+. Key papers: [Varrone 2024](https://doi.org/10.1038/s41588-023-01588-4), [Birk 2025](https://doi.org/10.1038/s41588-025-02120-6), [Schürch 2020](https://doi.org/10.1016/j.cell.2020.10.021), [Ranek 2026](https://doi.org/10.1038/s43018-026-01122-5), [Wang 2024](https://doi.org/10.1038/s41467-024-54145-w), [Bassiouni 2023](https://doi.org/10.1158/0008-5472.can-22-2682), [Andersson 2021](https://doi.org/10.1038/s41467-021-26271-2), [Kleshchevnikov 2022](https://doi.org/10.1038/s41587-021-01139-4), [Li 2022](https://doi.org/10.1038/s41592-022-01480-9).

**Data.** Wu Visium (Zenodo 4739739, open); HER2ST (Zenodo 4751624, open); Wang X 2024 processed data (Zenodo 10.5281/zenodo.13867935 / Mendeley; raw EGAS50000000475 controlled); Janesick 2023 Xenium (GSE243280, open) for single-cell validation.

**Methods/tools.** cell2location or RCTD with the Wu reference; CellCharter (or NicheCompass) on deconvolved abundances; squidpy neighbourhood enrichment; QUICHE-style differential niche testing by subtype.

**Compute.** Laptop for Wu plus HER2ST. A GPU or HPC helps for cell2location on 92 TNBC Visium samples and for NicheCompass.

**Novelty check.** Kuang 2025 reported stromal–immune niches using Wu data (single cohort, grade focus). Wang X 2024 defined archetypes in its own cohort. A harmonised multi-subtype niche atlas with Wu labels did not surface.

**Risks.** Deconvolution errors propagate into niches. There are batch and platform differences (ST v1 vs Visium). Archetype labels from different papers are not directly comparable.

### 4. Robustness audit of Wu's spatial ligand–receptor claims with modern spatial CCC and single-cell validation
**Question.** Which CAF–T cell, macrophage–tumour and PVL/endothelial interactions inferred by Wu from colocalised ligand×receptor products survive spatial CCC methods that model distance, competition and downstream targets, and are they reproduced at single-cell resolution in Xenium?

**Rationale.** Pareja-Lorente 2025 showed, using Wu data among others, that LR predictions correlate weakly with colocalisation. Renoir, stKeep and LIANA+ have since been applied to Wu Visium, but no paper surfaced that systematically re-tests the original Wu interaction claims. Key papers: [Pareja-Lorente 2025](https://doi.org/10.1186/s13059-025-03677-5), [Cang 2023](https://doi.org/10.1038/s41592-022-01728-4), [Dimitrov 2024](https://doi.org/10.1038/s41556-024-01469-w), [Tanevski 2022](https://doi.org/10.1186/s13059-022-02663-5), [Browaeys 2020](https://doi.org/10.1038/s41592-019-0667-5), [Jin 2025](https://doi.org/10.1038/s41596-024-01045-4), [Rao 2026](https://doi.org/10.1038/s41467-026-72388-7), [Janesick 2023](https://doi.org/10.1038/s41467-023-43458-x).

**Data.** Wu Visium and GSE176078 (open); Janesick 2023 Xenium/Visium/Flex (GSE243280, open); HER2ST for replication.

**Methods/tools.** LIANA+ (bivariate local metrics plus MISTy), COMMOT, NicheNet ligand→target scoring, CellChat v2 spatial mode. Concordance analysis across methods; Xenium nearest-neighbour validation.

**Compute.** Laptop (COMMOT may need ~8–16 GB for full Visium sections; feasible).

**Novelty check.** Partial overlap: Renoir (Rao 2026), stKeep (Zuo 2024), LIANA+ and Pareja-Lorente 2025 used Wu Visium for CCC method demonstrations. A claim-by-claim reproducibility audit was not found.

**Risks.** No ground truth for CCC. The Xenium panel may lack the relevant ligands/receptors. The outcome may be largely negative, which is publishable but less exciting.

### 5. Tumour–stroma interface gradients of GM modules, CAF states and LAMs
**Question.** How do Wu GM1–GM7 programmes, iCAF→myCAF states and LAM1/LAM2 macrophages vary as a continuous function of signed distance from the malignant boundary, and do ER+ and TNBC differ in interface width and composition?

**Rationale.** Mo 2024 found metabolic activity at microregion centres and antigen presentation at leading edges. Jiménez-Santos 2024 found a core-to-periphery drug-sensitivity gradient in Wu data. Risom 2022 and QUICHE point to border/stroma structures as clinically relevant. Key papers: [Mo 2024](https://doi.org/10.1038/s41586-024-08087-4), [Jiménez-Santos 2024](https://doi.org/10.1093/narcan/zcae046), [Risom 2022](https://doi.org/10.1016/j.cell.2021.12.023), [Ranek 2026](https://doi.org/10.1038/s43018-026-01122-5), [Palla 2022](https://doi.org/10.1038/s41592-021-01358-2), [Janesick 2023](https://doi.org/10.1038/s41467-023-43458-x).

**Data.** Wu Visium with the pathologist spot annotations distributed alongside the Zenodo 10.5281/zenodo.4739739 record (open; confirm the annotation files are present); Janesick Xenium (GSE243280) for single-cell boundary validation; HER2ST.

**Methods/tools.** Boundary from H&E annotation and/or spatial CNV tumour calls; signed distance transform; generalised additive models of module scores and deconvolved abundance versus distance; squidpy Ripley's L and Moran's I.

**Compute.** Laptop.

**Novelty check.** Gradient analyses exist for drug response (Jiménez-Santos 2024) and pan-cancer microregions (Mo 2024). A GM-module, CAF-state and LAM distance-to-boundary analysis of Wu data did not surface.

**Risks.** Spot size (55 µm) blurs the interface. Boundary definition is sensitive to annotation. Few ER+ sections are available.

### 6. Transfer of spatial immunotherapy-response predictors to the Wu atlas and its bulk FFPE cohort
**Question.** Can spatial ICB-response features from NeoTRIP IMC (MHCII+ cancer cells, CD8+TCF1+ proliferating T cells, B-cell–tumour contacts), the Shiao 2024 trajectory classifier and the Wang X 2024 TLS signature be scored in Wu Visium, scRNA and matched bulk RNA? Which Wu cell states and ecotypes co-occur with 'ICB-favourable' architectures?

**Rationale.** Wu has no treatment-response data, but several clinical spatial studies define transferable features. Fan 2025 scored TLS regions in Wu Visium but did not connect them to ICB predictors or ecotypes. Key papers: [Wang 2023](https://doi.org/10.1038/s41586-023-06498-3), [Shiao 2024](https://doi.org/10.1016/j.ccell.2023.12.012), [Wang 2024](https://doi.org/10.1038/s41467-024-54145-w), [Keren 2018](https://doi.org/10.1016/j.cell.2018.08.039), [Fan 2025](https://doi.org/10.1186/s12935-025-03635-y), [Zhang 2024](https://doi.org/10.1038/s41587-023-02019-9).

**Data.** Wu Visium, scRNA and bulk FFPE RNA-seq (GSE176078, open); NeoTRIP IMC (Zenodo 10.5281/zenodo.7990870, open); Wang X 2024 TLS signature (supplement). Public ICB bulk cohorts (e.g., I-SPY2 GSE194040, referenced by Wang X 2024) for validation.

**Methods/tools.** Signature scoring (AUCell/UCell); iStar/TESLA TLS detection on H&E; mapping of Wu ecotypes onto ICB cohorts; logistic models of response.

**Compute.** Laptop.

**Novelty check.** Fan 2025 (TLS regions in Wu data) overlaps partially. A link between Wu ecotypes or states and spatially defined ICB predictors did not surface.

**Risks.** Protein (IMC) to RNA feature translation is imperfect. Response labels come only from external cohorts. TLS in only 4 TNBC Visium sections.

### 7. H&E foundation-model super-resolution of Wu modules and extension to H&E-only cohorts
**Question.** Can a pathology foundation model trained on Wu Visium plus HER2ST/HEST-1k predict GM modules, SCSubtype and LAM/CAF abundance at near single-cell resolution from H&E? Do the predicted spatial patterns (e.g., GM3/GM4 segregation) stratify outcome in H&E-only cohorts such as TCGA-BRCA?

**Rationale.** ST-Net established breast H&E→expression. iStar/TESLA super-resolve Visium, UNI provides general features, and Wang C 2025 benchmarks translational utility. Many methods used Wu Visium for benchmarking, but not for module-level biological transfer to large outcome cohorts. Key papers: [He 2020](https://doi.org/10.1038/s41551-020-0578-x), [Zhang 2024](https://doi.org/10.1038/s41587-023-02019-9), [Hu 2023](https://doi.org/10.1016/j.cels.2023.03.008), [Chen 2024](https://doi.org/10.1038/s41591-024-02857-3), [Wang 2025](https://doi.org/10.1038/s41467-025-56618-y), [Jaume 2024](https://doi.org/10.52202/079017-1704).

**Data.** Wu Visium H&E and counts (Zenodo 4739739); HER2ST; HEST-1k (open); TCGA-BRCA diagnostic WSIs and clinical data (GDC, open).

**Methods/tools.** UNI/CONCH patch embeddings, iStar super-resolution, regression heads for module scores, spatial cross-validation by patient; survival models on TCGA predictions.

**Compute.** Training on 6+36 sections: laptop CPU is slow, GPU preferred. TCGA WSI feature extraction (~1,000 slides): GPU/HPC.

**Novelty check.** Europe PMC full-text search (Zenodo 4739739 plus histology terms) gave 39 hits, mostly method benchmarks. No GM-module/SCSubtype transfer to TCGA H&E surfaced (provisional).

**Risks.** Module-level prediction accuracy may be modest (benchmarks show gene-dependent performance). Domain shift: FFPE versus fresh-frozen, and scanner differences. UNI weights are gated.

### 8. Is breast tumour spatial architecture subtype-specific? Standardised spatial statistics across ER+, HER2+ and TNBC
**Question.** Using identical deconvolution and spatial statistics (join counts, Ripley's K, Moran's I, neighbourhood enrichment), is the 'conserved TNBC architecture' (Bassiouni 2023) distinct from ER+ (Wu) and HER2+ (Andersson 2021) architectures? Do these metrics align with Keren's cold/mixed/compartmentalised classes?

**Rationale.** Each cohort used different pipelines, so cross-subtype comparison is confounded. A harmonised reanalysis resolves whether spatial organisation is driven by subtype or by immune infiltration level. Key papers: [Bassiouni 2023](https://doi.org/10.1158/0008-5472.can-22-2682), [Andersson 2021](https://doi.org/10.1038/s41467-021-26271-2), [Keren 2018](https://doi.org/10.1016/j.cell.2018.08.039), [Wang 2024](https://doi.org/10.1038/s41467-024-54145-w), [Palla 2022](https://doi.org/10.1038/s41592-021-01358-2), [Zhao 2021](https://doi.org/10.1038/s41587-021-00935-2), [Long 2023](https://doi.org/10.1038/s41467-023-36796-3).

**Data.** Wu Visium (open); HER2ST (open); Wang X 2024 processed (open portion); Bassiouni data (accession not extracted — check the paper); Janesick Xenium (open).

**Methods/tools.** cell2location/RCTD; BayesSpace/GraphST domains; squidpy statistics; mixed-effects models with patient as random effect.

**Compute.** Laptop (HPC optional for 92-patient cohort deconvolution).

**Novelty check.** No harmonised multi-subtype breast spatial-statistics comparison surfaced. Existing studies are single-subtype.

**Risks.** Platform heterogeneity (ST v1 100 µm vs Visium 55 µm). Small ER+ n. Potential confounding by tissue processing (fresh-frozen vs FFPE).

## Paper table

### Breast cancer spatial datasets and atlases

| Paper | Key finding | Data accession | Reuses Wu data |
|---|---|---|---|
| [Andersson 2021](https://doi.org/10.1038/s41467-021-26271-2) — *Spatial deconvolution of HER2-positive breast cancer delineates tumor-associated cell type interactions* (Nature communications) | HER2+ ST (8 patients, 36 sections) deconvolved with stereoscope using Wu scRNA reference; identified tertiary lymphoid-like and macrophage–T-cell interaction regions. | HER2ST Zenodo 10.5281/zenodo.4751624 (+10.5281/zenodo.5511762); Wu scRNA reference SCP1039 / EGAS00001005173 | no |
| [Janesick 2023](https://doi.org/10.1038/s41467-023-43458-x) — *High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis* (Nature communications) | FFPE breast tumour profiled by Chromium Flex, Visium and Xenium on serial sections; Xenium resolved rare boundary/DCIS cell states that Visium blended. | GEO GSE243280 (also 10x public datasets) | no |
| [Danenberg 2022](https://doi.org/10.1038/s41588-022-01041-y) — *Breast tumor microenvironment structures are associated with genomic features and clinical outcome* (Nature genetics) | IMC (37 markers) on 693 METABRIC tumours; 10 recurrent TME structures linked to genomic subtypes and survival. | Zenodo 10.5281/zenodo.6036188, 10.5281/zenodo.5850952; METABRIC EGAS00000000083 (controlled) | no |
| [Jackson 2020](https://doi.org/10.1038/s41586-019-1876-x) — *The single-cell pathology landscape of breast cancer* (Nature) | Seminal IMC atlas (35 markers, ~350 patients) defining single-cell pathology groups and spatial communities prognostic beyond clinical subtype. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [Keren 2018](https://doi.org/10.1016/j.cell.2018.08.039) — *A Structured Tumor-Immune Microenvironment in Triple Negative Breast Cancer Revealed by Multiplexed Ion Beam Imaging* (Cell) | MIBI-TOF of 41 TNBC: tumours classified as cold, mixed or compartmentalised; compartmentalised architecture associated with better survival. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [Ali 2020](https://doi.org/10.1038/s43018-020-0026-6) — *Imaging mass cytometry and multiplatform genomics define the phenogenomic landscape of breast cancer* (Nature cancer) | IMC on 483 METABRIC tumours linked to genomics; phenotype diversity and cell–cell interactions related to mutations and outcome. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [Kuett 2022](https://doi.org/10.1038/s43018-021-00301-w) — *Three-dimensional imaging mass cytometry for highly multiplexed molecular and cellular mapping of tissues and the tumor microenvironment* (Nature cancer) | 3D IMC of breast tumour volumes; 3D analysis revealed cell neighbourhoods/infiltration patterns underestimated in 2D sections. | Zenodo 10.5281/zenodo.4752030, 10.5281/zenodo.3555620 | no |
| [Bassiouni 2023](https://doi.org/10.1158/0008-5472.can-22-2682) — *Spatial Transcriptomic Analysis of a Diverse Patient Cohort Reveals a Conserved Architecture in Triple-Negative Breast Cancer* (Cancer research) | Visium on 28 sections/14 TNBC patients (racially diverse); 9 shared spatial clusters with non-random directional dependencies via join-count statistics. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [Klughammer 2024](https://doi.org/10.1038/s41591-024-03215-z) — *A multi-modal single-cell and spatial expression map of metastatic breast cancer biopsies across clinicopathological features* (Nature medicine) | Multi-modal (scRNA/snRNA, MERFISH/Slide-seq/CODEX etc.) map of 67 metastatic breast cancer biopsies across 9 sites; site- and subtype-specific TME. | CELLxGENE collection a96133de-e951-4e2d-ace6-59db8b3bfb1d; Single Cell Portal SCP2702; dbGaP phs002371 (HTAN, controlled raw) | no |
| [Kumar 2023](https://doi.org/10.1038/s41586-023-06252-9) — *A spatially resolved single-cell genomic atlas of the adult human breast* (Nature) | Human Breast Cell Atlas: scRNA/snRNA of normal breast with spatial (smFISH/CODEX-type) mapping of epithelial and stromal cell states. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [Mo 2024](https://doi.org/10.1038/s41586-024-08087-4) — *Tumour evolution and microenvironment interactions in 2D and 3D space* (Nature) | Visium/snRNA/CODEX on 131 sections from 78 cases (6 cancer types incl. breast); 'tumour microregions' and spatial subclones; metabolic centre vs antigen-presenting leading edge. | dbGaP phs002371 (HTAN; controlled raw), processed via HTAN portal | no |
| [Cords 2023](https://doi.org/10.1038/s41467-023-39762-1) — *Cancer-associated fibroblast classification in single-cell and spatial proteomics data* (Nature communications) | Pan-cancer CAF classification from scRNA and IMC (incl. breast), defining iCAF/mCAF/vCAF/tpCAF etc. with spatial localisation. | Zenodo 10.5281/zenodo.7540604, 10.5281/zenodo.7540622, 10.5281/zenodo.5769017; ArrayExpress E-MTAB-10607 | no |
| [Jaume 2024](https://doi.org/10.52202/079017-1704) — *HEST-1k: A Dataset For Spatial Transcriptomics and Histology Image Analysis* (Advances in Neural Information Processing Systems 37) | HEST-1k: >1,000 paired ST–H&E samples with unified preprocessing and benchmark. | HEST-1k (Hugging Face; open) | no |

### Clinical / outcome associations of spatial organisation

| Paper | Key finding | Data accession | Reuses Wu data |
|---|---|---|---|
| [Wang 2023](https://doi.org/10.1038/s41586-023-06498-3) — *Spatial predictors of immunotherapy response in triple-negative breast cancer* (Nature) | IMC (43 proteins) on NeoTRIP trial TNBC at 3 timepoints; proliferating CD8+TCF1+ T cells, MHCII+ cancer cells and cancer–immune interactions predicted ICB response. | Zenodo 10.5281/zenodo.7990870 | no |
| [Risom 2022](https://doi.org/10.1016/j.cell.2021.12.023) — *Transition to invasive breast cancer is associated with progressive changes in the structure and composition of tumor stroma* (Cell) | MIBI-TOF of DCIS and IBC (HTAN); progression to invasion associated with myoepithelial and stromal (fibroblast/ECM) changes rather than immune shifts. | Mendeley Data d87vg86zd8 | no |
| [Wang 2024](https://doi.org/10.1038/s41467-024-54145-w) — *Spatial transcriptomics reveals substantial heterogeneity in triple-negative breast cancer with potential clinical implications* (Nature communications) | Visium on 92 TNBC patients; 9 spatial archetypes associated with outcome and a TLS gene signature associated with outcome and ICB response across tumour types. | EGA EGAS50000000475 (controlled raw); Zenodo 10.5281/zenodo.13867935, 10.5281/zenodo.8135721; Mendeley yzxtxn4nmd | no |
| [Shiao 2024](https://doi.org/10.1016/j.ccell.2023.12.012) — *Single-cell and spatial profiling identify three response trajectories to pembrolizumab and radiation therapy in triple negative breast cancer* (Cancer cell) | scRNA + spatial proteomics of TNBC under pembrolizumab ± RT; three response trajectories, including a baseline MHC-high/TLS responder group. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [McNamara 2021](https://doi.org/10.1038/s43018-021-00190-z) — *Spatial proteomic characterization of HER2-positive breast tumors through neoadjuvant therapy predicts response* (Nature cancer) | Multiplex spatial proteomics (GeoMx) of 122 samples from HER2+ neoadjuvant TRIO-US B07 trial; early on-treatment immune/HER2 changes predicted pCR. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [Ranek 2026](https://doi.org/10.1038/s43018-026-01122-5) — *The automated computational workflow QUICHE reveals structural definitions of antitumor responses in triple-negative breast cancer* (Nature cancer) | QUICHE statistical niche-differential-abundance framework; in 314 TNBC resections (spatial proteomics) found border/ECM-remodelling niches linked to recurrence. | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |

### Studies that reanalysed the Wu 2021 data

| Paper | Key finding | Data accession | Reuses Wu data |
|---|---|---|---|
| [Jiménez-Santos 2024](https://doi.org/10.1093/narcan/zcae046) — *Spatial transcriptomics in breast cancer reveals tumour microenvironment-driven drug responses and clonal therapeutic heterogeneity* (NAR cancer) | Beyondcell drug-response prediction on breast ST (incl. Wu Visium): tumour core-to-periphery sensitivity gradient; genetically identical clones with distinct predicted responses driven by TME ligand–receptor signals. | Uses Zenodo 10.5281/zenodo.4739739; outputs Zenodo 10.5281/zenodo.14247036 | yes |
| [Pareja-Lorente 2025](https://doi.org/10.1186/s13059-025-03677-5) — *Systematic assessment of microenvironment-dependent transcriptional patterns and intercellular communication* (Genome biology) | Systematic test (breast cancer incl. Wu data, brain, heart): niche-dependent transcriptional change limited; ligand–receptor predictions correlate minimally with cell-type colocalisation. | Uses GSE176078 (+Wu Visium per full text); Zenodo 10.5281/zenodo.15746152 | yes |
| [Kuang 2025](https://doi.org/10.1038/s41746-025-01967-7) — *Machine learning analysis reveals tumor heterogeneity and stromal-immune niches in breast cancer* (NPJ digital medicine) | Integrated scRNA (incl. GSE176078), Wu Visium and bulk deconvolution; grade-associated stromal–immune niches (CXCR4+ fibroblasts, IGKC+ myeloid) and MDK/galectin signalling in high grade. | Uses GSE176078, Zenodo 4739739, GSE114725, GSE203612 | yes |
| [Fan 2025](https://doi.org/10.1186/s12935-025-03635-y) — *Characterizing tertiary lymphoid structures associated single-cell atlas in breast cancer patients* (Cancer cell international) | TLS signature applied to Wu Visium/scRNA; TLS-associated regions with macrophage state shifts and CD8/B-cell communication. | Uses Zenodo 10.5281/zenodo.4739739 and GSE176078 | yes |

### Methods

| Paper | Key finding | Data accession | Reuses Wu data |
|---|---|---|---|
| [Erickson 2022](https://doi.org/10.1038/s41586-022-05023-2) — *Spatially resolved clonal copy number alterations in benign and malignant tissue* (Nature) | SpatialInferCNV: genome-wide CNV inferred from Visium across whole prostates reveals clonal patterns including in benign tissue. | EGAS00001006124 (controlled); Mendeley Data; figshare 19666317 | no |
| [Shafighi 2024](https://doi.org/10.1038/s41467-024-53374-3) — *Integrative spatial and genomic analysis of tumor heterogeneity with Tumoroscope* (Nature communications) | Tumoroscope integrates H&E, WES and ST to map point-mutation-defined clones in spots; new breast cancer dataset shows clone co-localisation/exclusion. | EGA EGAD00001011061 / EGAS00001006851 (controlled); Zenodo 10.5281/zenodo.10255434 | no |
| [He 2025](https://doi.org/10.1038/s41587-024-02173-8) — *Starfysh integrates spatial transcriptomic and histologic data to reveal heterogeneous tumor-immune hubs* (Nature biotechnology) | Starfysh: archetypal deconvolution integrating histology; identified tumour–immune hubs in TNBC; used Wu scRNA signatures and Wu Visium sample CID44971 for benchmarking. | Zenodo 10.5281/zenodo.10460548, 10.5281/zenodo.6477641; GEO GSE218951; uses GSE176078 | yes |
| [Vahid 2023](https://doi.org/10.1038/s41587-023-01697-9) — *High-resolution alignment of single-cell and spatial transcriptomes with CytoSPACE* (Nature biotechnology) | CytoSPACE maps individual scRNA cells to spots via optimisation; benchmarked on breast cancer using Wu scRNA mapped to Visium and MERSCOPE. | Uses GSE176078 (+Wu Visium per full text) | yes |
| [Rao 2026](https://doi.org/10.1038/s41467-026-72388-7) — *Charting spatial ligand-target activity using Renoir* (Nature communications) | Renoir infers spatial ligand–target activity niches; applied to datasets incl. Wu breast Visium. | Uses Zenodo 10.5281/zenodo.4739739, GSE176078; figshare 23972991 | yes |
| [Zuo 2024](https://doi.org/10.1038/s41467-024-49171-7) — *Dissecting tumor microenvironment from spatially resolved transcriptomics data by heterogeneous graph learning* (Nature communications) | stKeep heterogeneous-graph learning of cell/gene modules and per-cell CCC; applied to breast cancer Visium including Wu data. | Uses Zenodo 10.5281/zenodo.4739739, GSE176078; figshare 25284694 | yes |
| [Andersson 2020](https://doi.org/10.1038/s42003-020-01247-y) — *Single-cell and spatial transcriptomics enables probabilistic inference of cell type topography* (Communications biology) | Stereoscope: negative-binomial model mapping scRNA cell types onto ST spots. | software | no |
| [Kleshchevnikov 2022](https://doi.org/10.1038/s41587-021-01139-4) — *Cell2location maps fine-grained cell types in spatial transcriptomics* (Nature biotechnology) | cell2location: Bayesian hierarchical deconvolution with spot-level detection sensitivity; fine-grained mapping. | software | no |
| [Cable 2022](https://doi.org/10.1038/s41587-021-00830-w) — *Robust decomposition of cell type mixtures in spatial transcriptomics* (Nature biotechnology) | RCTD: platform-effect-aware cell-type decomposition for spot/bead ST. | software | no |
| [Ma 2022](https://doi.org/10.1038/s41587-022-01273-7) — *Spatially informed cell-type deconvolution for spatial transcriptomics* (Nature biotechnology) | CARD: spatially informed (CAR prior) deconvolution with refined-resolution maps. | software | no |
| [Biancalani 2021](https://doi.org/10.1038/s41592-021-01264-7) — *Deep learning and alignment of spatially resolved single-cell transcriptomes with Tangram* (Nature methods) | Tangram: deep-learning alignment of scRNA to spatial data. | software | no |
| [Li 2022](https://doi.org/10.1038/s41592-022-01480-9) — *Benchmarking spatial and single-cell transcriptomics integration methods for transcript distribution prediction and cell type deconvolution* (Nature methods) | Benchmark of 16 integration methods; cell2location, SpatialDWLS and RCTD performed best for deconvolution. | benchmark (public datasets) | no |
| [Zhao 2021](https://doi.org/10.1038/s41587-021-00935-2) — *Spatial transcriptomics at subspot resolution with BayesSpace* (Nature biotechnology) | BayesSpace: Bayesian spatial clustering and sub-spot enhancement of Visium. | software | no |
| [Long 2023](https://doi.org/10.1038/s41467-023-36796-3) — *Spatially informed clustering, integration, and deconvolution of spatial transcriptomics with GraphST* (Nature communications) | GraphST: graph self-supervised contrastive learning for domains, integration and deconvolution. | software | no |
| [Varrone 2024](https://doi.org/10.1038/s41588-023-01588-4) — *CellCharter reveals spatial cell niches associated with tissue remodeling and cell plasticity* (Nature genetics) | CellCharter: scalable niche discovery across samples with cluster-stability selection and niche shape/boundary analysis. | software | no |
| [Birk 2025](https://doi.org/10.1038/s41588-025-02120-6) — *Quantitative characterization of cell niches in spatially resolved omics data* (Nature genetics) | NicheCompass: graph deep learning modelling cellular communication to define interpretable niches; scalable to atlases. | software; Zenodo 10.5281/zenodo.14621258 | no |
| [Schürch 2020](https://doi.org/10.1016/j.cell.2020.10.021) — *Coordinated Cellular Neighborhoods Orchestrate Antitumoral Immunity at the Colorectal Cancer Invasive Front* (Cell) | CODEX of colorectal cancer; 'cellular neighbourhoods' (windowed k-means) and CN coupling at invasive front associated with survival. | — | no |
| [Cang 2023](https://doi.org/10.1038/s41592-022-01728-4) — *Screening cell-cell communication in spatial transcriptomics via collective optimal transport* (Nature methods) | COMMOT: collective optimal transport for spatial CCC with competition among ligands/receptors; infers signalling direction. | software | no |
| [Dimitrov 2024](https://doi.org/10.1038/s41556-024-01469-w) — *LIANA+ provides an all-in-one framework for cell-cell communication inference* (Nature cell biology) | LIANA+: unified framework incl. spatially informed bivariate local metrics, MISTy integration and multi-view factorisation. | software | yes |
| [Tanevski 2022](https://doi.org/10.1186/s13059-022-02663-5) — *Explainable multiview framework for dissecting spatial relationships from highly multiplexed data* (Genome biology) | MISTy: explainable multi-view models of intra-/juxta-/para-view relationships in spatial omics. | software | no |
| [Browaeys 2020](https://doi.org/10.1038/s41592-019-0667-5) — *NicheNet: modeling intercellular communication by linking ligands to target genes* (Nature methods) | NicheNet: ligand→target gene prior model linking ligands to downstream programs. | software | no |
| [Jin 2025](https://doi.org/10.1038/s41596-024-01045-4) — *CellChat for systematic analysis of cell-cell communication from single-cell transcriptomics* (Nature protocols) | CellChat v2 protocol incl. spatially constrained communication inference. | software | no |
| [Ma 2024](https://doi.org/10.1038/s41592-024-02438-9) — *Inferring allele-specific copy number aberrations and tumor phylogeography from spatially resolved transcriptomics* (Nature methods) | CalicoST: allele-specific CNA and spatial clone/phylogeography from ST using BAF + RDR with HMRF. | EGAS00001006124 (controlled); phs002371 (controlled); Zenodo 10.5281/zenodo.10986535 | no |
| [Elyanow 2021](https://doi.org/10.1088/1478-3975/abbe99) — *STARCH: copy number and clone inference from spatial transcriptomics data* (Physical biology) | STARCH: HMRF-based CNV and clone inference from ST expression. | software | no |
| [Zhang 2024](https://doi.org/10.1038/s41587-023-02019-9) — *Inferring super-resolution tissue architecture by integrating spatial transcriptomics with histology* (Nature biotechnology) | iStar: hierarchical image features + ST to predict super-resolution (near single-cell) gene expression and tissue architecture, incl. TLS detection. | software | no |
| [Hu 2023](https://doi.org/10.1016/j.cels.2023.03.008) — *Deciphering tumor ecosystems at super resolution from spatial transcriptomics with TESLA* (Cell systems) | TESLA: super-resolution ST via histology, detecting tumour/immune regions and TLS. | software | no |
| [He 2020](https://doi.org/10.1038/s41551-020-0578-x) — *Integrating spatial gene expression and breast tumour morphology via deep learning* (Nature biomedical engineering) | ST-Net: deep learning predicts spatial gene expression from breast cancer H&E (HER2+ cohort). | not extracted automatically (no open full-text XML) — check the paper's Data Availability | no |
| [Chen 2024](https://doi.org/10.1038/s41591-024-02857-3) — *Towards a general-purpose foundation model for computational pathology* (Nature medicine) | UNI: self-supervised pathology foundation model (100M+ patches) with strong transfer across tasks. | model weights (gated, Hugging Face) | no |
| [Wang 2025](https://doi.org/10.1038/s41467-025-56618-y) — *Benchmarking the translational potential of spatial gene expression prediction from histology* (Nature communications) | Benchmark of histology-to-ST prediction methods for translational utility (incl. HER2+ breast ST). | Zenodo 10.5281/zenodo.14602489 | no |
| [Palla 2022](https://doi.org/10.1038/s41592-021-01358-2) — *Squidpy: a scalable framework for spatial omics analysis* (Nature methods) | Squidpy: scalable spatial graph, neighbourhood enrichment, Ripley's statistics, Moran's I, ligand–receptor. | software | no |
| [Oliveira 2025](https://doi.org/10.1038/s41588-025-02193-3) — *High-definition spatial transcriptomic profiling of immune cell populations in colorectal cancer* (Nature genetics) | Visium HD (2 µm bins) in colorectal cancer resolved macrophage subpopulations at tumour boundary; methods for HD binning/deconvolution. | GEO GSE280318; Zenodo 10.5281/zenodo.15042463 | no |

### Reviews

| Paper | Key finding | Data accession | Reuses Wu data |
|---|---|---|---|
| [An 2024](https://doi.org/10.3389/fimmu.2024.1499301) — *Spatial transcriptomics in breast cancer: providing insight into tumor heterogeneity and promoting individualized therapy* (Frontiers in immunology) | Review of breast cancer spatial transcriptomics applications to heterogeneity and TME. | review | no |

## Caveats

- Accessions were extracted automatically from open full text and should be confirmed in each Data Availability statement before download. Controlled-access (EGA/dbGaP) sets require DAC approval.
- The 'reuses Wu data' flags rest on full-text mentions of Zenodo 4739739 / GSE176078 / 'Wu et al.'. Papers without open full text could not be checked, so absence is provisional.
- The novelty checks are search-based (PubMed, Europe PMC open-access full text) as of Dec 2026. Preprints and paywalled papers may contain overlapping work.