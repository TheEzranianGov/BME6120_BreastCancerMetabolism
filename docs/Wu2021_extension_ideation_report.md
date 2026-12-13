# Extending the Wu 2021 breast atlas

## Bottom line

The most promising orthogonal direction is **metabolic zonation**. The question is whether the spatially exclusive EMT/IFN (GM3) and proliferative (GM4) cancer-cell programs of [Wu 2021](https://doi.org/10.1038/s41588-021-00911-1) are two ends of a metabolic axis. That axis would be hypoxic/glycolytic and EMT-like at one end, and OXPHOS/one-carbon-high and proliferative at the other. A bounded preliminary test on the public data supports this. After correcting for sequencing depth, hypoxia scores track EMT within every one of 19 tumours and in all 6 Visium sections. OXPHOS scores anti-track EMT in every tumour and every section. Hypoxia and glycolysis scores also decay with distance from necrosis, which is the expected physiological gradient (figure below). The direction is laptop-feasible on open data. It can be calibrated against measured breast metabolomes and proteomes, and the literature sweep found no prior study that has done this on this atlas (provisional; see caveats).

Two other directions are strong companions, one for each of the other parts of your deliverable:

- **Revisit section:** a modern-pipeline audit of the original claims. This means ambient-RNA and doublet correction, consensus malignant-cell calling, and a crosswalk of GM1–GM7 to pan-cancer meta-programs. It also includes ecotypes re-derived with newer deconvolution, using the matched bulk RNA-seq as ground truth.
- **Extension section:** a spatial re-analysis that replaces pairwise Pearson colocalization with modern deconvolution, niche discovery and distance-to-boundary gradients. This supplies the spatial machinery that the metabolic question needs anyway.

![Preliminary analysis: metabolic programs across Wu 2021 cell states and their coupling in single cells and intact tissue](../results/wu2021_preliminary_metabolic_spatial/prelim_metabolic_spatial.png)

*Figure. (a) Metabolic program scores per cell state, from patient-level pseudobulk (594 cell-state × patient groups with ≥20 cells; states present in ≥3 patients; colour = mean per-gene z-score). (b) Within-patient Spearman correlations between depth-adjusted program scores. Circles: scRNA-seq cancer cells, one point per tumour (n = 19 tumours with ≥150 cancer cells). Triangles: cancer-annotated Visium spots, one point per section (n = 6), with epithelial content regressed out. Gene sets were made disjoint: genes shared between hypoxia and EMT were removed, as were immediate-early/dissociation genes. Bars are medians. (c) Spot scores versus distance to the nearest pathologist-annotated necrotic spot in TNBC 1142243F (3,627 invasive-cancer spots; mean ± s.e.).*

---

## 1. Public data audit

Wu et al. deposited processed scRNA-seq and matched bulk RNA-seq in GEO (GSE176078), Visium data on Zenodo (10.5281/zenodo.4739739), and raw reads in controlled-access EGA (EGAS00001005173). Downloading and parsing these files showed four things that constrain the project design:

1. **The GEO object is smaller than the paper's cohort.** It holds 100,064 cells × 29,733 genes (177,994,136 non-zero entries), whereas the paper reports 130,246 cells passing QC. The difference is not explained in the main text. It should be reconciled before any reanalysis claims to "reproduce" the paper. The metadata carry three annotation tiers (major, minor, and 49 "subset" states), patient, clinical subtype and QC fields.
2. **The raw reads are controlled access.** Anything that needs empty droplets, BAM files or SNPs requires an EGA Data Access Committee application. That covers CellBender/SoupX ambient-RNA removal, re-calling cells, intron-aware counting, RNA velocity and allele-aware clone inference. Approval timelines vary, so these analyses belong in a later phase. Analyses that work on filtered counts can start now.
3. **The Visium release is counts, images, spot positions and pathologist annotations only.** There are 6 sections: 4 TNBC and 2 ER+, with 1,127–4,895 spots each. The Stereoscope deconvolution outputs are not deposited, so any spot-level cell-type analysis has to re-run deconvolution. Annotations are composite labels such as "Invasive cancer + stroma + lymphocytes". Sample 1142243F includes 568 necrosis spots and 10 TLS spots, which makes it useful for gradient analyses. All 18 matrix, feature and barcode files are named `.gz` but are not gzip-compressed, so loaders that assume gzip fail.
4. **The CITE-seq protein data are not in the GEO tarball.** The 157-antibody panel covers four tumours. The paper points to the Broad Single Cell Portal (SCP1039) for processed data; whether the antibody-derived tag counts are there has not been checked. They are the only paired RNA–protein ground truth for the "derive protein from transcripts" question.

---

## 2. Revisiting the original analysis

*Candidate content for pages 1–2.*

The analyses in Wu et al. used Cell Ranger 2, Seurat v3, inferCNV, Monocle 2, Stereoscope and CIBERSORTx/DWLS. Each has a successor with published benchmarks. A revisit section is strongest if it asks, claim by claim, *which conclusions survive current methods*, rather than just re-running a newer pipeline.

**Preprocessing and malignant-cell calls.** Ambient RNA and doublets are now treated as standard corrections ([Heumos 2023](https://doi.org/10.1038/s41576-023-00586-w)). Background removal measurably changes marker detection and differential expression ([Janssen 2023](https://doi.org/10.1186/s13059-023-02978-x)). A 2026 benchmark found no single best decontamination tool ([Nie 2026](https://doi.org/10.1038/s41467-026-77458-4)). On the GEO counts, DecontX and scDblFinder ([Germain 2022](https://doi.org/10.12688/f1000research.73600.2)) can run now. CellBender ([Fleming 2023](https://doi.org/10.1038/s41592-023-01943-7)) needs the EGA reads. Malignant calls from inferCNV can be compared against CopyKAT ([Gao 2021](https://doi.org/10.1038/s41587-020-00795-2)) and SCEVAN ([De Falco 2023](https://doi.org/10.1038/s41467-023-36790-9)). Expression-only CNV callers are unreliable across tumour types ([Chen 2025](https://doi.org/10.1093/pcmedi/pbaf011)), so a consensus call matters most for the flat-CNV ER+ tumours.

**Gene modules versus pan-cancer meta-programs.** Wu's seven modules predate the 41 consensus meta-programs of [Gavish 2023](https://doi.org/10.1038/s41586-023-06130-4) and the expanded 3CA resource ([Tyler 2025](https://doi.org/10.1038/s43018-025-00957-8)). Pan-cancer work has shown that hypoxia, interferon and partial-EMT states pair with specific microenvironments ([Barkley 2022](https://doi.org/10.1038/s41588-022-01141-9)). A GM1–GM7 → meta-program crosswalk, re-derived with cNMF ([Kotliar 2019](https://doi.org/10.7554/elife.43803)), is cheap. It also tests whether GM3 is a single program or a merger of separate hypoxia, IFN and EMT programs. The preliminary data suggest the hypoxia component is real (Section 4).

**Ecotypes.** The nine METABRIC ecotypes used CIBERSORTx/DWLS. A breast-specific benchmark found BayesPrism and DWLS performed best, and that most methods confuse cancer and normal epithelium as purity rises ([Tran 2023](https://doi.org/10.1038/s41467-023-41385-5)). BayesPrism ([Chu 2022](https://doi.org/10.1038/s43018-022-00356-3)) and EcoTyper ([Luca 2021](https://doi.org/10.1016/j.cell.2021.09.014)) are the natural successors. GSE176078 contains matched FFPE bulk RNA-seq for the same tumours, which is rare matched ground truth for calibrating deconvolution.

**Spatial claims.** Wu inferred CAF–T-cell and macrophage–T-cell interactions from Pearson colocalisation and products of ligand and receptor expression. A systematic study that included Wu data found that ligand–receptor predictions agree only weakly with colocalisation ([Pareja-Lorente 2025](https://doi.org/10.1186/s13059-025-03677-5)). Stereoscope has been followed by cell2location and RCTD, which ranked among the best deconvolution methods in a benchmark of 16 ([Li 2022](https://doi.org/10.1038/s41592-022-01480-9)). A revisit can re-deconvolve the six sections and re-test each spatial claim with distance- and competition-aware CCC: COMMOT ([Cang 2023](https://doi.org/10.1038/s41592-022-01728-4)), LIANA+ ([Dimitrov 2024](https://doi.org/10.1038/s41556-024-01469-w)) and NicheNet ([Browaeys 2020](https://doi.org/10.1038/s41592-019-0667-5)).

**A pitfall to report in the revisit.** Gene-set scores in single cells are confounded by per-cell capture depth. In this dataset, the raw hypoxia score correlated with log UMI count at median ρ = 0.61 within tumours. Before depth correction, every metabolic program correlated positively with every other (all medians > 0). Several of the published GSE176078 reanalyses use exactly this kind of score, so showing the confound and its correction is a useful methodological point in its own right.

---

## 3. Extension directions

*Candidate content for pages 3–4.*

The directions below combine the questions you posed, questions derived from them, and the three literature sweeps. Each states the testable question, the open data, and what is already known. The novelty notes rest on open-access full-text searches and are provisional.

### 3.1 Metabolic behaviour of the cells

**Q1. Is GM3/GM4 exclusivity a metabolic zonation?** The question is whether EMT/IFN cancer cells occupy hypoxic, glycolytic, OXPHOS-low zones and proliferative cells occupy oxygenated, OXPHOS- and one-carbon-high zones. Section 4 gives preliminary support. The next step is flux-level inference with Compass ([Wagner 2021](https://doi.org/10.1016/j.cell.2021.05.045)), METAFlux ([Huang 2023](https://doi.org/10.1038/s41467-023-40457-w)) or scFEA ([Alghamdi 2021](https://doi.org/10.1101/gr.271205.120)) on per-patient metacells. The spatial anchor would be distance from necrosis and from vessel-rich spots, used as a perfusion proxy. Measured TNBC metabolomes independently split into lipogenic, glycolytic and mixed subtypes ([Gong 2021](https://doi.org/10.1016/j.cmet.2020.10.012)) and into ceramide/fatty-acid versus oxidation groups ([Xiao 2022](https://doi.org/10.1038/s41422-022-00614-0)), which gives a measured prior to map GMs onto. Pan-cancer Visium places metabolic activity at tumour-microregion centres and antigen presentation at leading edges ([Mo 2024](https://doi.org/10.1038/s41586-024-08087-4)). That is a direct prediction to test here.

**Q2. Calibration: do transcript-derived metabolic scores predict measured metabolites at all?** The Locasale single-cell analysis warned that glycolytic and mitochondrial programs both co-vary with hypoxia ([Xiao 2019](https://doi.org/10.1038/s41467-019-11738-0)). The Cancer Atlas of Metabolic Profiles found that gene–metabolite coupling in tumours is concentrated in enzyme–substrate pairs and a few hub metabolites ([Benedetti 2023](https://doi.org/10.1038/s42255-023-00817-8)). The calibration step would deconvolve CAMP's breast cohort (GSE37751, with matched metabolomics) using the Wu reference. It would then ask whether flux predictions explain metabolite variation beyond what cell composition explains. This step makes every downstream metabolic claim defensible.

**Q3. Which stromal and immune cells shape the local metabolite environment?** The heatmap in the figure shows three strong patterns. LAM1, LAM2 and CXCL10 macrophages carry the highest lipid-uptake/storage scores (1.47, 1.25, 0.99) and cholesterol-efflux scores (1.38, 1.45, 1.43). Basal and cycling cancer cells carry the highest serine/one-carbon scores (1.02, 1.12). ACKR1 venular endothelium and iCAF s1 carry the highest NT5E/ENTPD1 adenosine-axis scores (1.31, 1.02). These suggest metabolite-mediated rather than protein-mediated communication: cholesterol/oxysterol and LXR signalling from LAMs, and adenosine from stroma and vessels. MEBOCOST ([Zheng 2025](https://doi.org/10.1093/nar/gkaf569)) and LIANA+ with MetalinksDB ([Farr 2024](https://doi.org/10.1093/bib/bbae347)) can test these channels and check them against spatial proximity. A mouse study showed that ceramide drives an immunosuppressive TREM2+ macrophage state ([Sun 2024](https://doi.org/10.1038/s41467-024-45084-7)), which gives a mechanistic hypothesis for LAMs.

**Q4. Derived question: is the stromal adenosine axis connected to ecotype E2's good prognosis?** E2 was defined by CXCL12+/ACKR1+ endothelium and iCAF s1. These are the same states that score highest for NT5E/ENTPD1 here. Adenosine is generally immunosuppressive, so the overlap is a testable paradox. The test would score the adenosine axis within METABRIC/TCGA ecotypes and check whether it modifies the E2 survival effect.

**Q5. Derived question: the adipose front.** Dissociation loses adipocytes, but Visium retains adipose-annotated spots. Adipocyte-derived oleate protects TNBC cells from ferroptosis through ACSL3 ([Xie 2022](https://doi.org/10.1186/s13045-022-01297-1)). Tumour cells trigger adipocyte lipolysis through GJB3 gap junctions ([Williams 2025](https://doi.org/10.1038/s41467-025-62486-3)). LAM-like macrophages have already been mapped at the tumour–adipose interface using Wu Visium ([Liu 2022](https://doi.org/10.1080/2162402x.2022.2085432)). The open question is whether ferroptosis-protection (ACSL3/SCD/GPX4) and lipolysis programs form gradients across the adipose boundary in cancer spots. A related question for ER+ tumours is whether local oestrogen-synthesis genes, such as aromatase, are spatially organised around adipose stroma. That hypothesis is not drawn from the retrieved literature and needs its own search.

### 3.2 Spatial heterogeneity and organisation

**Q6. Niches rather than pairs.** Wu's colocalisation was pairwise. Niche-discovery methods now find multicellular units and their boundaries. Options include CellCharter ([Varrone 2024](https://doi.org/10.1038/s41588-023-01588-4)), NicheCompass ([Birk 2025](https://doi.org/10.1038/s41588-025-02120-6)) and cellular neighbourhoods ([Schürch 2020](https://doi.org/10.1016/j.cell.2020.10.021)). In TNBC, recurrence has been linked to border and ECM-remodelling niches identified by differential-niche testing ([Ranek 2026](https://doi.org/10.1038/s43018-026-01122-5)). A harmonised niche atlas could deconvolve Wu Visium, HER2ST ([Andersson 2021](https://doi.org/10.1038/s41467-021-26271-2)) and the 92-patient TNBC Visium cohort ([Wang 2024](https://doi.org/10.1038/s41467-024-54145-w)) with one Wu-tier reference. It would test whether the LAM2–PD-1+ T-cell neighbourhood is conserved across subtypes. The literature sweep found no harmonised multi-subtype niche atlas.

**Q7. Gradients across the tumour–stroma interface.** The design uses signed distance to the malignant boundary, with GM scores, CAF states, LAMs and metabolic programs modelled as smooth functions of distance. A core-to-periphery drug-sensitivity gradient has already been reported in these sections ([Jiménez-Santos 2024](https://doi.org/10.1093/narcan/zcae046)). Module-level gradients have not. The necrosis-distance analysis in the figure is a working template.

**Q8. Genetic or microenvironmental?** Do GM3 and GM4 regions correspond to different copy-number clones or to different niches within one clone? Expression-based spatial CNV inference ([Erickson 2022](https://doi.org/10.1038/s41586-022-05023-2)) runs on the open counts. Allele-aware CalicoST ([Ma 2024](https://doi.org/10.1038/s41592-024-02438-9)) needs EGA BAMs. Either answer is informative. A genetic answer means a clone-specific phenotype. A microenvironmental answer means plasticity, which would fit the metabolic-zonation hypothesis.

**Q9. Spot-level data at higher resolution.** iStar ([Zhang 2024](https://doi.org/10.1038/s41587-023-02019-9)) and TESLA ([Hu 2023](https://doi.org/10.1016/j.cels.2023.03.008)) super-resolve Visium from H&E. The same models could transfer GM and metabolic scores to H&E-only cohorts such as TCGA-BRCA, given pathology foundation-model features ([Chen 2024](https://doi.org/10.1038/s41591-024-02857-3)). Single-cell spatial validation is available in the open Xenium/Visium/Flex breast dataset ([Janesick 2023](https://doi.org/10.1038/s41467-023-43458-x)). Training needs a GPU.

### 3.3 Newer pipelines on raw data

**Q10. Which Wu cell states depend on 2021-era preprocessing?** With EGA access, the tumours could be re-counted with intron-aware STARsolo or alevin-fry ([He 2022](https://doi.org/10.1038/s41592-022-01408-3)), then corrected with CellBender and scDblFinder. The states most exposed to correction are LAM1/LAM2 (ambient lipid transcripts), the "transitioning" CAF s3, and any hybrid-looking state. RNA velocity in tumours needs caution ([Bergen 2021](https://doi.org/10.15252/msb.202110282)).

**Q11. Allele-aware clones.** Numbat ([Gao 2022](https://doi.org/10.1038/s41587-022-01468-y)) on the EGA reads would give clone trees for the 26 primary tumours. Only one PMC record combined Numbat with GSE176078, and it was a brain-metastasis atlas.

**Q12. Normal-breast anchoring.** The question is which "tumour" states also exist in healthy breast. The Human Breast Cell Atlas ([Kumar 2023](https://doi.org/10.1038/s41586-023-06252-9)) and the 55-donor atlas ([Reed 2024](https://doi.org/10.1038/s41588-024-01688-9)) allow scANVI/scArches mapping ([Lotfollahi 2022](https://doi.org/10.1038/s41587-021-01001-7)) and a cleaner diploid reference for CNV calls. Foundation-model embeddings remain unproven: in zero-shot tests they were outperformed by scVI or highly-variable-gene baselines ([Kedzierska 2025](https://doi.org/10.1186/s13059-025-03574-x)). They suit a benchmark, not a primary method.

### 3.4 Proteomic inference and integration

**Q13. Can transcripts stand in for protein, and where do they fail?** Wu imputed CITE-seq protein with Seurat anchor transfer from four tumours. Newer predictors model protein background and uncertainty: totalVI ([Gayoso 2021](https://doi.org/10.1038/s41592-020-01050-x)), sciPENN ([Lakkis 2022](https://doi.org/10.1038/s42256-022-00545-w)) and scTranslator ([Liu 2025](https://doi.org/10.1038/s41551-025-01528-z)). A 2026 benchmark found learned predictions beat cognate mRNA but depend strongly on cell-type overlap between training and test data ([Fisher 2026](https://doi.org/10.1186/s13059-026-04083-1)). With only four training tumours, leave-one-tumour-out validation is the key test. The first claim to test is whether LAM2's PD-L1/PD-L2 protein positivity survives.

**Q14. Do Wu's RNA programs hold at the proteome level?** CPTAC breast proteomes ([Krug 2020](https://doi.org/10.1016/j.cell.2020.10.036); [Mertins 2016](https://doi.org/10.1038/nature18003)) and a deep 10,000-protein cohort ([Johansson 2019](https://doi.org/10.1038/s41467-019-09018-y)) can be deconvolved with the Wu reference. The analysis would test whether GM, LAM, CAF and metabolic-enzyme signals reproduce at the protein level, and flag enzymes with poor mRNA–protein concordance ([Savage 2024](https://doi.org/10.1016/j.cell.2024.05.039)). This is the most direct protein check of Q1. For example, are PHGDH/PSAT1 and OXPHOS complex proteins higher in proliferative, basal-rich tumours?

**Q15. Ecotypes versus imaged tissue structures.** METABRIC tumours carry both Wu ecotype calls (from expression) and imaging mass cytometry TME structures ([Danenberg 2022](https://doi.org/10.1038/s41588-022-01041-y); [Jackson 2020](https://doi.org/10.1038/s41586-019-1876-x)). A patient-by-patient comparison would test whether ecotypes are real tissue units. Wu et al. named integration with these mass-cytometry studies as a future direction. Patient-ID overlap between the cohorts must be confirmed first.

### 3.5 Metabolomic and lipidomic integration

**Q16. Measured metabolomes and lipidomes as external validation.** Three cohorts are usable now: FUSCC TNBC metabolomic subtypes ([Gong 2021](https://doi.org/10.1016/j.cmet.2020.10.012)), polar and lipid metabolomes of 330 TNBCs ([Xiao 2022](https://doi.org/10.1038/s41422-022-00614-0)), and an untargeted TNBC/ER+ study ([Liao 2021](https://doi.org/10.1158/0008-5472.can-21-2745)). All three report a lipid versus glycolytic/nucleotide axis. Mapping Wu GMs and ecotypes onto those subtypes, through deconvolution of the matched transcriptomes, ties single-cell states to measured chemistry. Breast MALDI imaging already links phosphatidylinositol species to checkpoint gene expression ([Kawashima 2019](https://doi.org/10.1038/s41416-019-0662-8)). Same-section DESI-MSI plus Visium has been shown in breast tissue ([Godfrey 2025](https://doi.org/10.1002/anie.202502028)), with SpaMTP for joint analysis ([Causer 2026](https://doi.org/10.1038/s41592-026-03140-8)). These would be the wet-lab follow-up rather than part of this project.

### 3.6 Additional derived questions

**Q17. Treatment-cohort tests.** Wu has no response data. Its states can be label-transferred into the anti-PD-1 window trial ([Bassez 2021](https://doi.org/10.1038/s41591-021-01323-8)) and the TNBC chemo-immunotherapy cohort ([Zhang 2021](https://doi.org/10.1016/j.ccell.2021.09.010)). Spatial response predictors from the NeoTRIP imaging study ([Wang 2023](https://doi.org/10.1038/s41586-023-06498-3)) can be scored on Wu sections. A metabolic version asks whether the hypoxic/EMT zone is the immune-excluded zone.

**Q18. Metabolic heterogeneity as a second axis of intratumour heterogeneity.** SCSubtype showed that 13 of 20 tumours have < 90 % of cells in one subtype. Is metabolic heterogeneity within a tumour aligned with subtype heterogeneity or independent of it? Glycolytic heterogeneity can be non-genetic and fast-switching ([Kondo 2021](https://doi.org/10.1016/j.celrep.2021.108750)). Snapshot data may therefore under-count it.

---

## 4. Preliminary evidence

**What was done.** The GEO count matrix was streamed in chunks because about 2 GB of RAM was free. Two objects were built: pseudobulk sums for each of 1,059 cell-state × patient groups, and a per-cell matrix restricted to 3,036 metabolic and marker genes. Library sizes matched the deposited `nCount_RNA` exactly. Program scores were the mean of per-gene z-scores within each patient. They were then residualised on log UMI and log genes detected. Gene sets came from MSigDB Hallmark/KEGG (release 2024.1) plus small curated sets. For the coupling tests, the 18 genes shared between the hypoxia and EMT Hallmarks were removed from both sets, and immediate-early genes were removed from hypoxia, EMT and glycolysis. Visium scores were computed the same way per section. In cancer-annotated spots, an EPCAM/KRT8/KRT18/KRT19 epithelial-content covariate was also regressed out.

**Results.**

| Comparison | scRNA-seq, median ρ (tumours in the expected direction) | Visium cancer spots, median ρ (sections in the expected direction) |
|---|---|---|
| Hypoxia vs EMT | 0.18 (19/19 positive) | 0.22 (6/6 positive) |
| OXPHOS vs EMT | −0.16 (19/19 negative) | −0.31 (6/6 negative) |
| Hypoxia vs proliferation | −0.09 (17/19 negative) | −0.04 (5/6 negative) |
| OXPHOS vs proliferation | 0.05 (16/19 positive) | 0.17 (6/6 positive) |

In single cells, the proliferation score also tracked serine/one-carbon (15/19 tumours with ρ > 0.1), mTORC1 (14/19) and glutathione (12/19) after depth adjustment. In TNBC 1142243F, hypoxia (ρ = −0.25) and glycolysis (ρ = −0.24) scores decreased with distance from necrosis across 3,627 invasive-cancer spots. Proliferation peaked 300–500 µm from necrosis. All ten programs showed positive spatial autocorrelation in every section. Moran's I ranged from 0.39–0.68 for EMT, 0.25–0.69 for IFN-γ, 0.18–0.60 for OXPHOS and 0.01–0.11 for serine/one-carbon (99-permutation p ≤ 0.28 throughout, mostly 0.01).

**How far this goes.** The coupling replicates in tissue that was never dissociated, which argues against a pure dissociation-stress artefact, and the necrosis gradient behaves as physiology predicts. Several limits remain:

- These are gene-set expression scores, not fluxes.
- Visium spots mix cell types. The spot-level "EMT" score still carries stromal signal after the epithelial covariate, so deconvolution-based cancer-cell-specific scores are the necessary next step.
- There are only six sections, two of them ER+.
- No multiple-testing framework was applied across the exploratory programs in the heatmap.
- The heatmap z-scores are dominated by cell identity. The plasmablast column is uniformly low, consistent with low-complexity cells rather than biology.

---

## 5. Ranking the directions

Scores are judgement calls on a 1–3 scale. Novelty reflects the provisional literature checks.

| Direction | Fits which page | Novelty | Feasibility now (open data, laptop) | Risk |
|---|---|---|---|---|
| Metabolic zonation of GM3/GM4 with calibration (Q1, Q2, Q14, Q16) | Extension | 3 | 3 | Transcript-based "metabolism" may not reflect flux; addressed by the CAMP/CPTAC calibration |
| Modern-method audit of the original claims (Section 2) | Revisit | 2 | 3 (GEO-level); 1 (EGA-level) | Partly incremental unless framed claim by claim |
| Niche atlas and interface gradients (Q6, Q7) | Extension | 2–3 | 3 for Wu + HER2ST; 2 for the 92-patient cohort | Platform differences between ST v1 and Visium |
| Metabolite-mediated communication of LAMs and stroma (Q3, Q4) | Extension | 3 | 3 | No ground truth; needs spatial support |
| Protein re-imputation with leave-one-tumour-out validation (Q13) | Revisit or extension | 2 | Depends on locating the ADT counts | Only four training tumours |
| Ecotypes vs IMC structures (Q15) | Extension | 3 | 2 (patient-ID matching) | IMC panel lacks LAM markers |
| Spatial clones vs GMs (Q8) | Extension | 3 | 2 (expression CNV); 1 (CalicoST) | Spot admixture blurs CNV signal |
| Allele-aware clones and re-quantification (Q10, Q11) | Revisit | 3 | 1 (EGA DAC, HPC) | Access timeline |
| H&E transfer to TCGA (Q9) | Extension | 2 | 1 (GPU) | Domain shift |

**Suggested package for the 5-page deliverable.**

- **Pages 1–2 (revisit):** the GEO-level audit. Use consensus malignant calls, the GM → meta-program crosswalk, the depth-confound demonstration, and BayesPrism ecotypes checked against the matched bulk. Re-deconvolve Visium with cell2location or RCTD and re-test two or three headline spatial claims.
- **Pages 3–4 (extension):** metabolic zonation. Build cancer-cell-specific spatial metabolic maps and necrosis/vessel/boundary gradients. Add flux inference on metacells, calibrated against CAMP metabolomics. Add a protein-level check in CPTAC.
- **Page 5 (figures):** one figure for the audit, and one built on the prototype above.

---

## 6. Literature caveats

- The three literature sweeps retrieved and DOI-verified 49 (metabolism/proteomics), 55 (spatial) and 54 (pipelines/atlases) records. Their full reports, with per-paper data accessions, are [wu2021_metabolic_proteomic_extensions_review.md](literature/wu2021_metabolic_proteomic_extensions_review.md), [breast_spatial_lit_report.md](literature/breast_spatial_lit_report.md) and [wu2021_pipelines_atlases_review.md](literature/wu2021_pipelines_atlases_review.md).
- Statements that something "has not been done" rest on Europe PMC open-access full-text searches. Those searches miss paywalled papers and papers that cite the atlas only by DOI. GSE176078 appears in about 585–589 PMC full texts, so overlap is likely somewhere. The hits for the top directions should be read before claiming novelty.
- Several data accessions were extracted automatically from full texts and are marked unverified in the sub-reports. Confirm each Data Availability statement before planning downloads.
- Three integrated atlases (Xu 2024, Altman 2024, Tran 2023) were judged to reuse Wu data from their descriptions, not from their methods sections. A larger integrated atlas is no longer novel on its own.

## Supporting files

- [prelim_metabolic_spatial.png](../results/wu2021_preliminary_metabolic_spatial/prelim_metabolic_spatial.png): preliminary figure
- [metabolic_program_by_cellstate.csv](../results/wu2021_preliminary_metabolic_spatial/metabolic_program_by_cellstate.csv): program scores per cell state (panel a)
- [coupling_scRNA_vs_visium.csv](../results/wu2021_preliminary_metabolic_spatial/coupling_scRNA_vs_visium.csv): per-tumour and per-section correlations (panel b)
- [necrosis_gradient_1142243F.csv](../results/wu2021_preliminary_metabolic_spatial/necrosis_gradient_1142243F.csv): spot-level distances and scores (panel c)
- [visium_morans_I.csv](../results/wu2021_preliminary_metabolic_spatial/visium_morans_I.csv): spatial autocorrelation per program and section
- [hypoxia_emt_disjoint_check.csv](../results/wu2021_preliminary_metabolic_spatial/hypoxia_emt_disjoint_check.csv): gene-set-overlap control
