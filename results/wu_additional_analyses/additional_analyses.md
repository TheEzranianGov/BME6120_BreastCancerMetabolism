# Additional analyses of the Wu et al. breast cancer atlas

**Dataset:** GEO GSE176078 processed count matrix and metadata
**Independent unit:** tumor/patient (`orig.ident`); n = 26
**Clinical subtypes:** ER+ n = 11, TNBC n = 10, HER2+ n = 5
**Code:** [run_additional_wu_analyses.py](../../scripts/run_additional_wu_analyses.py)
**Results directory:** [tables](tables/) and [figures](figures/)

## Scope and safeguards

These analyses extend the candidate-paper review with outputs that can be generated from the supplied GEO bundle. The tumor, not the cell, is used as the statistical unit. The supplied processed matrix does not include SCSubtype score columns or SCSubtype training pseudobulks, the spatial objects are only represented by separate intermediate files, and METABRIC survival data are not supplied. Those directions are therefore documented as future extensions rather than reimplemented here.

## Analysis 1: Tumor-level major-compartment composition

The paper's major compartment counts were recomputed per tumor and expressed as proportions of each tumor's cells. Nine proportions were tested across clinical subtypes with a Kruskal-Wallis test, followed by Mann-Whitney pairwise tests with Benjamini-Hochberg correction within compartment.

```python
for tumor, group in meta.groupby("orig.ident"):
    counts = group["celltype_major"].value_counts()
    for cell_type in major_names:
        records.append({
            "orig.ident": tumor,
            "subtype": group["subtype"].iloc[0],
            "cell_type": cell_type,
            "count": int(counts.get(cell_type, 0)),
            "proportion": counts.get(cell_type, 0) / len(group),
        })
```

![Major compartment composition by tumor](figures/major_composition_by_tumor.png)

The raw Kruskal-Wallis test for Myeloid proportion was the only nominally significant major-compartment result (`p = 0.0350`), but it was not significant after BH correction across nine compartments (`p_adj = 0.3154`). ER+ versus TNBC myeloid proportions were significantly different using pairwise BH correction (`p_adj = 0.0305`).

| Table | Result |
|---|---|
| [major_composition_subtype_tests.csv](tables/major_composition_subtype_tests.csv) | Kruskal-Wallis and BH-adjusted p-values |
| [major_composition_pairwise_tests.csv](tables/major_composition_pairwise_tests.csv) | Pairwise Mann-Whitney tests |
| [major_composition_by_tumor.csv](tables/major_composition_by_tumor.csv) | 26-tumor composition matrix |

## Analysis 2: Independent myeloid reclustering

All 9,675 myeloid cells were extracted directly from the sparse matrix, normalized, log-transformed, PCA-reduced, and clustered at Leiden resolutions 0.5 and 1.0. The 0.5-resolution analysis yielded 18 clusters. This independent reclustering is not a batch-corrected validation: it uses the supplied processed counts and should be compared with the author's labels and clusters.

```python
sc.pp.normalize_total(myeloid, target_sum=1e4)
sc.pp.log1p(myeloid)
sc.pp.highly_variable_genes(myeloid, n_top_genes=2000)
sc.tl.pca(myeloid, n_comps=30)
sc.pp.neighbors(myeloid, n_neighbors=15, n_pcs=20)
sc.tl.leiden(myeloid, resolution=0.5, key_added="leiden_r05")
sc.tl.leiden(myeloid, resolution=1.0, key_added="leiden_r10")
```

![Independent myeloid reclustering](figures/myeloid_independent_recluster.png)

The clusters vary substantially in clinical-subtype representation. Tumors are unevenly sampled, and cluster membership alone should not be interpreted as subtype-specific evidence without tumor-level prevalence testing.

| Output | Use |
|---|---|
| [myeloid_independent_clusters.csv](tables/myeloid_independent_clusters.csv) | Per-cell Leiden assignments and metadata |
| [myeloid_recluster_markers_r05.csv](tables/myeloid_recluster_markers_r05.csv) | Top marker-gene ranking for each cluster |

## Analysis 3: Tumor-level pseudo-bulk myeloid TNBC vs ER+ screen

Myeloid raw counts were summed per tumor, converted to log2(CPM + 1), and compared between TNBC and ER+ tumors using Welch t-tests followed by BH correction across genes. This is an exploratory tumor-level pseudo-bulk screen, not a final count-model differential-expression result.

```python
pseudo_rows = []
for tumor in tumor_ids:
    local_rows = np.flatnonzero(myeloid.obs["orig.ident"].values == tumor)
    pseudo_rows.append(
        np.asarray(myeloid_raw_counts[local_rows, :].sum(axis=0)).ravel()
    )
```

![Top 30 pseudo-bulk screen](figures/myeloid_pseudobulk_TNBC_vs_ER_top30.png)

No gene remained significant after BH correction in this exploratory test. Several nominal differences were observed, including AGR3 (TNBC lower than ER+, Welch `p = 0.0466`, BH `p = 0.7483`), but the result should not be reported as confirmed differential expression.

[Download the complete TNBC vs ER+ pseudo-bulk table](tables/myeloid_pseudobulk_TNBC_vs_ER.csv).

## Analysis 4: Published cancer-state labels vs clinical subtype

The dominant published `Cancer ... SC` label was identified in each tumor. Dominant label and clinical subtype showed substantial visual and numerical separation: LumA dominated ER+, Her2 was present only in HER2+/TNBC tumors, and basal/cycling states were concentrated in TNBC.

```python
counts = cancer.loc[cancer["orig.ident"] == tumor]["celltype_subset"].value_counts()
dominant = counts.index[0]
```

![Dominant cancer label vs clinical subtype](figures/dominant_cancer_label_heatmap.png)

The contingency table has sparse counts and a large chi-square statistic (`χ² = 33.125`, `p = 5.847e-05`, Cramer's V = 0.888). Sparse expected counts make this an association summary, not a definitive test. At the tumor level, only 21 tumors contain cancer epithelial cells in this metadata representation.

| Output | Use |
|---|---|
| [cancer_label_association.txt](tables/cancer_label_association.txt) | Test summary |
| [dominant_cancer_label_contingency.csv](tables/dominant_cancer_label_contingency.csv) | Tumor-level contingency table |
| [cancer_label_by_tumor.csv](tables/cancer_label_by_tumor.csv) | Dominant label and entropy by tumor |

## Analysis 5: Tumor-level TME state covariation

Seven published fine-grained immune and stromal states were summarized as tumor proportions. The matrix of Spearman correlations tests co-variation between tumor compositions.

```python
correlation = subset_tumor[selected_states].corr(method="spearman")
```

![Tumor-level TME state covariation](figures/tumor_level_state_covariation.png)

Notable relationships include:

- iCAF-like and myCAF-like CAF proportions: rho = 0.756
- LAG3+ T cells and cycling T cells: rho = 0.674
- LAG3+ T cells and IFIT1 T cells: rho = 0.807
- iCAF-like and myCAF-like CAF states negatively covary with LAG3+ and cycling T-cell states

These correlations are exploratory and have not been corrected across all tested state pairs.

[Download the complete Spearman correlation table](tables/tumor_level_state_spearman_correlations.csv).

## Reproducibility

Run:

```bash
python3 scripts/run_additional_wu_analyses.py
python3 scripts/render_wu_report.py
```

The matrix-dependent step uses a low-memory C++ filter because the complete MTX has 177,994,136 entries. The filter extracts the 9,675 myeloid cells before reclustering.
