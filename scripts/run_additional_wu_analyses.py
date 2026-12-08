from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import chi2_contingency, kruskal, mannwhitneyu, spearmanr, ttest_ind
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

import anndata as ad
import scanpy as sc
from sklearn.metrics import confusion_matrix
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/paper5-wu2021/GEO/Wu_etal_2021_BRCA_scRNASeq"
OUT = ROOT / "results/wu_additional_analyses"
FIGURES = OUT / "figures"
TABLES = OUT / "tables"
OUT.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)
TABLES.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="whitegrid", context="notebook")


def pairwise_bh(df, outcome, groups):
    records = []
    pairs = []
    for i, left in enumerate(groups):
        for right in groups[i + 1:]:
            left_values = df.loc[df["subtype"] == left, outcome].dropna()
            right_values = df.loc[df["subtype"] == right, outcome].dropna()
            result = mannwhitneyu(left_values, right_values, alternative="two-sided")
            pairs.append((left, right, result.pvalue))
    if pairs:
        adj = multipletests([p for _, _, p in pairs], method="fdr_bh")[1]
        records = [
            {"group_1": left, "group_2": right, "p_value": p, "p_adj_bh": q}
            for (left, right, p), q in zip(pairs, adj)
        ]
    return pd.DataFrame(records)


def save_stacked_proportion(df, value_col, title, filename):
    plot_df = df.pivot(index="orig.ident", columns=value_col, values="proportion").fillna(0)
    subtypes = df.drop_duplicates("orig.ident").set_index("orig.ident")["subtype"]
    plot_df = plot_df.join(subtypes)
    plot_df = plot_df.sort_values(["subtype"], kind="stable")
    subtype_order = ["ER+", "HER2+", "TNBC"]
    plot_df = pd.concat([
        plot_df.loc[plot_df["subtype"] == subtype]
        for subtype in subtype_order
        if (plot_df["subtype"] == subtype).any()
    ])
    sample_order = plot_df.index
    plot_df = plot_df.drop(columns="subtype")
    ax = plot_df.loc[sample_order].plot(
        kind="bar", stacked=True, figsize=(13, 6),
        width=0.85, cmap="tab20"
    )
    ax.set_title(title)
    ax.set_xlabel("Tumor (ordered by clinical subtype)")
    ax.set_ylabel("Cell proportion")
    ax.legend(title=value_col, bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.xticks(rotation=60, ha="right")
    plt.tight_layout()
    plt.savefig(FIGURES / filename, dpi=200, bbox_inches="tight")
    plt.close()


def main():
    meta = pd.read_csv(DATA / "metadata.csv", index_col=0)
    meta.index.name = "barcode"
    print(f"Loaded metadata: {meta.shape}")

    # 1. Tumor-level major-compartment composition.
    major_records = []
    major_names = sorted(meta["celltype_major"].dropna().unique())
    for tumor, group in meta.groupby("orig.ident"):
        counts = group["celltype_major"].value_counts()
        subtype = group["subtype"].iloc[0]
        for cell_type in major_names:
            major_records.append({
                "orig.ident": tumor,
                "subtype": subtype,
                "cell_type": cell_type,
                "count": int(counts.get(cell_type, 0)),
                "proportion": counts.get(cell_type, 0) / len(group),
            })
    major_tumor = pd.DataFrame(major_records)
    major_tumor.to_csv(TABLES / "major_composition_by_tumor.csv", index=False)
    save_stacked_proportion(
        major_tumor, "cell_type",
        "Major cell-type composition across 26 tumors",
        "major_composition_by_tumor.png",
    )

    major_tests = []
    for cell_type in major_names:
        values = major_tumor.loc[major_tumor["cell_type"] == cell_type]
        by_subtype = [g["proportion"].values for _, g in values.groupby("subtype")]
        result = kruskal(*by_subtype)
        major_tests.append({
            "cell_type": cell_type,
            "kruskal_wallis_p": result.pvalue,
        })
    major_test_df = pd.DataFrame(major_tests)
    major_test_df["p_adj_bh"] = multipletests(
        major_test_df["kruskal_wallis_p"], method="fdr_bh"
    )[1]
    pairwise_frames = []
    for cell_type in major_names:
        values = major_tumor.loc[major_tumor["cell_type"] == cell_type].copy()
        pairwise = pairwise_bh(values, "proportion", ["ER+", "HER2+", "TNBC"])
        pairwise.insert(0, "cell_type", cell_type)
        pairwise_frames.append(pairwise)
    major_test_df.to_csv(TABLES / "major_composition_subtype_tests.csv", index=False)
    pd.concat(pairwise_frames, ignore_index=True).to_csv(
        TABLES / "major_composition_pairwise_tests.csv", index=False
    )

    # 2. Pre-existing cancer SC labels versus clinical subtype.
    cancer = meta.loc[meta["celltype_major"] == "Cancer Epithelial"].copy()
    cancer_labels = [
        label for label in sorted(cancer["celltype_subset"].unique())
        if label.startswith("Cancer ")
    ]
    cancer_records = []
    cancer_tumors = sorted(cancer["orig.ident"].unique())
    for tumor in cancer_tumors:
        group = cancer.loc[cancer["orig.ident"] == tumor]
        counts = group["celltype_subset"].value_counts()
        dominant = counts.index[0]
        cancer_records.append({
            "orig.ident": tumor,
            "clinical_subtype": group["subtype"].iloc[0],
            "dominant_cancer_label": dominant,
            "cancer_label_entropy": (
                -sum((v / len(group)) * np.log(v / len(group))
                     for v in counts.values if v)
            ),
        })
    cancer_summary = pd.DataFrame(cancer_records)
    cancer_summary.to_csv(TABLES / "cancer_label_by_tumor.csv", index=False)

    cont = pd.crosstab(
        cancer_summary["dominant_cancer_label"],
        cancer_summary["clinical_subtype"],
    )
    cont.to_csv(TABLES / "dominant_cancer_label_contingency.csv")
    chi = chi2_contingency(cont)
    n = cont.to_numpy().sum()
    cramers_v = np.sqrt(
        chi[0] / (n * min(cont.shape[0] - 1, cont.shape[1] - 1))
    ) if n else np.nan
    with open(TABLES / "cancer_label_association.txt", "w") as handle:
        handle.write(f"Chi-square statistic: {chi[0]:.4f}\n")
        handle.write(f"p-value: {chi[1]:.4g}\n")
        handle.write(f"Cramer's V: {cramers_v:.4f}\n")

    fig, ax = plt.subplots(figsize=(12, 5))
    sns.heatmap(cont, annot=True, fmt="d", cmap="Blues", ax=ax)
    ax.set_title("Dominant published cancer label vs clinical subtype")
    ax.set_xlabel("Clinical subtype")
    ax.set_ylabel("Dominant cancer epithelial label")
    plt.tight_layout()
    plt.savefig(FIGURES / "dominant_cancer_label_heatmap.png", dpi=200)
    plt.close()

    # 3. Independent myeloid reclustering.
    print("Filtering the sparse count matrix to myeloid cells...")
    genes = pd.read_csv(
        DATA / "count_matrix_genes.tsv", sep="\t", header=None
    ).iloc[:, 0].astype(str).tolist()
    barcodes = pd.read_csv(
        DATA / "count_matrix_barcodes.tsv", sep="\t", header=None
    ).iloc[:, 0].astype(str).tolist()
    myeloid_barcodes = set(meta.index[meta["celltype_major"].eq("Myeloid")])
    selected_barcodes = [b for b in barcodes if b in myeloid_barcodes]
    selected_columns = [i for i, b in enumerate(barcodes) if b in myeloid_barcodes]
    if len(selected_columns) != 9675:
        raise RuntimeError(f"Expected 9675 myeloid cells, found {len(selected_columns)}")
    myeloid_obs = meta.loc[selected_barcodes].copy()

    column_file = TABLES / "myeloid_original_column_indices.txt"
    column_file.write_text("\n".join(str(i) for i in selected_columns))
    binary_prefix = TABLES / "myeloid_filtered"
    executable = ROOT / "scripts/filter_mtx_by_columns"
    if not executable.exists():
        subprocess.run(["g++", "-O3", "-std=c++17",
                        str(ROOT / "scripts/filter_mtx_by_columns.cpp"),
                        "-o", str(executable)], check=True)
    if not (TABLES / "myeloid_filtered_meta.txt").exists():
        subprocess.run([str(executable), str(column_file),
                        str(DATA / "count_matrix_sparse.mtx"),
                        str(binary_prefix)], check=True)

    meta_values = (TABLES / "myeloid_filtered_meta.txt").read_text().split()
    gene_count = int(meta_values[0])
    cell_count = int(meta_values[1])
    nnz = int(meta_values[2])
    rows = np.fromfile(str(binary_prefix) + "_rows.bin", dtype=np.int32, count=nnz)
    cols = np.fromfile(str(binary_prefix) + "_cols.bin", dtype=np.int32, count=nnz)
    vals = np.fromfile(str(binary_prefix) + "_vals.bin", dtype=np.float32, count=nnz)
    genes_by_cells = sp.coo_matrix(
        (vals, (rows, cols)), shape=(gene_count, cell_count)
    ).tocsr()
    matrix = genes_by_cells.transpose().tocsr()
    myeloid = ad.AnnData(
        X=matrix,
        obs=myeloid_obs,
        var=pd.DataFrame(index=genes),
    )
    myeloid_raw_counts = matrix
    myeloid.var_names_make_unique()
    sc.pp.filter_genes(myeloid, min_cells=20)
    sc.pp.normalize_total(myeloid, target_sum=1e4)
    sc.pp.log1p(myeloid)
    sc.pp.highly_variable_genes(myeloid, n_top_genes=2000, flavor="seurat")
    sc.pp.scale(myeloid, max_value=10)
    sc.tl.pca(myeloid, n_comps=30, use_highly_variable=True)
    sc.pp.neighbors(myeloid, n_neighbors=15, n_pcs=20)
    sc.tl.umap(myeloid)
    sc.tl.leiden(myeloid, resolution=0.5, key_added="leiden_r05", flavor="igraph")
    sc.tl.leiden(myeloid, resolution=1.0, key_added="leiden_r10", flavor="igraph")

    sc.settings.figdir = str(FIGURES)
    sc.settings.autosave = True
    sc.set_figure_params(dpi=100, figsize=(8, 6))
    sc.pl.umap(
        myeloid, color=["leiden_r05", "subtype", "orig.ident"],
        wspace=0.35, ncols=3, legend_loc="right margin",
        show=False, save="_myeloid_independent_recluster.png",
    )
    generated = OUT / "umap_myeloid_independent_recluster.png"
    if (OUT / "umap_myeloid_independent_recluster.png").exists():
        generated.unlink()
    # scanpy writes the following under results/wu_additional_analyses/
    for candidate in [
        OUT / "figures/umap_myeloid_independent_recluster.png",
        OUT / "umap_myeloid_independent_recluster.png",
    ]:
        if candidate.exists():
            candidate.replace(FIGURES / "myeloid_independent_recluster.png")

    myeloid.obs.to_csv(TABLES / "myeloid_independent_clusters.csv")
    sc.tl.rank_genes_groups(
        myeloid, groupby="leiden_r05", method="t-test",
        use_raw=False, n_genes=30,
    )
    markers = sc.get.rank_genes_groups_df(myeloid, group=None)
    markers.to_csv(TABLES / "myeloid_recluster_markers_r05.csv", index=False)

    # 4. Pseudo-bulk myeloid screen: TNBC versus ER+.
    pseudo_subtype = myeloid.obs.drop_duplicates("orig.ident").set_index("orig.ident")["subtype"]
    pseudo_rows = []
    tumor_ids = sorted(myeloid.obs["orig.ident"].unique())
    for tumor in tumor_ids:
        local_rows = np.flatnonzero(myeloid.obs["orig.ident"].values == tumor)
        pseudo_rows.append(np.asarray(myeloid_raw_counts[local_rows, :].sum(axis=0)).ravel())
    pseudo_counts = pd.DataFrame(pseudo_rows, index=tumor_ids, columns=genes)
    lib_sizes = pseudo_counts.sum(axis=1)
    cpm = pseudo_counts.div(lib_sizes, axis=0) * 1e6
    logcpm = np.log2(cpm + 1)

    comparison = logcpm.loc[
        pseudo_subtype.index[pseudo_subtype.isin(["TNBC", "ER+"])]
    ].copy()
    comparison_subtype = pseudo_subtype.loc[comparison.index]
    de_rows = []
    for gene in comparison.columns:
        er = comparison.loc[comparison_subtype == "ER+", gene]
        tn = comparison.loc[comparison_subtype == "TNBC", gene]
        test = ttest_ind(tn, er, equal_var=False)
        de_rows.append({
            "gene": gene,
            "TNBC_mean_log2CPM": tn.mean(),
            "ER_mean_log2CPM": er.mean(),
            "difference_TNBC_minus_ER": tn.mean() - er.mean(),
            "welch_p": test.pvalue,
        })
    de = pd.DataFrame(de_rows).dropna(subset=["welch_p"])
    de["p_adj_bh"] = multipletests(de["welch_p"], method="fdr_bh")[1]
    de = de.sort_values("p_adj_bh")
    de.to_csv(TABLES / "myeloid_pseudobulk_TNBC_vs_ER.csv", index=False)

    top = de.head(30).copy().sort_values("difference_TNBC_minus_ER")
    fig, ax = plt.subplots(figsize=(8, 10))
    colors = np.where(top["difference_TNBC_minus_ER"] >= 0, "#C44E52", "#4C72B0")
    ax.barh(top["gene"], top["difference_TNBC_minus_ER"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Pseudo-bulk mean difference (log2 CPM)")
    ax.set_title("Top 30 myeloid pseudo-bulk screen: TNBC - ER+")
    plt.tight_layout()
    plt.savefig(FIGURES / "myeloid_pseudobulk_TNBC_vs_ER_top30.png", dpi=200)
    plt.close()

    # 5. Tumor-level TME covariation for selected immune and stromal states.
    subset_tumor = meta.groupby("orig.ident").apply(
        lambda g: g["celltype_subset"].value_counts(normalize=True),
        include_groups=False,
    ).unstack(fill_value=0)
    selected = [
        label for label in [
            "Myeloid_c1_LAM1_FABP5",
            "Myeloid_c2_LAM2_APOE",
            "T_cells_c8_CD8+_LAG3",
            "T_cells_c11_MKI67",
            "T_cells_c6_IFIT1",
            "CAFs MSC iCAF-like s1",
            "CAFs myCAF like s5",
        ]
        if label in subset_tumor.columns
    ]
    cov = subset_tumor[selected]
    corr = cov.corr(method="spearman")
    corr.to_csv(TABLES / "tumor_level_state_spearman_correlations.csv")
    fig, ax = plt.subplots(figsize=(9, 7))
    sns.heatmap(corr, annot=True, fmt=".2f", cmap="coolwarm",
                vmin=-1, vmax=1, center=0, ax=ax)
    ax.set_title("Tumor-level state co-variation (Spearman rho)")
    plt.tight_layout()
    plt.savefig(FIGURES / "tumor_level_state_covariation.png", dpi=200)
    plt.close()

    print(f"Finished. Outputs in {OUT}")


if __name__ == "__main__":
    main()
