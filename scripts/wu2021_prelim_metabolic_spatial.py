#!/usr/bin/env python
"""
Preliminary metabolic / spatial re-analysis of Wu et al. 2021 (Nat Genet 53:1334-1347,
doi:10.1038/s41588-021-00911-1) public data.

Consolidated, self-contained version of the code cells run interactively
(see docs/analysis_walkthrough.md for the cell-by-cell record with outputs).
The analysis logic matches those cells. The only changes are:
  * fixes for the two failed attempts (non-gzipped Visium '.gz' files; no parquet engine);
  * plain matplotlib replaces the platform's figure-style helpers.

Steps
  1. Download public data (skipped if already present): GEO GSE176078 scRNA-seq + bulk counts,
     Zenodo 4739739 Visium matrices/positions/annotations, MSigDB 2024.1 gene sets.
  2. Stream the 2.4 GB scRNA MatrixMarket file in chunks -> (a) pseudobulk sums per
     cell-state x patient for all genes, (b) per-cell sparse matrix for ~3,000 metabolic/marker genes.
  3. Pseudobulk metabolic-program scores per cell state (figure panel a).
  4. Within-patient, depth-adjusted correlations of metabolic programs with proliferation / EMT
     in cancer cells.
  5. Visium: depth-adjusted spot scores, Moran's I, coupling in cancer spots, necrosis gradient.
  6. Figure + CSV outputs.

Usage:  python scripts/wu2021_prelim_metabolic_spatial.py [--data data/paper5-wu2021/preliminary_metabolic_spatial] [--out results/wu2021_preliminary_metabolic_spatial] [--skip-download]
Memory: peaks at ~1.5 GB (chunked streaming); runtime ~5-10 min after downloads (~1 GB download).
"""
import argparse, gc, gzip, os, tarfile, time
import numpy as np
import pandas as pd
import requests
import scipy.io as sio
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------- 1. data
URLS = {
    "filtered_count_matrices.tar.gz": "https://zenodo.org/api/records/4739739/files/filtered_count_matrices.tar.gz/content",
    "spatial.tar.gz": "https://zenodo.org/api/records/4739739/files/spatial.tar.gz/content",
    "metadata.tar.gz": "https://zenodo.org/api/records/4739739/files/metadata.tar.gz/content",
    "bulk_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176078/suppl/GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz",
    "scrna.tar.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176078/suppl/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz",
}
MSIGDB = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/"
GMTS = {"hallmark": "h.all.v2024.1.Hs.symbols.gmt",
        "kegg": "c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt",
        "reactome": "c2.cp.reactome.v2024.1.Hs.symbols.gmt"}
SAMPLES = ["1142243F", "1160920F", "CID4290", "CID4465", "CID44971", "CID4535"]


def download(data):
    os.makedirs(data, exist_ok=True)
    for fn, u in URLS.items():
        p = os.path.join(data, fn)
        if os.path.exists(p):
            continue
        t = time.time()
        with requests.get(u, stream=True, timeout=120) as r:
            r.raise_for_status()
            with open(p, "wb") as f:
                for ch in r.iter_content(1 << 20):
                    f.write(ch)
        print(fn, round(os.path.getsize(p) / 1e6, 1), "MB", round(time.time() - t), "s")
    if not os.path.isdir(os.path.join(data, "visium", "metadata")):
        for fn in ["filtered_count_matrices.tar.gz", "spatial.tar.gz", "metadata.tar.gz"]:
            with tarfile.open(os.path.join(data, fn)) as t:
                t.extractall(os.path.join(data, "visium"))
    if not os.path.isdir(os.path.join(data, "scrna")):
        with tarfile.open(os.path.join(data, "scrna.tar.gz")) as t:
            t.extractall(os.path.join(data, "scrna"))
    for k, fn in GMTS.items():
        p = os.path.join(data, f"{k}.gmt")
        if not os.path.exists(p):
            r = requests.get(MSIGDB + fn, timeout=60)
            r.raise_for_status()
            open(p, "w").write(r.text)


def gmt(f):
    return {l.split("\t")[0]: l.strip().split("\t")[2:] for l in open(f)}


def opn(f):
    """The Zenodo Visium files are named *.gz but are NOT gzip-compressed: sniff the magic bytes."""
    with open(f, "rb") as h:
        mg = h.read(2)
    return gzip.open(f) if mg == b"\x1f\x8b" else open(f, "rb")


def rtsv(f):
    return pd.read_csv(opn(f), sep="\t", header=None)


# ----------------------------------------------------------------------------- gene sets
def build_programs(H, K):
    return {
        "Glycolysis (H)": H["HALLMARK_GLYCOLYSIS"], "OXPHOS (H)": H["HALLMARK_OXIDATIVE_PHOSPHORYLATION"],
        "Hypoxia (H)": H["HALLMARK_HYPOXIA"], "Fatty acid metab (H)": H["HALLMARK_FATTY_ACID_METABOLISM"],
        "Cholesterol homeostasis (H)": H["HALLMARK_CHOLESTEROL_HOMEOSTASIS"], "mTORC1 (H)": H["HALLMARK_MTORC1_SIGNALING"],
        "ROS pathway (H)": H["HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY"],
        "TCA cycle (K)": K["KEGG_CITRATE_CYCLE_TCA_CYCLE"], "Pentose phosphate (K)": K["KEGG_PENTOSE_PHOSPHATE_PATHWAY"],
        "Glutathione (K)": K["KEGG_GLUTATHIONE_METABOLISM"], "Arachidonic acid (K)": K["KEGG_ARACHIDONIC_ACID_METABOLISM"],
        "Sphingolipid (K)": K["KEGG_SPHINGOLIPID_METABOLISM"], "Glycerophospholipid (K)": K["KEGG_GLYCEROPHOSPHOLIPID_METABOLISM"],
        "FA degradation (K)": K["KEGG_FATTY_ACID_METABOLISM"] if "KEGG_FATTY_ACID_METABOLISM" in K else K["KEGG_FATTY_ACID_DEGRADATION"],
        "Steroid biosynth (K)": K["KEGG_STEROID_BIOSYNTHESIS"], "Tryptophan (K)": K["KEGG_TRYPTOPHAN_METABOLISM"],
        "Arginine/proline (K)": K["KEGG_ARGININE_AND_PROLINE_METABOLISM"], "PPAR signaling (K)": K["KEGG_PPAR_SIGNALING_PATHWAY"],
        "Lipid uptake/storage (cur)": "CD36 LPL FABP4 FABP5 PLIN2 APOE APOC1 LIPA MSR1".split(),
        "Cholesterol efflux (cur)": "ABCA1 ABCG1 NR1H3 APOE".split(),
        "Adenosine axis (cur)": "NT5E ENTPD1 ADORA2A ADORA2B".split(),
        "Lactate export (cur)": "LDHA SLC16A3 SLC16A1".split(),
        "Serine/1C (cur)": "PHGDH PSAT1 PSPH SHMT2 MTHFD2".split(),
    }


CURATED = ("CD36 FABP4 FABP5 LPL PLIN2 APOE APOC1 TREM2 LIPA MSR1 SCD FASN ACACA SREBF1 SREBF2 HMGCR LDLR ABCA1 ABCG1 "
           "SLC1A5 GLS SLC7A5 SLC7A11 GPX4 ACSL4 IDO1 ARG1 NT5E ENTPD1 ADORA2A ADORA2B SLC16A1 SLC16A3 LDHA LDHB HK2 PKM "
           "CPT1A PPARG PPARA HIF1A CA9 VEGFA BIRC5 CCNB1 CDC20 NUF2 CEP55 NDC80 MKI67 PTTG1 RRM2 TYMS UBE2C CD274 PDCD1LG2 "
           "TGFB1 EPCAM PTPRC ESR1 ERBB2 KRT5 VIM ACTA2 COL1A1 CXCL12 PDGFRA PDGFRB PECAM1 CD68 CD3E MS4A1 SLC2A1 SLC2A3 "
           "ACLY ACSS2 ALDH1A1 PHGDH PSAT1 PSPH SHMT2 MTHFD2 GLUL ASNS CHKA CHKB PLA2G7 PTGS2 PTGES ALOX5 ALOX5AP LTA4H "
           "HPGD SPP1 GPNMB CCL18").split()
PROLIF11 = "BIRC5 CCNB1 CDC20 NUF2 CEP55 NDC80 MKI67 PTTG1 RRM2 TYMS UBE2C".split()   # 11-gene score used in Wu 2021
IEG = set("FOS FOSB JUN JUNB JUND EGR1 EGR2 EGR3 ATF3 IER2 IER3 DUSP1 HSPA1A HSPA1B ZFP36 KLF6 NR4A1 PPP1R15A KLF4 CCN1 MYC".split())


# ----------------------------------------------------------------------------- 2. stream scRNA
def stream_scrna(data, H, K, chunksize=8_000_000):
    d = os.path.join(data, "scrna", "Wu_etal_2021_BRCA_scRNASeq") + os.sep
    sm = pd.read_csv(d + "metadata.csv", index_col=0)
    genes = pd.read_csv(d + "count_matrix_genes.tsv", header=None, sep="\t")
    bc = pd.read_csv(d + "count_matrix_barcodes.tsv", header=None, sep="\t")
    assert (bc[0].values == sm.index.values).all()
    gname = genes[0].values
    gidx = {g: i for i, g in enumerate(gname)}
    hall_met = [k for k in H if any(s in k for s in ["GLYCOLYSIS", "OXIDATIVE_PHOSPHORYLATION", "FATTY_ACID", "CHOLESTEROL", "HYPOXIA",
                "ADIPOGENESIS", "MTORC1", "PEROXISOME", "REACTIVE_OXYGEN", "EPITHELIAL_MESENCHYMAL", "E2F", "G2M",
                "INTERFERON_GAMMA", "INTERFERON_ALPHA", "ESTROGEN_RESPONSE_EARLY", "XENOBIOTIC", "HEME"])]
    kegg_met = [k for k in K if any(s in k for s in ["METABOLISM", "BIOSYNTHESIS", "GLYCOLYSIS", "CITRATE", "OXIDATIVE",
                "DEGRADATION", "PPAR", "PENTOSE"])]
    sel = set(CURATED)
    for k in hall_met: sel |= set(H[k])
    for k in kegg_met: sel |= set(K[k])
    sel = sorted(g for g in sel if g in gidx)
    print("selected genes", len(sel), "hall", len(hall_met), "kegg", len(kegg_met))
    selmask = np.full(len(gname), -1, np.int32)
    for j, g in enumerate(sel): selmask[gidx[g]] = j
    sm["grp"] = sm["celltype_subset"].astype(str) + "||" + sm["orig.ident"].astype(str)
    grp_codes, grp_names = pd.factorize(sm["grp"]); grp_codes = grp_codes.astype(np.int32)
    G = len(grp_names); print("groups", G)
    PB = np.zeros((len(gname), G), np.float64); lib = np.zeros(len(sm), np.float64)
    R_, C_, V_ = [], [], []
    t = time.time()
    reader = pd.read_csv(d + "count_matrix_sparse.mtx", sep=" ", skiprows=2, header=None, dtype=np.int32,
                         chunksize=chunksize, engine="c")
    for n, ch in enumerate(reader):
        gi = ch[0].values - 1; ci = ch[1].values - 1; v = ch[2].values
        lib += np.bincount(ci, weights=v, minlength=len(sm))
        key = gi.astype(np.int64) * G + grp_codes[ci]
        PB += np.bincount(key, weights=v, minlength=len(gname) * G).reshape(len(gname), G)
        s = selmask[gi]; k = s >= 0
        R_.append(ci[k]); C_.append(s[k].astype(np.int16)); V_.append(v[k].astype(np.int32))
        del ch, gi, ci, v, key; gc.collect()
        if n % 5 == 0: print("chunk", n, round(time.time() - t), "s", flush=True)
    X = sp.csr_matrix((np.concatenate(V_).astype(np.float32),
                       (np.concatenate(R_), np.concatenate(C_).astype(np.int32))), shape=(len(sm), len(sel)))
    print("cells x metabolic genes", X.shape, "nnz", X.nnz, "| lib==nCount_RNA:", np.allclose(lib, sm.nCount_RNA.values))
    np.savez_compressed(os.path.join(data, "pseudobulk.npz"), PB=PB.astype(np.float32), genes=gname, groups=np.array(grp_names))
    sp.save_npz(os.path.join(data, "cells_x_metgenes.npz"), X)
    pd.Series(sel).to_csv(os.path.join(data, "metgenes.csv"), index=False)
    return sm, gname, PB, list(grp_names), X, np.array(sel), lib


# ----------------------------------------------------------------------------- 3. pseudobulk programs
def pseudobulk_programs(sm, gname, PB, grp_names, progs, out):
    gn = pd.Series(grp_names).str.split(r"\|\|", expand=True); gn.columns = ["subset", "patient"]
    gn["n"] = sm.groupby("grp").size().reindex(grp_names).values
    keep = gn.n.values >= 20
    P = PB[:, keep]; meta = gn[keep].reset_index(drop=True)
    logcpm = np.log1p(P / P.sum(0, keepdims=True) * 1e6)
    expr_ok = logcpm.mean(1) > np.log1p(5)      # Hallmark/KEGG sets: genes with mean CPM > 5
    expr_lo = logcpm.mean(1) > np.log1p(1)      # curated sets: mean CPM > 1
    gi = {g: i for i, g in enumerate(gname)}
    Z = (logcpm - logcpm.mean(1, keepdims=True)) / (logcpm.std(1, keepdims=True) + 1e-9)
    S = {}
    for k, gs in progs.items():
        mask = expr_lo if "(cur)" in k else expr_ok
        idx = [gi[g] for g in gs if g in gi and mask[gi[g]]]
        S[k] = Z[idx].mean(0)
    S = pd.DataFrame(S); S["subset"] = meta.subset; S["patient"] = meta.patient
    npat = S.groupby("subset").size()
    hm = S.groupby("subset").mean(numeric_only=True)[npat >= 3]
    hm.round(3).to_csv(os.path.join(out, "metabolic_program_by_cellstate.csv"))
    print("groups used", keep.sum(), "| states", hm.shape[0])
    return hm


# ----------------------------------------------------------------------------- 4. cancer-cell correlations
def depth_resid(sc, pat, nc, nf):
    out = np.zeros_like(sc)
    for p in np.unique(pat):
        w = pat == p
        A = np.c_[np.ones(w.sum()), nc[w], nf[w]]
        c, *_ = np.linalg.lstsq(A, sc[w], rcond=None)
        out[w] = sc[w] - A @ c
    return out


def cancer_scores(sm, X, sel, lib, gene_sets, min_det=0.05):
    """Within-patient z-scored mean expression, residualised on log UMI and log genes detected."""
    sgi = {g: i for i, g in enumerate(sel)}
    canc = sm.celltype_major.eq("Cancer Epithelial").values
    Xn = X[canc].multiply(1e4 / lib[canc][:, None]).tocsr(); Xn.data = np.log1p(Xn.data)
    pat = sm["orig.ident"].values[canc]; sub = sm["subtype"].values[canc]
    nc = np.log(sm.nCount_RNA.values[canc]); nf = np.log(sm.nFeature_RNA.values[canc])
    scores = {}
    for k, gs in gene_sets.items():
        idx = [sgi[g] for g in gs if g in sgi]
        M = Xn[:, idx].toarray(); M = M[:, (M > 0).mean(0) >= min_det]
        if M.shape[1] < 3: continue
        s = np.zeros(M.shape[0])
        for p in np.unique(pat):
            w = pat == p; mm = M[w]; s[w] = ((mm - mm.mean(0)) / (mm.std(0) + 1e-6)).mean(1)
        scores[k] = depth_resid(s, pat, nc, nf)
    return pd.DataFrame(scores), pat, sub, nc


def cancer_correlations(sm, X, sel, lib, progs, H, out, min_cells=150):
    gsets = dict(progs)
    gsets["Proliferation (11g)"] = PROLIF11
    gsets["EMT (H)"] = H["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
    gsets["IFN-gamma (H)"] = H["HALLMARK_INTERFERON_GAMMA_RESPONSE"]
    gsets["Estrogen early (H)"] = H["HALLMARK_ESTROGEN_RESPONSE_EARLY"]
    res, pat, sub, nc = cancer_scores(sm, X, sel, lib, gsets)
    targets = ["Proliferation (11g)", "EMT (H)", "IFN-gamma (H)", "Estrogen early (H)"]
    rows = []
    for p in np.unique(pat):
        w = pat == p
        if w.sum() < min_cells: continue
        for k in res.columns:
            if k in targets: continue
            for t in targets:
                rows.append((p, sub[w][0], k, t, spearmanr(res[k].values[w], res[t].values[w]).correlation, w.sum()))
    cor = pd.DataFrame(rows, columns=["patient", "subtype", "program", "target", "rho", "n"])
    cor.to_csv(os.path.join(out, "cancer_within_patient_metabolic_correlations_depthadj.csv"), index=False)
    print("patients:", cor.patient.nunique())
    print(cor.groupby(["program", "target"]).rho.median().unstack().round(2))


# ----------------------------------------------------------------------------- 5. Visium
def morans_I(x, W):
    z = x - x.mean(); n = len(x)
    return n / W.sum() * (z @ (W @ z)) / (z @ z)


def visium(data, sp_progs, out, n_perm=99):
    allspots, moran = [], []
    for s in SAMPLES:
        base = os.path.join(data, "visium", "filtered_count_matrices", f"{s}_filtered_count_matrix") + os.sep
        M = sio.mmread(opn(base + "matrix.mtx.gz")).tocsc()
        feats = rtsv(base + "features.tsv.gz"); bcs = rtsv(base + "barcodes.tsv.gz")[0].values
        fg = feats[1].values if feats.shape[1] > 1 else feats[0].values
        lib_s = np.asarray(M.sum(0)).ravel(); nfeat = np.asarray((M > 0).sum(0)).ravel()
        Mn = M.multiply(1e4 / lib_s).tocsr(); Mn.data = np.log1p(Mn.data)
        pos = pd.read_csv(os.path.join(data, "visium", "spatial", f"{s}_spatial", "tissue_positions_list.csv"),
                          header=None, index_col=0).reindex(bcs)
        md = pd.read_csv(os.path.join(data, "visium", "metadata", f"{s}_metadata.csv"), index_col=0).reindex(bcs)
        fgi = {g: i for i, g in enumerate(fg)}
        df = pd.DataFrame(index=bcs); df["sample"] = s; df["subtype"] = md.subtype.values; df["path"] = md.Classification.values
        df["x"] = pos[5].values.astype(float); df["y"] = pos[4].values.astype(float); df["logUMI"] = np.log(lib_s)
        A = np.c_[np.ones(len(bcs)), np.log(lib_s), np.log(nfeat)]
        for k, gs in sp_progs.items():
            idx = [fgi[g] for g in gs if g in fgi]; G_ = Mn[idx].toarray().T
            G_ = G_[:, (G_ > 0).mean(0) >= 0.05]
            sc = ((G_ - G_.mean(0)) / (G_.std(0) + 1e-6)).mean(1)
            c, *_ = np.linalg.lstsq(A, sc, rcond=None); df[k] = sc - A @ c
        # epithelial-content covariate (log CP10K of EPCAM+KRT8+KRT18+KRT19)
        idx = [fgi[g] for g in ["EPCAM", "KRT8", "KRT18", "KRT19"] if g in fgi]
        df["epi"] = np.log1p(np.asarray(M.tocsr()[idx].sum(0)).ravel() / lib_s * 1e4)
        # 6-nearest-neighbour spatial weights; Moran's I with permutation p
        tree = cKDTree(df[["x", "y"]].values); _, nn = tree.query(df[["x", "y"]].values, k=7)
        W = sp.csr_matrix((np.ones(len(bcs) * 6), (np.repeat(np.arange(len(bcs)), 6), nn[:, 1:].ravel())),
                          shape=(len(bcs), len(bcs)))
        rng = np.random.default_rng(0)
        for k in sp_progs:
            x = df[k].values; I = morans_I(x, W)
            perm = np.array([morans_I(rng.permutation(x), W) for _ in range(n_perm)])
            moran.append((s, k, I, (1 + (perm >= I).sum()) / (n_perm + 1)))
        allspots.append(df); print(s, len(bcs), "spots", M.shape[0], "genes")
    spots = pd.concat(allspots)
    moran = pd.DataFrame(moran, columns=["sample", "program", "MoranI", "p_perm"])
    spots.to_csv(os.path.join(out, "visium_spot_program_scores.csv")); moran.to_csv(os.path.join(out, "visium_morans_I.csv"), index=False)
    print(moran.pivot(index="program", columns="sample", values="MoranI").round(2)); print("max p", moran.p_perm.max())
    # coupling in cancer-annotated spots, epithelial content regressed out
    cancer_mask = spots.path.fillna("").str.contains("cancer|DCIS", case=False)
    rows = []
    for s in SAMPLES:
        d = spots[(spots["sample"] == s) & cancer_mask]
        A = np.c_[np.ones(len(d)), d.epi.values]; R = {}
        for k in ["Hypoxia", "EMT", "Proliferation", "OXPHOS", "Glycolysis", "IFN-gamma"]:
            c, *_ = np.linalg.lstsq(A, d[k].values, rcond=None); R[k] = d[k].values - A @ c
        for a, b in [("Hypoxia", "EMT"), ("Hypoxia", "Proliferation"), ("OXPHOS", "EMT"), ("OXPHOS", "Proliferation"),
                     ("EMT", "Proliferation"), ("Glycolysis", "Proliferation")]:
            rows.append((s, d.subtype.iloc[0], len(d), f"{a} vs {b}", spearmanr(R[a], R[b]).correlation))
    sc = pd.DataFrame(rows, columns=["sample", "subtype", "n_spots", "pair", "rho"])
    sc.to_csv(os.path.join(out, "visium_program_coupling_cancer_spots.csv"), index=False)
    print(sc.pivot(index="pair", columns="sample", values="rho").round(2))
    # necrosis gradient (TNBC 1142243F)
    d = spots[spots["sample"] == "1142243F"]
    tree = cKDTree(d.loc[d.path.eq("Necrosis"), ["x", "y"]].values)
    sf = pd.read_json(os.path.join(data, "visium", "spatial", "1142243F_spatial", "scalefactors_json.json"), typ="series")
    um_per_px = 55 / sf["spot_diameter_fullres"]          # Visium spot = 55 um
    dd = d[d.path.eq("Invasive cancer + stroma + lymphocytes")].copy()
    dd["dist_um"] = tree.query(dd[["x", "y"]].values)[0] * um_per_px
    dd.to_csv(os.path.join(out, "necrosis_gradient_1142243F.csv"))
    print({k: round(spearmanr(dd.dist_um, dd[k]).correlation, 2) for k in ["Hypoxia", "Glycolysis", "OXPHOS", "Proliferation", "EMT"]})
    return sc, dd


# ----------------------------------------------------------------------------- 6. figure
STATES = [("Cancer LumA SC", "Cancer LumA"), ("Cancer LumB SC", "Cancer LumB"), ("Cancer Her2 SC", "Cancer HER2E"),
          ("Cancer Basal SC", "Cancer Basal"), ("Cancer Cycling", "Cancer cycling"), ("Luminal Progenitors", "Luminal progenitor"),
          ("Mature Luminal", "Mature luminal"), ("Myoepithelial", "Myoepithelial"), ("Myeloid_c1_LAM1_FABP5", "LAM1 (FABP5)"),
          ("Myeloid_c2_LAM2_APOE", "LAM2 (APOE)"), ("Myeloid_c9_Macrophage_2_CXCL10", "Mac CXCL10"), ("Myeloid_c10_Macrophage_1_EGR1", "Mac EGR1"),
          ("Myeloid_c5_Macrophage_3_SIGLEC1", "Mac SIGLEC1"), ("Myeloid_c12_Monocyte_1_IL1B", "Mono IL1B"), ("Myeloid_c0_DC_LAMP3", "DC LAMP3"),
          ("CAFs MSC iCAF-like s1", "iCAF s1"), ("CAFs MSC iCAF-like s2", "iCAF s2"), ("CAFs myCAF like s4", "myCAF s4"),
          ("CAFs myCAF like s5", "myCAF s5"), ("PVL Immature s1", "PVL immature s1"), ("PVL Differentiated s3", "PVL contractile s3"),
          ("Endothelial ACKR1", "Endo ACKR1"), ("Endothelial CXCL12", "Endo CXCL12"), ("Endothelial RGS5", "Endo RGS5"),
          ("T_cells_c8_CD8+_LAG3", "CD8 LAG3"), ("T_cells_c7_CD8+_IFNG", "CD8 IFNG"), ("T_cells_c2_CD4+_T-regs_FOXP3", "Treg FOXP3"),
          ("T_cells_c3_CD4+_Tfh_CXCL13", "Tfh CXCL13"), ("Plasmablasts", "Plasmablast")]
PROG_ROWS = [("Glycolysis (H)", "Glycolysis"), ("Hypoxia (H)", "Hypoxia"), ("OXPHOS (H)", "OXPHOS"), ("TCA cycle (K)", "TCA cycle"),
             ("Fatty acid metab (H)", "Fatty acid metabolism"), ("Cholesterol homeostasis (H)", "Cholesterol synthesis"),
             ("Lipid uptake/storage (cur)", "Lipid uptake/storage"), ("Cholesterol efflux (cur)", "Cholesterol efflux"),
             ("PPAR signaling (K)", "PPAR signalling"), ("Glutathione (K)", "Glutathione"), ("Serine/1C (cur)", "Serine/one-carbon"),
             ("Tryptophan (K)", "Tryptophan"), ("Arachidonic acid (K)", "Arachidonic acid"), ("Adenosine axis (cur)", "Adenosine (NT5E/ENTPD1)")]


def figure(hm, coup, dd, out):
    plt.rcParams.update({"font.size": 7, "axes.spines.top": False, "axes.spines.right": False})
    states = [(a, b) for a, b in STATES if a in hm.index]
    Hm = hm.loc[[a for a, _ in states], [a for a, _ in PROG_ROWS]].T.values
    fig = plt.figure(figsize=(7.2, 7.4))
    gsf = fig.add_gridspec(2, 2, height_ratios=[1.05, 1], hspace=0.55, wspace=0.32)
    ax = fig.add_subplot(gsf[0, :]); vm = min(np.nanmax(np.abs(Hm)), 1.5)
    im = ax.imshow(Hm, cmap="RdBu_r", vmin=-vm, vmax=vm, aspect="auto")
    ax.set_xticks(range(len(states))); ax.set_xticklabels([b for _, b in states], rotation=60, ha="right")
    ax.set_yticks(range(len(PROG_ROWS))); ax.set_yticklabels([b for _, b in PROG_ROWS])
    for xb in [7.5, 14.5, 23.5]: ax.axvline(xb, color="k", lw=0.6)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01); cb.set_label("Program score\n(mean gene z, pseudobulk)")
    ax.set_title("Metabolic programs partition cell states: lipid handling in LAMs, OXPHOS in cycling cancer cells", loc="left")
    ax.text(-0.12, 1.05, "a", transform=ax.transAxes, fontweight="bold", fontsize=9)
    ax2 = fig.add_subplot(gsf[1, 0])
    pair_order = ["Hypoxia vs EMT", "OXPHOS vs EMT", "Hypoxia vs Proliferation", "OXPHOS vs Proliferation"]
    cols = {"scRNA-seq (cells)": "#4C72B0", "Visium (cancer spots)": "#DD8452"}
    rng = np.random.default_rng(1)
    for i, pr in enumerate(pair_order):
        for j, (assay, c) in enumerate(cols.items()):
            v = coup[(coup.pair == pr) & (coup.assay == assay)].rho.values; xpos = i + (-0.18 if j == 0 else 0.18)
            ax2.scatter(xpos + rng.uniform(-0.07, 0.07, len(v)), v, s=10, color=c, alpha=0.8, lw=0,
                        marker="o" if j == 0 else "^", label=assay if i == 0 else None)
            ax2.hlines(np.median(v), xpos - 0.12, xpos + 0.12, color="k", lw=1.2)
    ax2.axhline(0, color="0.5", lw=0.6, ls="--")
    ax2.set_xticks(range(4)); ax2.set_xticklabels(["Hypoxia\nvs EMT", "OXPHOS\nvs EMT", "Hypoxia\nvs prolif.", "OXPHOS\nvs prolif."])
    ax2.set_ylabel("Spearman ρ (depth-adjusted)"); ax2.legend(frameon=False, loc="upper right", fontsize=6)
    ax2.set_title("Hypoxia couples to EMT, OXPHOS to proliferation,\nin dissociated cells and intact tissue", loc="left")
    ax2.text(-0.2, 1.08, "b", transform=ax2.transAxes, fontweight="bold", fontsize=9)
    ax3 = fig.add_subplot(gsf[1, 1])
    dd = dd.copy(); dd["bin"] = pd.cut(dd.dist_um, [0, 150, 300, 500, 800, 1200, 5000]); mids = [75, 225, 400, 650, 1000, 1500]
    pc = {"Hypoxia": "#C44E52", "Glycolysis": "#8172B3", "OXPHOS": "#55A868", "Proliferation": "#4C72B0"}
    ends = []
    for k, c in pc.items():
        g = dd.groupby("bin", observed=True)[k]; m = g.mean().values; se = (g.std() / np.sqrt(g.size())).values
        ax3.errorbar(mids, m, yerr=se, color=c, marker="o", ms=3, lw=1.2, capsize=0); ends.append([k, m[-1]])
    ends.sort(key=lambda e: e[1])
    for i in range(1, len(ends)):
        if ends[i][1] - ends[i - 1][1] < 0.011: ends[i][1] = ends[i - 1][1] + 0.011
    for k, y in ends: ax3.text(1580, y, k, color=pc[k], fontsize=6, va="center")
    ax3.axhline(0, color="0.5", lw=0.6, ls="--"); ax3.set_xlim(0, 1900)
    ax3.set_xlabel("Distance to nearest necrotic spot (µm)"); ax3.set_ylabel("Mean spot score (± s.e.)")
    ax3.set_title("Hypoxia and glycolysis decay away from\nnecrosis (TNBC 1142243F)", loc="left")
    ax3.text(-0.2, 1.08, "c", transform=ax3.transAxes, fontweight="bold", fontsize=9)
    fig.savefig(os.path.join(out, "prelim_metabolic_spatial.png"), dpi=300, bbox_inches="tight")


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/paper5-wu2021/preliminary_metabolic_spatial")
    ap.add_argument("--out", default="results/wu2021_preliminary_metabolic_spatial")
    ap.add_argument("--skip-download", action="store_true")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    if not a.skip_download: download(a.data)
    H = gmt(os.path.join(a.data, "hallmark.gmt")); K = gmt(os.path.join(a.data, "kegg.gmt"))
    progs = build_programs(H, K)
    sm, gname, PB, grp_names, X, sel, lib = stream_scrna(a.data, H, K)
    hm = pseudobulk_programs(sm, gname, PB, grp_names, progs, a.out); del PB; gc.collect()
    cancer_correlations(sm, X, sel, lib, progs, H, a.out)
    # disjoint gene sets for the coupling tests (shared hypoxia/EMT genes and immediate-early genes removed)
    emt = set(H["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]); hyp = set(H["HALLMARK_HYPOXIA"])
    sp_progs = {"Hypoxia": (hyp - emt) - IEG, "EMT": (emt - hyp) - IEG, "Proliferation": set(PROLIF11),
                "OXPHOS": set(H["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]), "Glycolysis": set(H["HALLMARK_GLYCOLYSIS"]) - emt - IEG,
                "Lipid uptake/storage": set(progs["Lipid uptake/storage (cur)"]),
                "Cholesterol homeostasis": set(H["HALLMARK_CHOLESTEROL_HOMEOSTASIS"]),
                "Fatty acid metab": set(H["HALLMARK_FATTY_ACID_METABOLISM"]), "IFN-gamma": set(H["HALLMARK_INTERFERON_GAMMA_RESPONSE"]),
                "Serine/1C": set(progs["Serine/1C (cur)"])}
    scs, pat, _, _ = cancer_scores(sm, X, sel, lib, {k: sp_progs[k] for k in ["Hypoxia", "EMT", "Proliferation", "OXPHOS"]})
    pairs = [("Hypoxia", "EMT"), ("OXPHOS", "EMT"), ("Hypoxia", "Proliferation"), ("OXPHOS", "Proliferation")]
    rows = []
    for p in np.unique(pat):
        w = pat == p
        if w.sum() < 150: continue
        for x, y in pairs: rows.append(("scRNA-seq (cells)", p, f"{x} vs {y}", spearmanr(scs[x].values[w], scs[y].values[w]).correlation))
    vsc, dd = visium(a.data, sp_progs, a.out)
    for _, r in vsc.iterrows():
        if tuple(r.pair.split(" vs ")) in pairs: rows.append(("Visium (cancer spots)", r["sample"], r.pair, r.rho))
    coup = pd.DataFrame(rows, columns=["assay", "unit", "pair", "rho"])
    coup.to_csv(os.path.join(a.out, "coupling_scRNA_vs_visium.csv"), index=False)
    print(coup.groupby(["pair", "assay"]).rho.agg(["median", "count", lambda x: (x > 0).sum()]).round(2))
    figure(hm, coup, dd, a.out)
    print("done ->", a.out)


if __name__ == "__main__":
    main()
