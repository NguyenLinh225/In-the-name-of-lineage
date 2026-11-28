"""Loaders for the public single-cell datasets. Each returns an AnnData of raw counts
with obs['donor'] and a short description. File locations follow data/README.md."""
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.io as sio
import scipy.sparse as sp

D = "data"


def _mtx(donor, mtx, genes, bcs, prefix=None, sym_col=1):
    X = sio.mmread(mtx).tocsr().T.tocsr()
    g = pd.read_csv(genes, sep="\t", header=None)
    b = pd.read_csv(bcs, sep="\t", header=None)[0]
    a = ad.AnnData(X.astype(np.float32))
    a.var_names = g[sym_col].values
    a.var_names_make_unique()
    a.obs_names = [f"{prefix}_{x}" for x in b] if prefix else b.values
    a.obs["donor"] = donor
    return a


def dental_pulp():      # GSE164157, fresh healthy pulp, 10x; Pulp1 omitted (download failed in our run)
    return ad.concat([_mtx(f"Pulp{i}", f"{D}/GSE164157/Pulp{i}_matrix.mtx.gz", f"{D}/GSE164157/Pulp{i}_genes.tsv.gz",
                           f"{D}/GSE164157/Pulp{i}_barcodes.tsv.gz", prefix=f"Pulp{i}") for i in [2, 3, 4, 5]], join="inner")


def orbital():          # GSE174139, cultured orbital fibroblasts day 0, 10x
    O = sc.read_10x_h5(f"{D}/GSE174139/PR0_raw_feature_bc_matrix.h5")
    O.var_names_make_unique()
    O = O[np.asarray(O.X.sum(1)).ravel() > 1000].copy()
    O.obs["donor"] = "orbital"
    return O


def facial():           # GSE267777 control facial fat SVF, 3 donors
    return ad.concat([_mtx(s, f"{D}/GSE267777/{s}/matrix.mtx", f"{D}/GSE267777/{s}/genes.tsv",
                           f"{D}/GSE267777/{s}/barcodes.tsv", prefix=s) for s in ["SYC1", "WYZ", "ZCZF3"]], join="inner")


def icell8(depot):      # GSE209618 cultured ADSC, ICELL8; depot 'ABD' or 'GF'
    chips = {"ABD": ["EIF1_EIF2_chip1", "EIF1_EIF2_chip2"], "GF": ["EIF3_EIF4_chip3", "EIF3_EIF4_chip4"]}[depot]
    mats = []
    for chip in chips:
        m = pd.read_csv(f"{D}/GSE209618/{chip}_count_matrix.txt.gz", sep="\t", index_col=0).groupby(level=0).sum()
        w = pd.read_csv(f"{D}/GSE209618/{chip}_well_list.txt.gz", sep="\t")
        w["bc"] = w.Barcode.astype(str).str.replace("+", "", regex=False)
        w = w.drop_duplicates("bc").set_index("bc")
        a = ad.AnnData(sp.csr_matrix(m.T.values.astype(np.float32)))
        a.obs_names = [f"{chip}_{b}" for b in m.columns]
        a.var_names = m.index
        a.obs["donor"] = [str(w.Sample.get(b, "NA"))[:2] for b in m.columns]
        mats.append(a)
    return ad.concat(mats, join="inner")


def svf(tissue):        # GSE129363 fresh SVF; tissue 'SAT' (subcutaneous) or 'VAT' (omental)
    p = f"{D}/GSE129363/GSE129363_Discovery_Cohort"
    Vm = sio.mmread(f"{p}_matrix.mtx.gz").tocsr()
    vg = pd.read_csv(f"{p}_genes.tsv.gz", sep="\t", header=None)
    vb = pd.read_csv(f"{p}_barcodes.tsv.gz", sep="\t", header=None)[0]
    va = pd.read_csv(f"{p}_CellAnnotation.txt.gz", sep="\t").drop_duplicates("CellID").set_index("CellID")
    keep = np.where(vb.isin(va.index[va.Tissue == tissue]).values)[0]
    A = ad.AnnData(Vm[:, keep].T.tocsr().astype(np.float32))
    A.var_names = vg[1].values
    A.var_names_make_unique()
    A.obs_names = vb.values[keep]
    A.obs["donor"] = va.loc[A.obs_names, "SampleName"].astype(str).str.extract(r"(\d+)")[0].values
    return A


def bone_marrow_msc():  # GSE200161 cultured BM-MSC, 10x; BM2 omitted (download failed in our run)
    fl = []
    for s in ["BM1", "BM3"]:
        m = pd.read_csv(f"{D}/GSE200161/{s}_gene_counts.csv.gz", index_col=0)
        m = m[~m.index.duplicated()]
        a = ad.AnnData(sp.csr_matrix(m.values.T.astype(np.float32)))
        a.var_names = m.index.values
        a.obs_names = m.columns.values
        a.obs["donor"] = s
        fl.append(a)
    return ad.concat(fl, join="inner")


def annulus_fibrosus():  # GSE229711 healthy annulus fibrosus, donor SP22_001
    return _mtx("AF_SP22_001", f"{D}/GSE229711/AF_SP22_001_matrix.mtx.gz", f"{D}/GSE229711/AF_SP22_001_features.tsv.gz",
                f"{D}/GSE229711/AF_SP22_001_barcodes.tsv.gz")


def ssc_skin(group=None):  # GSE299141 skin, 10x; group 'SSc' (p*), 'HC' (hc*) or None (both)
    import glob, os
    fl = []
    for m in sorted(glob.glob(f"{D}/GSE299141/*_skin_matrix.mtx.gz")):
        s = os.path.basename(m).replace("_skin_matrix.mtx.gz", "")
        g = "HC" if s.startswith("hc") else "SSc"
        if group and g != group:
            continue
        a = _mtx(s, m, m.replace("_matrix.mtx.gz", "_features.tsv.gz"), m.replace("_matrix.mtx.gz", "_barcodes.tsv.gz"), prefix=s)
        a.obs["condition"] = g
        fl.append(a)
    return ad.concat(fl, join="inner")


# key: (loader, title, subtitle, min_genes, mesenchymal-cell rule)
#   rule 'auto'  -> io_.auto_mesenchymal_clusters (DCN/LUM+, PECAM1/PTPRC/MSLN-)
#   rule 'all'   -> cultured stromal datasets, every QC-passing cell is scored
#   list of str  -> explicit Leiden cluster IDs (cluster numbering depends on the run; inspect cluster_detection first)
DATASETS = {
    "dental_pulp":       (dental_pulp, "Dental pulp mesenchyme", "GSE164157 · fresh · 4 donors", 500, "auto"),
    "orbital":           (orbital, "Orbital fibroblasts", "GSE174139 · cultured · 1 donor", 500, "all"),
    "facial":            (facial, "Facial fat SVF", "GSE267777 · fresh · 3 donors", 500, "auto"),
    "subcut_abd_icell8": (lambda: icell8("ABD"), "Subcut. abdominal ADSC", "GSE209618 · cultured · 8 donors", 800, "all"),
    "subcut_gf_icell8":  (lambda: icell8("GF"), "Subcut. gluteofemoral ADSC", "GSE209618 · cultured · 8 donors", 800, "all"),
    "sat_svf":           (lambda: svf("SAT"), "Subcut. abdominal SVF", "GSE129363 · fresh · 13 donors", 300, "auto"),
    "vat_svf":           (lambda: svf("VAT"), "Visceral omental SVF", "GSE129363 · fresh · 12 donors", 300, "auto"),
    "bm_msc_cultured":   (bone_marrow_msc, "Bone marrow MSC", "GSE200161 · cultured · 2 donors", 500, "all"),
    "annulus_fibrosus":  (annulus_fibrosus, "Annulus fibrosus (disc)", "GSE229711 · fresh · 1 donor", 500, "auto"),
}
# fibrosis datasets (kept separate so the 9-dataset comparison is unchanged)
# SSc and healthy skin are embedded and scored together so both share one UMAP;
# condition is recovered from the donor name (p* = SSc, hc* = healthy).
FIBROSIS = {
    "skin_ssc_hc": (lambda: ssc_skin(None), "Skin: systemic sclerosis vs healthy", "GSE299141 · fresh · 5 SSc + 4 healthy", 500, "auto"),
}
