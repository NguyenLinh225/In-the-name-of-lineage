"""
imsc_origin: project single-cell RNA-seq of adult tissues onto a reference of
lineage-defined iPSC-derived MSCs (cNCC, tNCC, SM, LPM, Limb).

Core idea
---------
1. Reference: bulk RNA-seq of the five iMSC lines (GSE310465), log2(CPM+1).
2. Lineage-memory genes: genes specific to one origin group at BOTH the expanded
   progenitor stage and the iMSC stage (HOX genes removed).
3. Each query cell is pooled with its nearest neighbours until ~4,800 genes are
   detected (depth matching), then compared with every iMSC line by (weighted)
   Spearman rank correlation over the marker genes.
4. A cell is assigned to the best origin group if it beats the runner-up by
   >= 0.05; it is then coloured by its single best-matching line.
5. Robustness: cells are re-scored without 4 adipogenesis-linked markers and
   kept only if both runs agree.
"""
import gc
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import rankdata
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")

LINES = ["cNCC", "tNCC", "SM", "LPM", "Limb"]
GROUP = {"cNCC": "Neural crest", "tNCC": "Neural crest", "SM": "Paraxial mesoderm",
         "LPM": "Lateral plate (LPM+Limb)", "Limb": "Lateral plate (LPM+Limb)"}
CLASSES = ["Neural crest", "Paraxial mesoderm", "Lateral plate (LPM+Limb)"]
ADIPO_LINKED = ["EBF1", "MEDAG", "CYGB", "SORBS3"]
TARGET_GENES = 4836          # median genes/cell of the reference at 30k counts

# GSE310465 column names for each iMSC line (2 replicates each)
IMSC_COLS = {
    "cNCC": "Cranial_neural_crest-derived_mesenchymal_stem_cells",
    "tNCC": "Trunk_neural_crest-derived_mesenchymal_stem_cells",
    "SM": "Somite-derived_mesenchymal_stem_cells",
    "LPM": "Lateral_plate_mesoderm-derived_mesenchymal_stem_cells",
    "Limb": "Limb_mesenchyme-derived_mesenchymal_stem_cells",
}
# Expanded-progenitor stage columns (used only for marker selection)
EXPANDED_COLS = {
    "cNCC": ["Expand_cranial_neural_crest_cells_1", "Expand_cranial_neural_crest_cells_2"],
    "tNCC": ["Expand_trunk_neural_crest_cells_1", "Expand_trunk_neural_crest_cells_2"],
    "SM": ["Expanded_somite_cells_1", "Expanded_somite_cells_1.1"],
    "LPM": ["Expanded_lateral_plate_mesoderm_cells_1", "Expanded_lateral_plate_mesoderm_cells_2"],
    "Limb": ["Expanded_limb_mesenchymal_cells_1", "Expanded_limb_mesenchymal_cells_2"],
}

# 28 user-curated lineage genes up-weighted in the weighted scorer
WEIGHTED_PANEL = {
    "cranial": ["DLX1", "DLX2"],
    "dental": ["MSX1", "BARX1", "LHX8"],
    "lateral plate": ["HAND2", "WT1", "GATA6", "IL33", "FOXF1"],
    "limb": ["SHOX2", "OGN", "ASPN", "PRRX2", "CRLF1"],
    "HOX axial": ["HOXA3", "HOXA5", "HOXB6", "HOXA10", "HOXC10"],
    "paraxial": ["SIX1", "EYA1", "MEOX2"],
    "dermomyotome": ["EYA2", "EN1", "DMRT2", "PAX3"],
}
WEIGHTED_PANEL_GENES = [g for v in WEIGHTED_PANEL.values() for g in v]


# --------------------------------------------------------------------------- reference
def load_reference(counts_path):
    """Return (log2CPM matrix of all GSE310465 samples, per-line iMSC centroid)."""
    pub = pd.read_csv(counts_path, sep="\t", index_col=0)
    L = np.log2(pub / pub.sum() * 1e6 + 1)
    L = L[~L.index.duplicated()]
    cent = pd.DataFrame({l: L[[f"{v}_1", f"{v}_2"]].mean(axis=1) for l, v in IMSC_COLS.items()})
    return L, cent


def select_lineage_markers(L, min_gap=1.0, min_expr=2.0, drop_hox=True):
    """Genes higher in every member line than in every non-member line by >= min_gap
    (log2) at BOTH the expanded and iMSC stage, and >= min_expr in the member iMSCs."""
    groups = {"Neural crest": ["cNCC", "tNCC"], "Paraxial mesoderm": ["SM"],
              "Lateral plate mesoderm": ["LPM", "Limb"]}
    stage_cols = {"exp": EXPANDED_COLS,
                  "msc": {l: [f"{v}_1", f"{v}_2"] for l, v in IMSC_COLS.items()}}
    mean = {s: pd.DataFrame({l: L[c[l]].mean(axis=1) for l in LINES}) for s, c in stage_cols.items()}
    rows = []
    for gname, mem in groups.items():
        oth = [o for o in LINES if o not in mem]
        ok = np.ones(len(L), bool)
        for s in ("exp", "msc"):
            m = mean[s]
            ok &= (m[mem].min(axis=1) - m[oth].max(axis=1) >= min_gap).values
        ok &= (mean["msc"][mem].min(axis=1) >= min_expr).values
        genes = L.index[ok]
        gap = (mean["msc"].loc[genes, mem].min(axis=1) - mean["msc"].loc[genes, oth].max(axis=1)).sort_values(ascending=False)
        rows += [{"gene": g, "lineage_group": gname, "gap_log2": round(v, 3)} for g, v in gap.items()]
    out = pd.DataFrame(rows)
    if drop_hox:
        out = out[~out.gene.str.match(r"^(HOX|HOTAIR)")]
    return out.reset_index(drop=True)


# --------------------------------------------------------------------------- single-cell processing
def embed(A, batch="donor", n_pcs=25, res=0.4, min_dist=0.4):
    """Normalise, HVG, PCA, Harmony (if >1 donor), Leiden, UMAP. Raw counts kept in layers['counts']."""
    import harmonypy
    A.var["mt"] = A.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    A.layers["counts"] = A.X.copy()
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    nb = A.obs[batch].nunique() if batch in A.obs else 1
    sc.pp.highly_variable_genes(A, n_top_genes=2000, flavor="seurat", batch_key=batch if nb > 1 else None)
    H = A[:, A.var.highly_variable].copy()
    sc.pp.scale(H, max_value=10)
    sc.tl.pca(H, n_comps=30, svd_solver="arpack")
    rep = "X_pca"
    if nb > 1:
        ho = harmonypy.run_harmony(H.obsm["X_pca"][:, :n_pcs], H.obs, [batch], verbose=False)
        Z = np.asarray(ho.Z_corr)
        H.obsm["X_harmony"] = Z.T if Z.shape[0] != H.n_obs else Z
        rep = "X_harmony"
    sc.pp.neighbors(H, n_neighbors=15, use_rep=rep, n_pcs=None if rep == "X_harmony" else n_pcs)
    sc.tl.leiden(H, resolution=res, key_added="cl", flavor="igraph", n_iterations=2, directed=False)
    sc.tl.umap(H, min_dist=min_dist)
    A.obs["cl"] = H.obs.cl.values
    A.obsm["X_umap"] = H.obsm["X_umap"]
    del H
    gc.collect()
    return A


def cluster_detection(A, genes, layer="counts"):
    """% of cells with >0 counts per Leiden cluster for a list of marker genes."""
    gs = [g for g in genes if g in A.var_names]
    X = A[:, gs].layers[layer] if layer in A.layers else A[:, gs].X
    X = X.toarray() if sp.issparse(X) else X
    d = pd.DataFrame(X > 0, columns=gs).groupby(A.obs.cl.values).mean().mul(100).round(0)
    return d.assign(n=A.obs.cl.value_counts().sort_index().values)


def auto_mesenchymal_clusters(A):
    """Default progenitor/stromal cluster rule: DCN>=85%, LUM>=60%, PECAM1<30%, PTPRC<20%, MSLN<20%."""
    d = cluster_detection(A, ["DCN", "LUM", "PECAM1", "PTPRC", "MSLN"])
    g = lambda c: d[c] if c in d else 0
    keep = d.index[(g("DCN") >= 85) & (g("LUM") >= 60) & (g("PECAM1") < 30) & (g("PTPRC") < 20) & (g("MSLN") < 20)]
    return A.obs.cl.isin(keep).values, d, list(keep)


def pool_cells(A, mask, target_genes=TARGET_GENES, kmax=60, seed=0):
    """Sum each selected cell's raw counts with its k nearest neighbours (Harmony-corrected PCA),
    choosing the smallest k at which the median pooled profile detects >= target_genes."""
    import harmonypy
    S = A[mask]
    H = S[:, S.var.highly_variable].copy()
    sc.pp.scale(H, max_value=10)
    sc.tl.pca(H, n_comps=20, svd_solver="arpack")
    Z = H.obsm["X_pca"]
    del H
    if S.obs["donor"].nunique() > 1:
        ho = harmonypy.run_harmony(Z, S.obs, ["donor"], verbose=False)
        Zc = np.asarray(ho.Z_corr)
        Z = Zc.T if Zc.shape[0] != S.n_obs else Zc
    Xc = S.layers["counts"].tocsr()
    _, idx = NearestNeighbors(n_neighbors=min(kmax, S.n_obs)).fit(Z).kneighbors(Z)
    samp = np.random.default_rng(seed).choice(S.n_obs, min(400, S.n_obs), replace=False)
    for k in [1, 2, 3, 5, 8, 12, 16, 20, 25, 30, 40, 50, 60]:
        rows = np.repeat(np.arange(len(samp)), k)
        W = sp.csr_matrix((np.ones(len(rows)), (rows, idx[samp, :k].ravel())), shape=(len(samp), S.n_obs))
        if np.median(np.diff((W @ Xc).tocsr().indptr)) >= target_genes:
            break
    rows = np.repeat(np.arange(S.n_obs), k)
    P = (sp.csr_matrix((np.ones(len(rows)), (rows, idx[:, :k].ravel())), shape=(S.n_obs, S.n_obs)) @ Xc).tocsr()
    return S.obs_names, P, k, float(np.median(np.diff(P.indptr)))


# --------------------------------------------------------------------------- scoring
def _assign(R, ndet, min_genes, margin):
    G = pd.DataFrame({g: R[[l for l in LINES if GROUP[l] == g]].max(axis=1) for g in CLASSES})
    srt = np.sort(G.values, axis=1)
    call = G.idxmax(axis=1).where((srt[:, -1] - srt[:, -2]) >= margin, "Undetermined")
    call = call.where(ndet >= min_genes, "Low marker signal")
    best = pd.Series("Unassigned", index=R.index, dtype=object)
    for c in CLASSES:
        m = (call == c).values
        if m.any():
            best[m] = R.loc[m, [l for l in LINES if GROUP[l] == c]].idxmax(axis=1).values
    return call, best


def score_cells(P, names, var_names, cent, markers, weights=None, min_genes=10, margin=0.05):
    """(Weighted) Spearman correlation of each pooled profile with each iMSC line.

    weights: dict gene -> weight (genes not listed get 1). None = unweighted Spearman.
    Returns call (origin group / Undetermined / Low marker signal), best line, R (cells x lines), genes used.
    """
    genes = [g for g in dict.fromkeys(markers + (list(weights) if weights else [])) if g in cent.index]
    vset = set(var_names)
    genes = [g for g in genes if g in vset]
    w = np.array([weights.get(g, 1.0) if weights else 1.0 for g in genes])
    ci = pd.Index(var_names).get_indexer(genes)
    Q = P[:, ci].toarray().astype(float)
    tot = np.asarray(P.sum(1)).ravel()
    Q = np.log2(Q / tot[:, None] * 1e6 + 1)
    ndet = (Q > 0).sum(1)
    Rq = np.apply_along_axis(rankdata, 1, Q)
    Rc = np.column_stack([rankdata(cent.loc[genes, l].values) for l in LINES])
    W = w.sum()
    Xc = Rq - (Rq @ w)[:, None] / W
    Yc = Rc - (w @ Rc)[None, :] / W
    num = (Xc * w) @ Yc
    den = np.sqrt((Xc ** 2) @ w)[:, None] * np.sqrt(w @ (Yc ** 2))[None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        R = pd.DataFrame(num / den, index=names, columns=LINES)
    call, best = _assign(R, ndet, min_genes, margin)
    return call, best, R, genes


def consensus_scores(P, names, var_names, cent, markers, weights=None):
    """Score with and without adipogenesis-linked markers; keep cells whose call agrees."""
    c1, b1, R, genes = score_cells(P, names, var_names, cent, markers, weights)
    m2 = [g for g in markers if g not in ADIPO_LINKED]
    c2, b2, _, _ = score_cells(P, names, var_names, cent, m2, weights)
    agree = (c1 == c2) & (b1 == b2)
    ok = agree & ~c1.isin(["Undetermined", "Low marker signal"])
    out = pd.DataFrame({"origin_group": c1.where(ok, "Unassigned").values,
                        "best_line": b1.where(ok, "Unassigned").values,
                        "reproducible": agree.values}, index=names)
    for l in LINES:
        out[f"r_{l}"] = R[l].values
    return out, genes


def bulk_as_counts(series_log2cpm):
    """Turn a bulk log2(CPM+1) vector into a 1-row 'count' matrix so bulk samples can go through score_cells."""
    v = np.exp2(series_log2cpm) - 1
    return sp.csr_matrix(v.values[None, :])
