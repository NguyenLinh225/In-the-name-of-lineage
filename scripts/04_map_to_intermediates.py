"""Step 4 - map each public single-cell dataset onto the INTERMEDIATE stages
(progenitor and expanded) of the five lineages instead of the iMSC stage.

Usage: python scripts/04_map_to_intermediates.py <stage> [dataset_key ...]
       stage = progenitor | expanded

Markers (per origin group, top 40 by gap): group-specific at the chosen stage
(min member >= 2 log2CPM, gap to every non-member >= 1 log2), pluripotency, HOX,
mito and ribosomal genes removed, and detectable (>= 1 log2CPM) in at least one
adult tissue MSC in GSE310465 so that they can be measured in adult cells.
For the progenitor stage, genes generically switched on in non-member iMSCs
(>= 1 log2CPM) are also removed: these are pan-MSC genes that adult cells
express regardless of origin.

Writes results/cells_<key>_<stage>.csv and results/markers_<stage>.csv.
The scoring, pooling and assignment rules are identical to step 2.
"""
import sys, os, time, gc
HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import scanpy as sc
import imsc_origin as io_
from datasets import DATASETS, FIBROSIS
ALL_DATASETS = {**DATASETS, **FIBROSIS}

STAGE = sys.argv[1]
keys = sys.argv[2:] or list(DATASETS)
PROGENITOR_COLS = {
    "cNCC": ["Cranial_neural_crest_cells_1", "Cranial_neural_crest_cells_2"],
    "tNCC": ["Trunk_neural_crest_cells_1", "Trunk_neural_crest_cells_2"],
    "SM": ["Somite_1", "Somite_2"],
    "LPM": ["Lateral_plate_mesoderm_cells_1", "Lateral_plate_mesoderm_cells_2"],
    "Limb": ["Limb_mesenchymal_cells_1", "Limb_mesenchymal_cells_2"],
}
PLURI = ["POU5F1", "NANOG", "LIN28A", "LIN28B", "DPPA4", "DPPA2", "TDGF1", "ZFP42", "DNMT3B", "L1TD1",
         "SALL4", "PRDM14", "LEFTY1", "LEFTY2", "NODAL", "TERT", "UTF1", "FOXH1"]
GROUPS = {"Neural crest": ["cNCC", "tNCC"], "Paraxial mesoderm": ["SM"], "Lateral plate mesoderm": ["LPM", "Limb"]}


def build(stage):
    L, cent_msc = io_.load_reference("data/GSE310465_raw_counts.txt.gz")
    cols = PROGENITOR_COLS if stage == "progenitor" else io_.EXPANDED_COLS
    C = pd.DataFrame({l: L[c].mean(axis=1) for l, c in cols.items()})
    tis = pd.DataFrame({k: L[[c for c in L.columns if c.startswith(p)]].mean(axis=1)
                        for k, p in [("Adipose", "Adipose"), ("BM", "Bone"), ("Dental", "Dental"), ("FAP", "Fibro")]})
    rows = []
    for g, mem in GROUPS.items():
        oth = [o for o in io_.LINES if o not in mem]
        gap = C[mem].min(axis=1) - C[oth].max(axis=1)
        ok = (gap >= 1.0) & (C[mem].min(axis=1) >= 2.0) & ~C.index.isin(PLURI) \
             & ~C.index.str.match(r"^(HOX|HOTAIR|MT-|RP[SL])") & (tis.max(axis=1) >= 1.0)
        if stage == "progenitor":
            ok &= cent_msc[oth].max(axis=1) < 1.0
        for gene in gap[ok].sort_values(ascending=False).index[:40]:
            rows.append({"gene": gene, "lineage_group": g, "gap_log2": round(gap[gene], 3)})
    return L, C, pd.DataFrame(rows)


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    L, C, mk = build(STAGE)
    mk.to_csv(f"results/markers_{STAGE}.csv", index=False)
    markers = mk.gene.tolist()
    print(STAGE, mk.lineage_group.value_counts().to_dict(), flush=True)
    for key in keys:
        out = f"results/cells_{key}_{STAGE}.csv"
        if os.path.exists(out) and os.path.getsize(out) > 0:
            print("skip", key); continue
        t0 = time.time()
        base = pd.read_csv(f"results/cells_{key}.csv", index_col=0)  # UMAP + mesenchymal mask from step 2
        loader = ALL_DATASETS[key][0]
        A = loader()
        A = A[A.obs_names.isin(base.index)].copy()
        A = A[base.index[base.index.isin(A.obs_names)]].copy()
        A.layers["counts"] = A.X.copy()
        sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
        nb = A.obs.donor.nunique()
        sc.pp.highly_variable_genes(A, n_top_genes=2000, flavor="seurat", batch_key="donor" if nb > 1 else None)
        mask = base.loc[A.obs_names, "is_mesenchymal"].astype(bool).values
        names, P, k, medg = io_.pool_cells(A, mask)
        res, genes = io_.consensus_scores(P, names, A.var_names, C, markers)
        cells = base[["UMAP1", "UMAP2", "donor", "cluster", "is_mesenchymal", "n_genes"]].join(res)
        cells.loc[~cells.is_mesenchymal.astype(bool), ["origin_group", "best_line"]] = "Non-mesenchymal"
        cells.to_csv(out + ".tmp"); os.replace(out + ".tmp", out)
        vc = cells.loc[cells.is_mesenchymal.astype(bool), "best_line"].value_counts(normalize=True).mul(100).round(1).to_dict()
        print(f"{key}: k={k}, {len(genes)} genes, {time.time()-t0:.0f}s | {vc}", flush=True)
        del A, P; gc.collect()
