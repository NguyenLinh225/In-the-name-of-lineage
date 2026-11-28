"""Step 2 - map each public single-cell dataset onto the iMSC reference.

Usage:  python scripts/02_map_single_cell.py [dataset_key ...] [--weighted]
        (no keys = all datasets in scripts/datasets.py)

For each dataset writes results/cells_<key>[_weighted].csv with, per cell:
UMAP coordinates, donor, cluster, whether it was scored (mesenchymal),
origin group, best-matching iMSC line, reproducibility flag and r for each line.
One file per dataset is written as soon as it finishes, so a crash does not lose
completed datasets; existing outputs are skipped.
"""
import sys, os, time, gc
HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import imsc_origin as io_
from datasets import DATASETS, FIBROSIS
ALL_DATASETS = {**DATASETS, **FIBROSIS}

args = [a for a in sys.argv[1:] if not a.startswith("--")]
weighted = "--weighted" in sys.argv
keys = args or list(DATASETS)
os.makedirs("results", exist_ok=True)

L, cent = io_.load_reference("data/GSE310465_raw_counts.txt.gz")
markers = [g for g in pd.read_csv("results/lineage_marker_genes.csv").gene if g in cent.index]
weights = {g: 5.0 for g in io_.WEIGHTED_PANEL_GENES} if weighted else None
tag = "_weighted" if weighted else ""

for key in keys:
    out = f"results/cells_{key}{tag}.csv"
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print("skip", key); continue
    t0 = time.time()
    loader, title, sub, min_genes, rule = ALL_DATASETS[key]
    A = loader()
    A.var["mt"] = A.var_names.str.startswith("MT-")
    import scanpy as sc
    sc.pp.filter_genes(A, min_cells=10)
    sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    A = A[(A.obs.n_genes_by_counts > min_genes) & (A.obs.pct_counts_mt < 20)].copy()
    A = io_.embed(A, res=0.4)
    if rule == "auto":
        mask, det, kept = io_.auto_mesenchymal_clusters(A)
    elif rule == "all":
        mask, kept = np.ones(A.n_obs, bool), "all"
    else:
        mask, kept = A.obs.cl.isin(rule).values, rule
    names, P, k, medg = io_.pool_cells(A, mask)
    res, genes = io_.consensus_scores(P, names, A.var_names, cent, markers, weights)
    cells = pd.DataFrame({"UMAP1": A.obsm["X_umap"][:, 0], "UMAP2": A.obsm["X_umap"][:, 1],
                          "donor": A.obs.donor.values, "cluster": A.obs.cl.values,
                          "is_mesenchymal": mask, "n_genes": A.obs.n_genes_by_counts.values}, index=A.obs_names)
    cells = cells.join(res)
    cells.loc[~cells.is_mesenchymal, ["origin_group", "best_line"]] = "Non-mesenchymal"
    cells.to_csv(out + ".tmp"); os.replace(out + ".tmp", out)
    vc = cells.loc[cells.is_mesenchymal, "best_line"].value_counts(normalize=True).mul(100).round(1).to_dict()
    print(f"{key}: {int(mask.sum())} mesenchymal cells (clusters {kept}), pool k={k}, {len(genes)} genes, "
          f"{time.time()-t0:.0f}s | {vc}", flush=True)
    del A, P; gc.collect()
