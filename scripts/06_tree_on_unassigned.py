"""Step 6 - apply the user's fixed-threshold decision tree to the cells left Unassigned by the
iMSC rank-correlation scorer (step 2).

Tree (module score = mean log2(CPM+1) of the listed genes in the neighbour-pooled profile):
  Q1  neural crest?   DLX1, DLX2                         > 2.0
    Q1a dental?       MSX1, BARX1, LHX8                  > 2.5 -> Dental mesenchyme
    Q1b trunk?        MEIS1, HOXA3, CRABP1               > 2.0 -> Trunk NC, else Cranial NC
  Q2  lateral plate?  HAND2, WT1, GATA6, IL33, FOXF1     > 2.5 -> Lateral plate mesoderm
  Q3  limb bud?       SHOX2, OGN, ASPN, PRRX2, CRLF1     > 4.0 -> Limb bud, else Paraxial (default)

Pooling is identical to step 2 (same k rule, ~4,836 genes), so scores are comparable.
Usage: python scripts/06_tree_on_unassigned.py [dataset_key ...]
Writes results/tree_unassigned_<key>.csv (one per dataset, skip if present).
"""
import sys, os, time, gc
HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import scanpy as sc
import imsc_origin as io_
from datasets import DATASETS

TREE = {"Q1_NC": ["DLX1", "DLX2"], "Q1a_dental": ["MSX1", "BARX1", "LHX8"], "Q1b_trunk": ["MEIS1", "HOXA3", "CRABP1"],
        "Q2_LPM": ["HAND2", "WT1", "GATA6", "IL33", "FOXF1"], "Q3_limb": ["SHOX2", "OGN", "ASPN", "PRRX2", "CRLF1"]}
THR = {"Q1_NC": 2.0, "Q1a_dental": 2.5, "Q1b_trunk": 2.0, "Q2_LPM": 2.5, "Q3_limb": 4.0}
LEAVES = ["Dental mesenchyme", "Trunk neural crest", "Cranial neural crest",
          "Lateral plate mesoderm", "Limb bud mesenchyme", "Paraxial mesoderm (default)"]
GENES = sorted({g for v in TREE.values() for g in v})


def module_scores(logcpm):  # genes x cells; genes absent from a dataset count as 0
    return pd.DataFrame({k: logcpm.reindex(v).fillna(0).mean() for k, v in TREE.items()})


def tree_call(S):
    out = np.where(S.Q1_NC > THR["Q1_NC"],
                   np.where(S.Q1a_dental > THR["Q1a_dental"], LEAVES[0],
                            np.where(S.Q1b_trunk > THR["Q1b_trunk"], LEAVES[1], LEAVES[2])),
                   np.where(S.Q2_LPM > THR["Q2_LPM"], LEAVES[3],
                            np.where(S.Q3_limb > THR["Q3_limb"], LEAVES[4], LEAVES[5])))
    return pd.Series(out, index=S.index)


if __name__ == "__main__":
    keys = sys.argv[1:] or list(DATASETS)
    for key in keys:
        out = f"results/tree_unassigned_{key}.csv"
        if os.path.exists(out) and os.path.getsize(out) > 0:
            print("skip", key); continue
        t0 = time.time()
        base = pd.read_csv(f"results/cells_{key}.csv", index_col=0)
        A = DATASETS[key][0]()
        A = A[A.obs_names.isin(base.index)].copy()
        A = A[base.index[base.index.isin(A.obs_names)]].copy()
        missing = [g for g in GENES if g not in A.var_names]
        A.layers["counts"] = A.X.copy()
        sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
        nb = A.obs.donor.nunique()
        sc.pp.highly_variable_genes(A, n_top_genes=2000, flavor="seurat", batch_key="donor" if nb > 1 else None)
        mask = base.loc[A.obs_names, "is_mesenchymal"].astype(bool).values
        names, P, k, medg = io_.pool_cells(A, mask)
        vn = pd.Index(A.var_names); tot = np.asarray(P.sum(1)).ravel()
        gi = vn.get_indexer(GENES); G = np.zeros((P.shape[0], len(GENES))); ok = gi >= 0
        G[:, ok] = P[:, gi[ok]].toarray()
        Gl = pd.DataFrame(np.log2(G / tot[:, None] * 1e6 + 1).T, index=GENES, columns=names)
        S = module_scores(Gl)
        res = S.copy(); res["tree_call"] = tree_call(S).values
        res["imsc_call"] = base.loc[names, "best_line"].values
        res.to_csv(out + ".tmp"); os.replace(out + ".tmp", out)
        un = res[res.imsc_call == "Unassigned"]
        vc = un.tree_call.value_counts(normalize=True).mul(100).round(1).to_dict()
        print(f"{key}: {len(un)} unassigned of {len(res)} mesenchymal | k={k} | missing {missing} | "
              f"{time.time()-t0:.0f}s | {vc}", flush=True)
        del A, P; gc.collect()
