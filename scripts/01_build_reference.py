"""Step 1 - build the iMSC reference and the lineage-memory marker list.

Input : data/GSE310465_raw_counts.txt.gz  (download: see data/README.md)
Output: results/lineage_marker_genes.csv, results/imsc_reference_log2cpm.csv,
        results/bulk_validation.csv
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import pandas as pd
import imsc_origin as io_

os.makedirs("results", exist_ok=True)
L, cent = io_.load_reference("data/GSE310465_raw_counts.txt.gz")
mk = io_.select_lineage_markers(L, min_gap=1.0, min_expr=2.0, drop_hox=True)
mk.to_csv("results/lineage_marker_genes.csv", index=False)
cent.round(4).to_csv("results/imsc_reference_log2cpm.csv")
print(mk.lineage_group.value_counts().to_dict())

# Sanity check: every bulk sample in GSE310465 through the same scorer
markers = mk.gene.tolist()
weights = {g: 5.0 for g in io_.WEIGHTED_PANEL_GENES}
groups = {f"{l}-iMSC rep{r}": [f"{v}_{r}"] for l, v in io_.IMSC_COLS.items() for r in (1, 2)}
for nm, pre in [("Dental pulp MSC", "Dental"), ("Adipose MSC", "Adipose"), ("BM-MSC", "Bone"), ("FAP", "Fibro")]:
    groups[nm] = [c for c in L.columns if c.startswith(pre)]
rows = []
for nm, cols in groups.items():
    P1 = io_.bulk_as_counts(L[cols].mean(axis=1))
    for ver, w in [("unweighted", None), ("weighted_x5", weights)]:
        call, best, R, _ = io_.score_cells(P1, [nm], L.index, cent, markers, w)
        rows.append({"sample": nm, "version": ver, "top_line": R.iloc[0].idxmax(), "call": call.iloc[0], **R.iloc[0].round(3).to_dict()})
pd.DataFrame(rows).to_csv("results/bulk_validation.csv", index=False)
print(pd.DataFrame(rows).pivot(index="sample", columns="version", values="top_line"))
