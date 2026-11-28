"""Step 3 - figures: one composition UMAP per dataset + a summary stacked bar.

Usage: python scripts/03_plot.py [--weighted]
Reads results/cells_<key>[_weighted].csv, writes figures/ and results/composition[_weighted].csv
"""
import sys, os
HERE = os.path.dirname(__file__)
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from datasets import DATASETS

LINES = ["cNCC", "tNCC", "SM", "LPM", "Limb"]
COL = {"cNCC": "#1F6FB4", "tNCC": "#6BAED6", "SM": "#2E8B57", "LPM": "#C2571A", "Limb": "#F59A3C",
       "Unassigned": "#9E9E9E", "Non-mesenchymal": "#EDEDED"}
tag = "_weighted" if "--weighted" in sys.argv else ""
os.makedirs("figures", exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})


def umap(o, title, sub, fn):
    a = o.is_mesenchymal.astype(bool).values
    n = a.sum()
    vc = o.loc[a, "best_line"].value_counts()
    pct = {l: 100 * vc.get(l, 0) / n for l in LINES + ["Unassigned"]}
    fig, ax = plt.subplots(figsize=(8, 9.4))
    order = ["Non-mesenchymal", "Unassigned"] + sorted(LINES, key=lambda l: -vc.get(l, 0))
    for z, c in enumerate(order):
        m = (o.best_line == c).values
        if m.sum():
            s = 3 if c == "Non-mesenchymal" else (5 if c == "Unassigned" else (14 if n < 5000 else 9))
            ax.scatter(o.UMAP1[m], o.UMAP2[m], s=s, c=COL[c], lw=0, rasterized=True, zorder=z)
    x0, x1, y0, y1 = o.UMAP1.min(), o.UMAP1.max(), o.UMAP2.min(), o.UMAP2.max()
    ax.set_xlim(x0 - .22 * (x1 - x0), x1 + .03 * (x1 - x0)); ax.set_ylim(y0 - .24 * (y1 - y0), y1 + .03 * (y1 - y0))
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
    for xy in [(0.16, 0), (0, 0.16)]:
        ax.annotate("", xy=xy, xytext=(0, 0), xycoords="axes fraction", arrowprops=dict(arrowstyle="->", lw=2.5, color="0.2"))
    ax.text(0.175, 0, "UMAP1", transform=ax.transAxes, fontsize=24, color="0.2", va="center")
    ax.text(0.0, 0.175, "UMAP2", transform=ax.transAxes, fontsize=24, color="0.2", va="bottom")
    ax.set_title(f"{title}\n{sub}\n{n:,} mesenchymal cells", loc="left", fontsize=26)
    hs = [Line2D([], [], marker="o", ls="", ms=20, mfc=COL[l], mec="none", label=f"{l}-iMSC   {pct[l]:.1f}%") for l in LINES]
    hs.append(Line2D([], [], marker="o", ls="", ms=20, mfc=COL["Unassigned"], mec="none", label=f"Unassigned   {pct['Unassigned']:.1f}%"))
    if (~a).sum():
        hs.append(Line2D([], [], marker="o", ls="", ms=20, mfc=COL["Non-mesenchymal"], mec="0.6", mew=0.8, label="Non-mesenchymal"))
    ax.legend(handles=hs, frameon=False, loc="upper left", bbox_to_anchor=(0, -0.075), fontsize=24,
              handletextpad=0.2, labelspacing=0.3, borderaxespad=0)
    fig.savefig(fn, dpi=250, bbox_inches="tight"); plt.close(fig)
    return pct


rows = []
for key, (_, title, sub, _, _) in DATASETS.items():
    f = f"results/cells_{key}{tag}.csv"
    if not os.path.exists(f):
        print("missing", f); continue
    o = pd.read_csv(f, index_col=0)
    pct = umap(o, title, sub, f"figures/umap_{key}{tag}.png")
    rows.append({"dataset": title, "n_mesenchymal": int(o.is_mesenchymal.sum()),
                 **{f"%{l}": round(pct[l], 1) for l in LINES}, "%Unassigned": round(pct["Unassigned"], 1)})
C = pd.DataFrame(rows).set_index("dataset")
C.to_csv(f"results/composition{tag}.csv")

A = C[[f"%{l}" for l in LINES]]
A = A.div(A.sum(axis=1), axis=0) * 100
A.columns = LINES
fig, ax = plt.subplots(figsize=(14, 0.95 * len(A) + 1))
left = np.zeros(len(A))
for l in LINES:
    ax.barh(range(len(A)), A[l].values, left=left, color=COL[l], edgecolor="white", lw=1, label=f"{l}-iMSC")
    for i, v in enumerate(A[l].values):
        if v >= 7:
            ax.text(left[i] + v / 2, i, f"{v:.0f}%", ha="center", va="center", fontsize=17,
                    color="white" if l in ("cNCC", "SM", "LPM") else "black", fontweight="bold")
    left += A[l].values
ax.set_yticks(range(len(A)))
ax.set_yticklabels([f"{d}  ({100 - C.loc[d, '%Unassigned']:.0f}% assigned)" for d in A.index], fontsize=19)
ax.invert_yaxis(); ax.set_xlim(0, 100)
ax.set_xlabel("% of assigned mesenchymal cells", fontsize=21); ax.tick_params(axis="x", labelsize=17)
[ax.spines[s].set_visible(False) for s in ("top", "right", "left")]; ax.tick_params(axis="y", length=0)
ax.legend(ncol=5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=18, handlelength=1.2)
fig.tight_layout(); fig.savefig(f"figures/composition_bar{tag}.png", dpi=250, bbox_inches="tight"); plt.close(fig)
print(C)
