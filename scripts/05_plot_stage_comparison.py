"""Step 5 - compare the three reference stages (iMSC vs expanded vs progenitor).

Needs, for every dataset key in scripts/datasets.py:
    results/cells_<key>.csv              (step 2, iMSC reference)
    results/cells_<key>_expanded.csv     (step 4, expanded reference)
    results/cells_<key>_progenitor.csv   (step 4, progenitor reference)

Writes:
    figures/stage_comparison/stage_umap_<key>.png    one 3-panel UMAP per dataset
    figures/stage_comparison/stage_comparison_summary.png   grouped stacked bars, all datasets
    results/stage_comparison_composition.csv         % of mesenchymal cells per line, per dataset x reference

Usage: python scripts/05_plot_stage_comparison.py
"""
import os, sys
HERE = os.path.dirname(__file__)
sys.path.insert(0, HERE)
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from datasets import DATASETS

LINES = ["cNCC", "tNCC", "SM", "LPM", "Limb"]
COL = {"cNCC": "#1F6FB4", "tNCC": "#6BAED6", "SM": "#2E8B57", "LPM": "#C2571A", "Limb": "#F59A3C",
       "Unassigned": "#9E9E9E", "Non-mesenchymal": "#EDEDED"}
REFS = [("iMSC", ""), ("Expanded", "_expanded"), ("Progenitor", "_progenitor")]
OUT = "figures/stage_comparison"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})


def composition(o):
    a = o.is_mesenchymal.astype(bool).values
    n = a.sum()
    vc = o.loc[a, "best_line"].value_counts()
    return n, vc, {l: 100 * vc.get(l, 0) / n for l in LINES + ["Unassigned"]}


def three_panel(key, title, sub):
    fig, axes = plt.subplots(1, 3, figsize=(30, 15))
    rows = []
    for ax, (rname, suf) in zip(axes, REFS):
        o = pd.read_csv(f"results/cells_{key}{suf}.csv", index_col=0)
        n, vc, pct = composition(o)
        rows.append({"dataset": title, "reference": rname, "n": n,
                     **{l: round(pct[l], 1) for l in LINES}, "Unassigned": round(pct["Unassigned"], 1)})
        order = ["Non-mesenchymal", "Unassigned"] + sorted(LINES, key=lambda l: -vc.get(l, 0))
        for z, c in enumerate(order):
            m = (o.best_line == c).values
            if m.sum():
                s = 4 if c == "Non-mesenchymal" else (7 if c == "Unassigned" else (16 if n < 5000 else 11))
                ax.scatter(o.UMAP1[m], o.UMAP2[m], s=s, c=COL[c], lw=0, rasterized=True, zorder=z)
        # pad bottom-left so the UMAP axis labels never sit on cells
        x0, x1, y0, y1 = o.UMAP1.min(), o.UMAP1.max(), o.UMAP2.min(), o.UMAP2.max()
        ax.set_xlim(x0 - .25 * (x1 - x0), x1 + .03 * (x1 - x0))
        ax.set_ylim(y0 - .25 * (y1 - y0), y1 + .03 * (y1 - y0))
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(f"vs {rname}", fontsize=46, loc="left", pad=16, fontweight="bold")
        hs = [Line2D([], [], marker="o", ls="", ms=26, mfc=COL[l], mec="none", label=f"{l}  {pct[l]:.1f}%") for l in LINES]
        hs.append(Line2D([], [], marker="o", ls="", ms=26, mfc=COL["Unassigned"], mec="none",
                         label=f"Unassigned  {pct['Unassigned']:.1f}%"))
        ax.legend(handles=hs, frameon=False, loc="upper left", bbox_to_anchor=(0, -0.01), fontsize=36,
                  handletextpad=0.1, labelspacing=0.25, ncol=1)
    a0 = axes[0]
    a0.annotate("", xy=(0.18, 0.02), xytext=(0, 0.02), xycoords="axes fraction", arrowprops=dict(arrowstyle="->", lw=3.5, color="0.2"))
    a0.annotate("", xy=(0, 0.2), xytext=(0, 0.02), xycoords="axes fraction", arrowprops=dict(arrowstyle="->", lw=3.5, color="0.2"))
    a0.text(0.19, 0.02, "UMAP1", transform=a0.transAxes, fontsize=32, va="center", color="0.2")
    a0.text(0.0, 0.21, "UMAP2", transform=a0.transAxes, fontsize=32, va="bottom", color="0.2")
    fig.suptitle(f"{title}\n{sub}", fontsize=46, x=0.01, ha="left", y=1.07)
    fig.subplots_adjust(wspace=0.12)
    fig.savefig(f"{OUT}/stage_umap_{key}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return rows


def summary_bars(S):
    dsets = list(dict.fromkeys(S.dataset))
    fig, ax = plt.subplots(figsize=(17, 1.55 * len(dsets) + 1.5))
    h = 0.26
    for i, d in enumerate(dsets):
        for j, (rname, _) in enumerate(REFS):
            r = S[(S.dataset == d) & (S.reference == rname)].iloc[0]
            y = i + (j - 1) * h * 1.05
            left = 0
            for l in LINES + ["Unassigned"]:
                ax.barh(y, r[l], left=left, height=h, color=COL[l], edgecolor="white", lw=0.6)
                if l != "Unassigned" and r[l] >= 12:
                    ax.text(left + r[l] / 2, y, f"{r[l]:.0f}", ha="center", va="center", fontsize=13,
                            color="white" if l in ("cNCC", "SM", "LPM") else "black", fontweight="bold")
                left += r[l]
            ax.text(-1, y, rname, ha="right", va="center", fontsize=15, color="0.25")
    ax.set_yticks(range(len(dsets)))
    ax.set_yticklabels(dsets, fontsize=18, fontweight="bold")
    ax.tick_params(axis="y", length=0, pad=120)
    ax.invert_yaxis(); ax.set_xlim(0, 100)
    ax.set_xlabel("% of mesenchymal cells", fontsize=19); ax.tick_params(axis="x", labelsize=15)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    hs = [mpl.patches.Patch(color=COL[l], label=(f"{l}-like" if l != "Unassigned" else "Unassigned")) for l in LINES + ["Unassigned"]]
    ax.legend(handles=hs, ncol=6, frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), fontsize=16,
              handlelength=1.2, columnspacing=1.0)
    fig.tight_layout()
    fig.savefig(f"{OUT}/stage_comparison_summary.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    rows = []
    for key, (_, title, sub, _, _) in DATASETS.items():
        missing = [f"results/cells_{key}{s}.csv" for _, s in REFS if not os.path.exists(f"results/cells_{key}{s}.csv")]
        if missing:
            print("skip", key, "- missing", missing); continue
        rows += three_panel(key, title, sub)
    S = pd.DataFrame(rows)
    S.to_csv("results/stage_comparison_composition.csv", index=False)
    summary_bars(S)
    print(S.to_string(index=False))
