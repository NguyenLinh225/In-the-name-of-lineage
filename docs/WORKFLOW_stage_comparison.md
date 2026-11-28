# Workflow: comparing adult MSCs against three reference stages

This workflow produces `figures/stage_comparison/stage_comparison_summary.png` and the
nine 3-panel UMAPs in `figures/stage_comparison/`. Each adult tissue is mapped onto the five
lineages (cNCC, tNCC, SM, LPM, Limb) at three stages of the iPSC differentiation:

| Reference | GSE310465 samples (2 replicates each) |
|---|---|
| **Progenitor** | Cranial_neural_crest_cells, Trunk_neural_crest_cells, Somite, Lateral_plate_mesoderm_cells, Limb_mesenchymal_cells |
| **Expanded** | Expand(ed)_cranial/trunk_neural_crest_cells, Expanded_somite_cells, Expanded_lateral_plate_mesoderm_cells, Expanded_limb_mesenchymal_cells |
| **iMSC** | *-derived_mesenchymal_stem_cells for each lineage |

## Pipeline overview

```
data/GSE310465_raw_counts.txt.gz ──► 01_build_reference.py ──► results/lineage_marker_genes.csv (iMSC markers)
                                                         │
public scRNA (data/GSE*/) ──► 02_map_single_cell.py ─────┴──► results/cells_<key>.csv              (iMSC reference)
                                     │  (QC, Harmony, Leiden, UMAP, mesenchymal clusters)
                                     ▼
                         04_map_to_intermediates.py expanded   ──► results/cells_<key>_expanded.csv
                         04_map_to_intermediates.py progenitor ──► results/cells_<key>_progenitor.csv
                                     │  (re-uses UMAP + mesenchymal mask from step 2)
                                     ▼
                         05_plot_stage_comparison.py ──► figures/stage_comparison/*.png
                                                         results/stage_comparison_composition.csv
```

## Commands

```bash
conda env create -f environment.yml && conda activate imsc-origin
# 1. download GEO files listed in data/README.md into data/
python scripts/01_build_reference.py                     # iMSC marker genes + bulk sanity check
python scripts/02_map_single_cell.py                     # all 9 datasets vs iMSC  (needed first: defines UMAP + mesenchymal cells)
python scripts/04_map_to_intermediates.py expanded       # all 9 datasets vs expanded stage
python scripts/04_map_to_intermediates.py progenitor     # all 9 datasets vs progenitor stage
python scripts/05_plot_stage_comparison.py               # figures + composition table
```

Each step writes one CSV per dataset and skips datasets that are already done, so an
interrupted run can be restarted with the same command. You can also run a subset, for example
`python scripts/04_map_to_intermediates.py expanded dental_pulp annulus_fibrosus`.

## What each step does

### Marker genes for each reference

All three references use the same rule. For each origin group (neural crest = cNCC+tNCC,
paraxial = SM, lateral plate = LPM+Limb), a gene is kept if **every** member line exceeds
**every** non-member line by at least 1 log2(CPM+1), and the members express it at log2(CPM+1) of at least 2.

| | iMSC (step 1) | Expanded (step 4) | Progenitor (step 4) |
|---|---|---|---|
| Specific at which stage(s) | expanded **and** iMSC | expanded | progenitor |
| Genes removed | HOX | HOX, pluripotency\*, mito, ribosomal | same + genes ≥1 log2CPM in non-member iMSCs (pan-MSC genes) |
| Must be detectable in adult tissue MSC (≥1 log2CPM) | – | yes | yes |
| Genes (NC / PX / LP) | 28 / 29 / 7 | 40 / 40 / 40 | 11 / 20 / 12 |
| File | `results/lineage_marker_genes.csv` | `results/markers_expanded.csv` | `results/markers_progenitor.csv` |

\*The pluripotency genes are POU5F1, NANOG, LIN28A/B, DPPA2/4, TDGF1, ZFP42, DNMT3B, L1TD1, SALL4,
PRDM14, LEFTY1/2, NODAL, TERT, UTF1 and FOXH1. The LPM progenitor samples still express POU5F1 at
log2(CPM+1) ≈ 8, so these genes are excluded.

### Single-cell processing (step 2, shared by all references)

1. QC: more than 300–800 genes per cell (set per dataset in `scripts/datasets.py`) and less than 20% mitochondrial reads.
2. Normalise, then 2,000 highly variable genes, PCA, Harmony across donors, Leiden (resolution 0.4) and UMAP.
3. Keep mesenchymal clusters: DCN ≥ 85%, LUM ≥ 60%, PECAM1 < 30%, PTPRC < 20% and MSLN < 20% of cells. For cultured MSC datasets, all cells are kept.

Step 4 re-uses the same cells and UMAP coordinates, so the three panels of each figure show
exactly the same cells.

### Scoring (identical for all references)

1. **Depth matching.** Each mesenchymal cell's raw counts are summed with its *k* nearest neighbours in Harmony space. *k* is the smallest value in {1, 2, 3, 5, … 60} at which the median pooled cell detects ≥ 4,836 genes.
2. **Correlation.** Spearman correlation is computed between the pooled cell's log2(CPM+1) and each of the five reference profiles, over the marker genes.
3. **Assignment.** Within each origin group, the group score is the best line in that group. The cell is assigned if the top group beats the second by ≥ 0.05 and the cell detects ≥ 10 marker genes. The cell is then labelled with its best line. Otherwise it is Unassigned.
4. **Robustness.** Steps 2–3 are repeated without EBF1, MEDAG, CYGB and SORBS3. Only cells with the same call in both runs are kept.

Code: `src/imsc_origin.py` → `pool_cells`, `score_cells`, `consensus_scores`.

### Plotting (step 5)

- 3-panel UMAP per dataset: cells coloured by best-matching line; grey = unassigned, light grey = non-mesenchymal.
- Summary: stacked bars of % of mesenchymal cells per line, three bars (iMSC / expanded / progenitor) per dataset.

## Result (`results/stage_comparison_composition.csv`)

- **iMSC reference.** Neural crest dominates in both NC controls: dental pulp cNCC+tNCC 33.9% of all mesenchymal cells, 92% of assigned cells; orbital fibroblasts cNCC leads. The other tissues show distinct compositions.
- **Expanded reference.** Most cultured or fibrous tissues collapse to tNCC: ADSC 83–91%, BM-MSC 82% cNCC+tNCC, annulus fibrosus 73%. Its NC markers (MMP1, TGM2, TFPI2, STC1, LPL …) are activated-MSC genes that cultured adult MSCs express regardless of origin.
- **Progenitor reference.** 92–100% of cells are unassigned in every tissue. Its specific genes (SOX10, MPZ, HAND1, FOXF1, DMRT2 …) are switched off in adult cells.

Conclusion: only the iMSC stage gives a reference that both passes the neural-crest controls
and separates tissues from each other.

## Software

Python 3.11 · scanpy 1.11.5 · anndata 0.12.19 · harmonypy 2.1.0 · leidenalg 0.12.0 ·
python-igraph 1.0.0 · scikit-learn 1.9.1 · scipy 1.17.1 · numpy 2.4.6 · pandas 2.3.3 · matplotlib 3.11.2
