# In the Name of Lineage

**Can embryonic origin alone tell us what an adult stromal cell is?**

> "Of course, of course, but what do you really feel, deep down inside?"
> — the question Amin Maalouf says he is asked after explaining all his affiliations
> (*In the Name of Identity*, trans. Barbara Bray)

Maalouf's objection is to the assumption behind the question: that under a mixed history there is one
affiliation that really counts, fixed at birth. Developmental biology asks stromal cells a similar question.
A dental pulp cell descends from cranial neural crest; a hip-bone marrow cell from lateral plate mesoderm.
This repository tests how far that history can be read back from the adult cell, and how much of the cell it explains.

**Short answer from the data: only partly.** A cranial neural-crest signature carried by iPSC-derived MSCs is
recognisable in human dental pulp. Mesodermal sub-lineages are not resolved, the same depot gives different
answers in different datasets, and a third to three quarters of stromal cells in every tissue match no single origin.

This is a benchmark with mostly negative results, reported as such.

![workflow](docs/workflow_diagram.png)

## The experiment

- **Reference.** Five iPSC-derived MSC lines (iMSCs) of defined embryonic origin, bulk RNA-seq, 2 replicates each
  ([GSE310465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE310465)): cranial neural crest (cNCC),
  trunk neural crest (tNCC), somite / paraxial mesoderm (SM), lateral plate mesoderm (LPM), limb-bud mesenchyme (Limb).
- **Lineage-memory genes.** Genes at least 2-fold higher in every line of one origin group than in every other line,
  at both the expanded-progenitor and the iMSC stage, expressed in the member iMSCs, HOX genes removed.
  20,810 genes → 64 (28 neural crest, 29 paraxial, 7 lateral plate). List: `results/lineage_marker_genes.csv`.
- **Query.** Nine public human single-cell datasets, raw counts. Mesenchymal cells only
  (DCN+ LUM+, PECAM1− PTPRC− MSLN−; all cells for cultured MSCs).
- **Scoring.** Each cell is pooled with its nearest neighbours to reference-like depth, then Spearman-correlated
  with each iMSC line over the marker genes. A cell is assigned only if the best origin group beats the runner-up
  by ≥ 0.05, at least 10 markers are detected, and the call survives removing four adipogenesis-linked markers
  (EBF1, MEDAG, CYGB, SORBS3). Everything else is **Unassigned**.

Full methods: [docs/methods.md](docs/methods.md).

## What holds

1. **A lineage signature exists in the iPSC system.** 64 genes stay origin-specific from expanded progenitor to iMSC
   (`results/lineage_marker_selection_funnel.csv`). This rests on n = 2 per line, and the same samples were used to
   select the genes, so recovering the ten iMSC samples is a consistency check, not validation.
2. **Cranial neural crest transfers to dental pulp.** Among assigned pulp mesenchymal cells,
   92% match cNCC or tNCC iMSCs, 89–94% in each of 4 donors.
   Bulk dental pulp MSC from GSE310465 is also called neural crest. Only 37% of pulp
   cells are assigned at all.
3. **The reference stage matters.** Only the iMSC stage gives usable calls (see below).

## What does not hold

Tissues with a known or expected origin, scored against the iMSC reference (percentages are of assigned cells):

| Tissue | Known / expected origin | Data | Assigned | Result | Verdict |
|---|---|---|--:|---|---|
| Dental pulp mesenchyme | cranial neural crest | 4 donors, fresh | 37% | 92% neural crest (per donor 89–94%) | Pass |
| Orbital fibroblasts | cranial neural crest | 1 donor, cultured | 34% | 64% neural crest, 35% lateral plate | Weak pass: 1 donor, and neural crest no longer leads when the 4 adipogenesis-linked markers are dropped from scoring |
| Facial fat SVF | neural crest expected for facial mesenchyme | 3 donors, fresh | 23% | 12% neural crest, 53% Limb, 34% SM | Fail |
| Annulus fibrosus (disc) | paraxial (sclerotome), PAX1+ | 1 donor, fresh | 36% | 19% SM, 59% Limb | Fail |
| Visceral omental SVF | splanchnic lateral plate (WT1+) | 12 donors, fresh | 66% | 98% SM | Fail: no matching reference line |
| Bone marrow MSC | lateral plate if iliac crest (site not recorded in GEO) | 2 donors, cultured | 28% | 89% LPM+Limb (BM1 95%, BM3 60%) | Inconclusive |

Further observations:

- **Same depot, opposite answers.** Abdominal subcutaneous fat is 92% LPM+Limb as cultured ADSCs
  (GSE209618) and 65% SM, 3% LPM+Limb as fresh SVF (GSE129363).
  The two datasets differ in donors, culture state and platform, so the cause is not separable here; the call is
  not a stable property of the depot.
- **Most cells are unassigned**: 34–77% across tissues. In the four datasets checked
  they are the same stromal population as the assigned cells (>99% of cells in both groups express at least one of DCN, LUM, PDGFRA, COL1A1, COL1A2;
  `results/unassigned_identity.csv`). They are ambiguous between origins or unstable, not a different cell type
  (`results/unassigned_breakdown.csv`).
- **Bulk tissue MSCs are flat.** Adipose MSC, BM-MSC and FAP from GSE310465 correlate about equally with all five
  lines and are Undetermined (`results/bulk_validation.csv`).
- **Paraxial identity is unvalidated.** No tissue of paraxial origin maps to SM-iMSC, so any "SM" call
  (omentum, fresh subcutaneous fat) is uninterpretable.

![composition](figures/composition_bar.png)

| Tissue | Mesenchymal cells | Assigned | cNCC | tNCC | SM | LPM | Limb |
|---|--:|--:|--:|--:|--:|--:|--:|
| Dental pulp mesenchyme | 5,756 | 37% | 56 | 36 | 7 | 0 | 0 |
| Orbital fibroblasts | 11,356 | 34% | 49 | 15 | 0 | 5 | 30 |
| Facial fat SVF | 4,290 | 23% | 11 | 2 | 34 | 0 | 53 |
| Subcut. abdominal ADSC | 2,310 | 43% | 6 | 0 | 3 | 27 | 64 |
| Subcut. gluteofemoral ADSC | 1,993 | 56% | 2 | 0 | 0 | 13 | 85 |
| Subcut. abdominal SVF | 2,961 | 23% | 28 | 5 | 65 | 0 | 3 |
| Visceral omental SVF | 1,018 | 66% | 0 | 0 | 98 | 0 | 2 |
| Bone marrow MSC | 7,506 | 28% | 3 | 1 | 7 | 66 | 23 |
| Annulus fibrosus (disc) | 4,730 | 36% | 12 | 4 | 19 | 6 | 59 |

Lineage columns are % of assigned cells. In dental pulp, a tissue with no paraxial contribution,
7% of assigned cells are called SM: components of that size are within the method's error.

## Alternatives tried

| Variant | Outcome | Files |
|---|---|---|
| Progenitor-stage reference | 92–100% unassigned in every tissue; progenitor-specific genes are silent in adult cells | `scripts/04`, `05`; `figures/stage_comparison/` |
| Expanded-stage reference | Cultured and fibrous tissues collapse to tNCC (ADSC 83–91%, annulus fibrosus 73%, BM-MSC 82% cNCC+tNCC of all cells); its markers include activated-MSC genes | same |
| Up-weighting a curated 28-gene panel ×5 | Bulk adipose MSC and BM-MSC move to SM; removing the HOX module reverses it, so the shift is positional (HOX), not germ-layer | `results/weighted_bulk_validation.csv` |
| Fixed-threshold marker decision tree on unassigned cells | Recovers dental pulp (84% dental mesenchyme) and calls omentum lateral plate (59%, via WT1/GATA6/FOXF1); in six tissues 83–98% fall to the default leaf with no positive marker; orbital control gets <1% neural-crest calls | `scripts/06`; `figures/tree_on_unassigned.png` |

![stage comparison](figures/stage_comparison/stage_comparison_summary.png)

## Reading the result

Origin is one component of a stromal cell's transcriptome, and here not the dominant one. What the data show
alongside it: culture state, an activation programme shared by expanded MSCs, positional HOX code, and tissue
context. A lineage label assigned from expression alone would be naming one affiliation and ignoring the rest.

What would be needed to do better:

- reference lines for missing origins (splanchnic lateral plate; a validated paraxial line);
- matched fresh and cultured cells from the same donors on one platform;
- a more stable readout than steady-state expression, e.g. chromatin accessibility at lineage enhancers.

## Limitations

- Bulk reference has n = 2 per line, with batch confounded with line.
- Count matrices are as published by each study (different pipelines and annotations); nothing was re-aligned.
- Neighbour pooling makes nearby cells score alike and can blur fine-grained mixing; per-donor numbers are not
  fully independent because neighbours may come from another donor.
- Orbital and annulus fibrosus controls are single donors. One dental pulp donor (Pulp1) and one BM donor (BM2)
  were dropped because their downloads were corrupt.
- Not done: weighted scoring on single cells was run for one dataset only; a fibrosis comparison
  (GSE299141 skin) has a loader in `scripts/datasets.py` but was not analysed.
- Leiden and UMAP are stochastic; re-running `02` from raw data gives close but not identical percentages.
  `02` and `04` were run dataset by dataset during development and have not been re-run end to end from a clean checkout.

## Repository layout

```
src/imsc_origin.py                     reference, marker selection, pooling, scoring
scripts/01_build_reference.py          64 lineage-memory genes + bulk check
scripts/02_map_single_cell.py          QC, Harmony, Leiden, UMAP, scoring vs iMSC
scripts/03_plot.py                     per-dataset UMAPs + composition bar
scripts/04_map_to_intermediates.py     same cells vs progenitor or expanded stage
scripts/05_plot_stage_comparison.py    3-panel UMAPs + summary across stages
scripts/06_tree_on_unassigned.py       marker decision tree on unassigned cells
scripts/datasets.py                    loaders for the public datasets
results/                               per-cell calls and summary tables
figures/                               UMAPs and summary figures
docs/methods.md                        methods text
docs/WORKFLOW_stage_comparison.md      step-by-step workflow
data/README.md                         where to download the raw data (not included)
```

## Reproduce

```bash
conda env create -f environment.yml && conda activate imsc-origin
# download GEO files as listed in data/README.md
python scripts/01_build_reference.py
python scripts/02_map_single_cell.py
python scripts/03_plot.py
python scripts/04_map_to_intermediates.py expanded && python scripts/04_map_to_intermediates.py progenitor
python scripts/05_plot_stage_comparison.py
python scripts/06_tree_on_unassigned.py
```

Figures can be redrawn from `results/` with scripts `03` and `05` without downloading raw data.

## Data

| GEO | Tissue | Used |
|---|---|---|
| GSE310465 | iPSC-derived lineage-specific MSCs + tissue MSCs, bulk | reference |
| GSE164157 | dental pulp, fresh | Pulp2–Pulp5 |
| GSE174139 | orbital fibroblasts, cultured | day 0 |
| GSE267777 | facial fat SVF, fresh | controls SYC1, WYZ, ZCZF3 |
| GSE209618 | subcutaneous ADSC, cultured (ICELL8) | abdominal, gluteofemoral |
| GSE129363 | subcutaneous + omental SVF, fresh | discovery cohort |
| GSE200161 | bone-marrow MSC, cultured | BM1, BM3 |
| GSE229711 | annulus fibrosus, fresh | SP22_001 |

## About the title

The name follows Amin Maalouf's *In the Name of Identity*. It is a borrowed frame for a narrow question about
classification, nothing more: when a cell is labelled by its lineage, how much of the cell does the label cover?

## License

MIT (see `LICENSE`). Please cite the original datasets.
