[README (6).md](https://github.com/user-attachments/files/35554189/README.6.md)
# In the Name of Lineage

**Can embryonic origin alone tell us what an adult stromal cell is?**

<p align="center">
<img src="figures/umap_dental_pulp.png" width="24%" alt="Dental pulp">
<img src="figures/umap_orbital.png" width="24%" alt="Orbital fibroblasts">
<img src="figures/umap_subcut_gf_icell8.png" width="24%" alt="Subcutaneous ADSC">
<img src="figures/umap_bm_msc_cultured.png" width="24%" alt="Bone marrow MSC">
</p>
<p align="center"><sub>Each mesenchymal cell coloured by the iPSC-derived MSC line it most resembles. Grey: no confident match.
Dental pulp (cranial neural crest) reads as neural crest; subcutaneous fat and bone marrow read as lateral plate / limb;
most cells in every tissue read as nothing in particular.</sub></p>

> "Of course, of course, but what do you really feel, deep down inside?"
> — the question Amin Maalouf says he is asked after explaining all his affiliations
> (*In the Name of Identity*, trans. Barbara Bray)

Maalouf objects to the assumption behind the question: that under a mixed history there is one affiliation that
really counts, fixed at birth. Developmental biology asks stromal cells a similar question. A dental pulp cell
descends from cranial neural crest; a hip-bone marrow cell from lateral plate mesoderm. This project tests how far
that history can be read back from an adult cell's transcriptome, and how much of the cell it explains.

**Short answer: only partly.** A cranial neural-crest signature carried by iPSC-derived MSCs is recognisable in human
dental pulp. Mesodermal sub-lineages are not resolved, the same depot gives different answers in different datasets,
and 34–77% of stromal cells in every tissue match no single origin. This is a benchmark with mostly negative
results, reported as such.

## At a glance

| | |
|---|---|
| Single-cell datasets | 9 tissues from 7 public GEO series (10x Chromium and ICELL8) |
| Cells after QC | 75,867, of which 41,920 mesenchymal |
| Reference | 5 lineage-defined iPSC-derived MSC lines, bulk RNA-seq (GSE310465) |
| Lineage-memory genes | 64 (28 neural crest, 29 paraxial, 7 lateral plate) |
| Positive control | dental pulp, 92% neural crest among assigned cells, 4/4 donors |
| Stack | Python · Scanpy · Harmony · Leiden · scikit-learn |

## Workflow

![workflow]({{artifact:art_c3863c0a-1c1e-444a-ac7d-fa65683490e3}})

## Single-cell pipeline

Every dataset goes through the same steps (`scripts/02_map_single_cell.py`):

1. **Load raw counts** as published (UMI for 10x, reads for ICELL8). No normalised matrices are used, because
   neighbour pooling sums raw counts.
2. **QC.** Remove cells with fewer than 300–800 genes (set per dataset) or more than 20% mitochondrial reads.
3. **Embedding.** Library-size normalisation, log1p, 2,000 highly variable genes, PCA, **Harmony** integration across
   donors, k-NN graph, **Leiden** clustering (resolution 0.4), UMAP.
4. **Cell-type gating.** Clusters are kept as mesenchymal if DCN ≥ 85% and LUM ≥ 60% of cells, with PECAM1, PTPRC
   and MSLN each < 20–30%. Endothelial, immune, mural and mesothelial cells are excluded (light grey in the UMAPs).
   Cultured MSC datasets are scored in full.
5. **Depth matching.** Each cell is summed with its *k* nearest neighbours in Harmony space, with *k* chosen per
   dataset so the median pooled profile detects as many genes as the bulk reference (~4,800). Cells are still scored
   and plotted individually.
6. **Scoring.** Spearman correlation between each pooled cell and each iMSC line over the 64 lineage-memory genes.
7. **Calling.** A cell is assigned if its best origin group beats the runner-up by ≥ 0.05 and ≥ 10 markers are
   detected; it is labelled with the best line in that group.
8. **Robustness.** Steps 6–7 are repeated without four adipogenesis-linked markers (EBF1, MEDAG, CYGB, SORBS3).
   Only calls that agree are kept. Everything else is **Unassigned**.

Lineage-memory genes (`scripts/01_build_reference.py`): genes at least 2-fold higher in every line of one origin group
than in every other line, at both the expanded-progenitor and the iMSC stage, expressed in member iMSCs, HOX genes
removed. 20,810 genes → 64 (`results/lineage_marker_genes.csv`, funnel in `results/lineage_marker_selection_funnel.csv`).

## All nine tissues

<p align="center">
<img src="figures/umap_dental_pulp.png" width="32%" alt="Dental pulp">
<img src="figures/umap_orbital.png" width="32%" alt="Orbital fibroblasts">
<img src="figures/umap_facial.png" width="32%" alt="Facial fat SVF">
</p>
<p align="center">
<img src="figures/umap_subcut_abd_icell8.png" width="32%" alt="Subcut. abdominal ADSC">
<img src="figures/umap_subcut_gf_icell8.png" width="32%" alt="Subcut. gluteofemoral ADSC">
<img src="figures/umap_sat_svf.png" width="32%" alt="Subcut. abdominal SVF">
</p>
<p align="center">
<img src="figures/umap_vat_svf.png" width="32%" alt="Omental SVF">
<img src="figures/umap_bm_msc_cultured.png" width="32%" alt="Bone marrow MSC">
<img src="figures/umap_annulus_fibrosus.png" width="32%" alt="Annulus fibrosus">
</p>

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
7% of assigned cells are called SM, so components of that size are within the method's error.

## What holds

1. **A lineage signature exists in the iPSC system.** 64 genes stay origin-specific from expanded progenitor to iMSC.
   This rests on n = 2 per line, and the same samples were used to select the genes, so recovering the ten iMSC
   samples is a consistency check, not validation.
2. **Cranial neural crest transfers to dental pulp.** 92% of assigned pulp cells match cNCC or tNCC
   iMSCs (89–94% in each of 4 donors), but only 37% of pulp cells are assigned.
3. **The reference stage matters.** Only the iMSC stage gives usable calls (next section but one).

## What does not hold

Tissues with a known or expected origin (percentages are of assigned cells):

| Tissue | Known / expected origin | Data | Assigned | Result | Verdict |
|---|---|---|--:|---|---|
| Dental pulp mesenchyme | cranial neural crest | 4 donors, fresh | 37% | 92% neural crest (per donor 89–94%) | Pass |
| Orbital fibroblasts | cranial neural crest | 1 donor, cultured | 34% | 64% neural crest, 35% lateral plate | Weak pass: 1 donor; neural crest no longer leads when the 4 adipogenesis-linked markers are dropped |
| Facial fat SVF | neural crest expected (mainly from mouse lineage tracing) | 3 donors, fresh | 23% | 12% neural crest, 53% Limb, 34% SM | Not as expected |
| Annulus fibrosus (disc) | paraxial (sclerotome), PAX1+ | 1 donor, fresh | 36% | 19% SM, 59% Limb | Fail |
| Visceral omental SVF | splanchnic lateral plate (WT1+) | 12 donors, fresh | 66% | 98% SM | Fail: no matching reference line |
| Bone marrow MSC | lateral plate if iliac crest (site not recorded in GEO) | 2 donors, cultured | 28% | 89% LPM+Limb (BM1 95%, BM3 60%) | Inconclusive |

- **Same depot, opposite answers.** Abdominal subcutaneous fat is 92% LPM+Limb as cultured ADSCs
  (GSE209618) and 65% SM as fresh SVF (GSE129363). Donors, culture state and platform all differ,
  so the cause is not separable here, but the call is not a stable property of the depot.
- **Unassigned cells are stromal cells too.** In the four datasets checked, >99% of cells in both the assigned and the
  unassigned group express at least one of DCN, LUM, PDGFRA, COL1A1, COL1A2 (`results/unassigned_identity.csv`).
  They are ambiguous between origins or unstable, not a different cell type (`results/unassigned_breakdown.csv`).
- **Paraxial identity is unvalidated.** No tissue of paraxial origin maps to SM-iMSC, so any "SM" call is
  uninterpretable.

## Which reference stage?

The same cells and UMAP, scored against the iMSC, expanded-progenitor and early-progenitor stages of each lineage
(`scripts/04`, `scripts/05`):

![Dental pulp, three references]({{artifact:art_97f8bd04-fd87-4b35-920b-791e4dcef1b3}})

![Orbital fibroblasts, three references]({{artifact:art_f08cc7ad-3f97-4464-95e5-d589b56593bd}})

![Facial fat SVF, three references]({{artifact:art_8b7dbc87-fb10-4223-8764-cceadca3c73e}})

![Subcut. abdominal ADSC, three references]({{artifact:art_ca7426ff-8b6b-4c05-ac45-c5fcf463708b}})

![Subcut. gluteofemoral ADSC, three references]({{artifact:art_8bc91062-7305-4c05-b9bf-516f120c05a2}})

![Subcut. abdominal SVF, three references]({{artifact:art_708a97a1-1228-424a-81e7-5bf3486f2b4a}})

![Omental SVF, three references]({{artifact:art_4f8837f2-0f1c-4f43-af25-a80c709da720}})

![Bone marrow MSC, three references]({{artifact:art_0d6b3246-645a-486f-967c-cc1c08b41c8b}})

![Annulus fibrosus, three references]({{artifact:art_66b98bd7-323f-4620-bed3-df6af57fd75d}})

![stage comparison]({{artifact:art_5ca2968b-a7bb-45d2-9c54-1ffb4cdf60ff}})

- **Progenitor** reference: 92–100% unassigned everywhere; progenitor-specific genes are silent in adult cells.
- **Expanded** reference: cultured and fibrous tissues collapse to tNCC (ADSC 83–91%,
  annulus fibrosus 73% of all cells); its markers include activated-MSC genes.
- **iMSC** reference: the only one that passes the neural-crest control and separates tissues.

## A marker decision tree on the unassigned cells

A fixed-threshold tree (DLX → dental / trunk / cranial neural crest; HAND2, WT1, GATA6, IL33, FOXF1 → lateral plate;
SHOX2, OGN, ASPN, PRRX2, CRLF1 → limb; otherwise paraxial) applied to the unassigned cells (`scripts/06`):

![tree on unassigned]({{artifact:art_a7f3b6ba-f5cf-4c3b-b0a4-d5559f6f3ada}})

It recovers dental pulp (84% dental mesenchyme) and calls omentum lateral plate
(59%, via WT1/GATA6/FOXF1, a lineage missing from the iMSC reference). Elsewhere 83–98% of cells fall to the
default leaf (hatched), which has no positive marker. "Paraxial" there means unresolved.

Also tried: up-weighting a curated 28-gene panel ×5 moved bulk adipose MSC and BM-MSC to SM; removing the HOX
module reversed it, so the shift was positional, not germ-layer (`results/weighted_bulk_validation.csv`).

## Reading the result

Origin is one component of a stromal cell's transcriptome, and here not the dominant one. Alongside it the data
show culture state, an activation programme shared by expanded MSCs, positional HOX code and tissue context.
A lineage label assigned from expression alone names one affiliation and ignores the rest.

What would be needed to do better:

- reference lines for missing origins (splanchnic lateral plate; a validated paraxial line);
- matched fresh and cultured cells from the same donors on one platform;
- a more stable readout than steady-state expression, such as chromatin accessibility at lineage enhancers.

## Limitations

- Bulk reference has n = 2 per line, with batch confounded with line.
- Count matrices are as published by each study (different pipelines and annotations); nothing was re-aligned.
- Neighbour pooling makes nearby cells score alike and can blur fine-grained mixing; per-donor numbers are not fully
  independent.
- Orbital and annulus fibrosus controls are single donors. Pulp1 and BM2 were dropped (corrupt downloads).
- Weighted scoring on single cells was run for one dataset only; a fibrosis comparison (GSE299141 skin) has a loader
  in `scripts/datasets.py` but was not analysed.
- Leiden and UMAP are stochastic; re-running from raw data gives close but not identical percentages. Scripts `02`
  and `04` were run dataset by dataset during development, not end to end from a clean checkout.

## Reproduce

```bash
conda env create -f environment.yml && conda activate imsc-origin
# download GEO files as listed in data/README.md
python scripts/01_build_reference.py        # 64 lineage-memory genes
python scripts/02_map_single_cell.py        # QC, Harmony, Leiden, UMAP, scoring
python scripts/03_plot.py                   # UMAP gallery + composition bar
python scripts/04_map_to_intermediates.py expanded
python scripts/04_map_to_intermediates.py progenitor
python scripts/05_plot_stage_comparison.py  # three-reference comparison
python scripts/06_tree_on_unassigned.py     # decision tree on unassigned cells
```

All figures can be redrawn from `results/` with scripts `03` and `05` without downloading raw data.
Step-by-step notes: [docs/WORKFLOW_stage_comparison.md](docs/WORKFLOW_stage_comparison.md); methods text: [docs/methods.md](docs/methods.md).

## Repository layout

```
src/imsc_origin.py        reference, marker selection, pooling, scoring
scripts/01–06             pipeline steps (see Reproduce)
scripts/datasets.py       loaders for the public datasets
results/                  per-cell calls and summary tables
figures/                  UMAPs and summary figures
docs/                     workflow diagram, methods, step-by-step notes
data/README.md            where to download the raw data (not included)
```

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
classification: when a cell is labelled by its lineage, how much of the cell does the label cover?

## License

MIT (see `LICENSE`). Please cite the original datasets.
