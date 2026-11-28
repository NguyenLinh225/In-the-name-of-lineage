# Methods: projecting single-cell data onto the iMSC lineage reference

## 1. Reference and lineage-memory genes
Bulk RNA-seq of the five iPSC-derived MSC lines (cNCC, tNCC, SM, LPM, Limb; GSE310465, 2 replicates each) was CPM-normalised and log2(CPM+1)-transformed. The dataset also contains each lineage's expanded progenitor stage. A gene was kept as a "lineage-memory" marker for an origin group (neural crest = cNCC+tNCC; paraxial = SM; lateral plate = LPM+Limb) if it met two conditions:
- expression in every member line was at least 1 log2 unit higher than in every non-member line, at **both** the expanded-progenitor and the iMSC stage;
- mean expression in the iMSC was at least 2 log2(CPM+1).

HOX genes were removed so that positional (antero-posterior) identity could not drive the calls. The final set is 64 genes: 28 neural crest, 29 paraxial, 7 lateral plate.

## 2. Single-cell datasets
Public scRNA-seq datasets (dental pulp GSE164157; orbital fibroblasts GSE174139; facial fat GSE267777; subcutaneous ADSC GSE209618; subcutaneous and omental SVF GSE129363; bone-marrow MSC GSE200161; annulus fibrosus GSE229711) were processed in scanpy:
- QC: >500 genes per cell, <20% mitochondrial reads;
- library-size normalisation, 2,000 highly variable genes, PCA;
- Harmony integration across donors, Leiden clustering, UMAP.

Mesenchymal/stromal clusters (DCN+ LUM+, PECAM1−, PTPRC−, MSLN−) were retained for scoring. All other cells are shown in grey.

## 3. Depth matching
Single cells detect far fewer genes than the bulk reference. To compensate, each cell's counts were summed with those of its k nearest neighbours in Harmony space, with k chosen per dataset (1–60) so that the median pooled profile detected ~4,800 genes. Cells are still scored and plotted individually.

## 4. Per-cell assignment
For each cell, the Spearman rank correlation was computed between its marker-gene profile and each of the five iMSC lines. Within each origin group, the group score was the best line in that group. Assignment rules:
- the cell was assigned to the top group if it exceeded the runner-up by ≥0.05;
- otherwise it was labelled "Unassigned";
- cells detecting <10 marker genes were labelled "low signal".

The assigned cell was then coloured by its single best-matching iMSC line.

## 5. Robustness filter
Four markers are also adipogenesis-linked (EBF1, MEDAG, CYGB, SORBS3). Every cell was re-scored without them, and only cells whose call was identical in both runs were kept. The fraction of cells passing this filter is reported as "call reproducibility".

## 6. Validation
- **Bulk check:** passing the bulk iMSC samples and dental-pulp MSC through the same scorer returned the correct lineage.
- **Single-cell positive control:** dental-pulp mesenchyme (cranial neural crest by lineage tracing) gave cNCC/tNCC for 92% of assigned cells, consistently in all 4 donors. The 7% SM calls in this tissue are taken as the background mis-assignment rate.

## 7. Limitations
- Absolute correlations are low (median r ~0.1–0.4); calls rest on the ranking between lines, not on the magnitude.
- 34–77% of cells remain unassigned.
- The reference lacks splanchnic (visceral) lateral plate, so omental fat cannot map correctly.
- Paraxial (SM) assignment has not been validated: annulus fibrosus, a sclerotome-derived tissue, mapped mainly to Limb.
- Neighbour pooling can blur fine-grained mixing between origins.
