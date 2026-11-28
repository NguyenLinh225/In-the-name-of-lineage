# Input data

Raw data are **not** included in the repository because of their size. Download them from GEO and place them as shown below. All URLs are under `https://ftp.ncbi.nlm.nih.gov/geo/`.

```
data/
├── GSE310465_raw_counts.txt.gz                      series/GSE310nnn/GSE310465/suppl/
├── GSE164157/  Pulp{2,3,4,5}_{barcodes,genes}.tsv.gz, Pulp{2..5}_matrix.mtx.gz
│               samples/GSM4998nnn/GSM499845{8,9}, GSM49984{60,61}/suppl/  (drop the GSM prefix from file names)
├── GSE174139/  PR0_raw_feature_bc_matrix.h5          samples/GSM5287nnn/GSM5287849/suppl/
├── GSE267777/  {SYC1,WYZ,ZCZF3}/{matrix.mtx,genes.tsv,barcodes.tsv}
│               samples/GSM8278nnn/GSM827860{8,9}, GSM8278610/suppl/*_EmptyDrops_CR_matrix.tar.gz (untar)
├── GSE209618/  EIF1_EIF2_chip{1,2}_*, EIF3_EIF4_chip{3,4}_*  (count_matrix.txt.gz + well_list.txt.gz)
│               samples/GSM6380nnn/GSM638074{4,5}/suppl/
├── GSE129363/  GSE129363_Discovery_Cohort_{matrix.mtx,genes.tsv,barcodes.tsv,CellAnnotation.txt}.gz
│               series/GSE129nnn/GSE129363/suppl/
├── GSE200161/  BM1_gene_counts.csv.gz, BM3_gene_counts.csv.gz
│               samples/GSM6016nnn/GSM6016323, GSM6016325/suppl/
└── GSE229711/  AF_SP22_001_{barcodes,features}.tsv.gz, AF_SP22_001_matrix.mtx.gz
                samples/GSM7173nnn/GSM7173750/suppl/
```

Example:

```bash
mkdir -p data/GSE164157 && cd data/GSE164157
for g in "GSM4998458 Pulp2" "GSM4998459 Pulp3" "GSM4998460 Pulp4" "GSM4998461 Pulp5"; do set -- $g
  for f in barcodes.tsv.gz genes.tsv.gz matrix.mtx.gz; do
    curl -C - --retry 5 -o "${2}_$f" "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4998nnn/$1/suppl/${1}_${2}_$f"
  done
done
```

GEO FTP can be slow or drop connections. Use `curl -C - --retry 5` so interrupted downloads resume, and check archives with `gzip -t`.

The per-cell results in `results/` already let you redraw every figure with `scripts/03_plot.py`, without downloading the raw data.
