# PFAS Immunotoxicogenomics

## Description
The goal of this project is to investigate the effects of three PFAS chemicals (PFOA, PFOS, PFHpS) on the transcriptome of PMA-differentiated THP-1 macrophages. For each chemical, three concentrations were applied (see below) for three different durations (24 h, 48 h, 72 h).

| Chemical | Full Name                     | CAS Number | Low (uM) | Medium (uM) | High (uM) |
| :---:    | :---:                         | :---:      | :---:    | :---:       | :---:     | 
| PFOA     | Perfluorooctanoic acid        | 335-67-1   | 100      | 250         | 400       |
| PFOS     | Perfluorooctanesulfonic acid  | 1763-23-1  | 300      | 400         | 500       |
| PFHpS    | Perfluoroheptanesulfonic acid | 375-92-8   | 400      | 550         | 700       |

### Data Source
The RNA-seq data used was published with "AOP-Based Analysis of Curated Transcriptomic Data Reveals a Context-Dependent Core Mechanism of PFAS-Induced Liver Steatosis" (D'Alessandro et al. 2026; https://doi.org/10.1021/acs.est.6c02707) and obtained from the Gene Expression Omnibus (accession GSE313992).

## Contents
### Data
Data was downloaded from GEO:
* Read counts: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/suppl/GSE313992_count_matrix.txt.gz
* Metadata: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/matrix/GSE313992_series_matrix.txt.gz

`00-setup.sh` downloads and deposites data into `datasets/`

### Analyses
Results in `analysis/` were generated using R scripts in `scripts/`:
* Initial differential gene expression analyses (`scripts/dge.R`):
    * DESeq2 results are stored in `analysis/deseq2_out/`
    * Volcano plots showing p-value and fold-change distributions are in `analysis/visualize/volcano`
    * Gene Ontology gene set enrichment analyses are in `analysis/gsea_GO`
    * Dot plots from GSEAs are in `analysis/visualize/gsea/`

### Environment
The Conda environment used for all analyses is defined in `immunotoxgen.yaml`

## Usage

### Set-up
```
git clone https://github.com/hallep/PFAS-ImmunoToxGen.git
cd PFAS-ImmunoToxGen
conda create -f immunotoxgen.yaml
scripts/00-setup.sh
```

1. Clone repository
2. Set up environment
3. Download data

### Analyses
Run all analyses:
```
conda activate immunotoxgen
./run.sh
```

Otherwise:

4. Run differential gene expression analyses
```
conda activate immunotoxgen
Rscript scripts/01-dge.R
```
