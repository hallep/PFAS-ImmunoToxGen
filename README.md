# PFAS Immunotoxicogenomics

## Description
The goal of this project is to investigate the effects of three PFAS chemicals (PFOA, PFOS, PFHpS) on the transcriptome of PMA-differentiated THP-1 macrophages. For each chemical, three concentrations (with controls) were applied (see below) for three different durations (24 hr, 48 hr, 72 hr).

| Chemical | Full Name                     | CAS Number | Low (uM) | Medium (uM) | High (uM) |
| :---:    | :---:                         | :---:      | :---:    | :---:       | :---:     | 
| PFOA     | Perfluorooctanoic acid        | 335-67-1   | 100      | 250         | 400       |
| PFOS     | Perfluorooctanesulfonic acid  | 1763-23-1  | 300      | 400         | 500       |
| PFHpS    | Perfluoroheptanesulfonic acid | 375-92-8   | 400      | 550         | 700       |

### Data Source
The RNA-seq data used was published with "AOP-Based Analysis of Curated Transcriptomic Data Reveals a Context-Dependent Core Mechanism of PFAS-Induced Liver Steatosis" (D'Alessandro et al. 2026; https://doi.org/10.1021/acs.est.6c02707) and obtained from the Gene Expression Omnibus (accession GSE313992).

Data was downloaded from GEO:
* Read counts: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/suppl/GSE313992_count_matrix.txt.gz
* Metadata: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/matrix/GSE313992_series_matrix.txt.gz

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

Rscript scripts/01-differential-expression.R
Rscript scripts/02-gene-ontology.R
Rscript scripts/03-KEGG-pathway.R
```

5. Plot analysis results
```
Rscript scripts/04-visualize.R
```

6. Process results
```
Rscript scripts/05-count.degs.R
Rscript scripts/06-top-degs.R
Rscript scripts/07-intersection.R
```

## Contents

*Differential Gene Expression Analysis*
* DESeq2 results are stored in `analysis/deseq2_out`
* Significant, differentially-expressed genes are stored in `analysis/degs`
* Volcano plots showing p-value and fold-change distributions are in `analysis/visualize/dge_volcano`
* Overlap Venn diagrams are in `analysis/visualize/intersect`

*Gene Set Enrichment Analysis*
* Gene Ontology gene set enrichment analysis results are in `analysis/gse_GO_out`
* Dot plots from GSE analyses are in `analysis/visualize/gse_dotplot`

*Pathway Over-Representation Analysis*
* KEGG pathway over-repesentation analysis results are in `analysis/KEGG_ora_out`
* Bar charts from KEGG analyses are in `analysis/visualize/kegg_barchart`

*Other*
* DGE counts and the top DGEs are in `analysis/summarize`
* DGE Venn diagrams and upset plots are in `analysis/visualize/intersect_degs`

