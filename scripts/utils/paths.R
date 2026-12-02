##################################################
# File paths
##################################################

library(this.path)
utils.dir = this.dir()
scripts.dir = dirname(utils.dir)

# Project/repository directory
PROJECT.DIR = dirname(script.dir)

# Raw data directory
DATA.DIR = paste(PROJECT.DIR, "dataset", sep = "/")

# Data analysis directory
ANALYSIS.DIR = paste(PROJECT.DIR, "analysis", sep = "/")

# ===== Raw Outputs ===== #

# Raw software outputs
RESULTS.DIR = paste(ANALYSIS.DIR, "results", sep = "/")

# DESeq2 outputs
DES.DIR = paste(RESULTS.DIR, "deseq2_out", sep = "/")

# Gene Ontology gene set enrichment analysis outputs
GSE.DIR = paste(RESULTS.DIR, "gse_GO_out", sep = "/")

# KEGG pathway over-representation analysis outputs
KEGG.DIR = paste(RESULTS.DIR, "KEGG_ora_out", sep = "/")

# ===== Visualization ===== #

# Figures, charts
VISUALIZE.DIR = paste(ANALYSIS.DIR, "visualize", sep = "/")

# DESeq2 volcano plots
VOLCANO.DIR = paste(VISUALIZE.DIR, "dge_volcano", sep = "/")

# GSEA dot plots
DOTPLOT.DIR = paste(VISUALIZE.DIR, "gse_dotplot", sep = "/")

# KEGG pathway bar charts
BARCHART.DIR = paste(VISUALIZE.DIR, "kegg_barchart", sep = "/")

# Intersection Venn diagrams and UpSet plots
VENN.DIR = paste(VISUALIZE.DIR, "intersect_degs", sep = "/")

# ===== Processed Data ===== #

# Processed data
PROCESSED.DIR = paste(ANALYSIS.DIR, "processed", sep = "/")

# Differentially-expressed genes
DEG.DIR = paste(PROCESSED.DIR, "degs", sep = "/")

# Tables, summary numbers
SUMMARY.DIR = paste(PROCESSED.DIR, "summary", sep = "/")

# DEGs with consistent regulation across chemicals
CONSISTENT.DIR = paste(PROCESSED.DIR, "consistent", sep = "/")

# DEG intersection sizes
INTERSECT.DIR = paste(PROCESSED.DIR, "intersects", sep = "/")
