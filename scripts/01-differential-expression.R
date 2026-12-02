##################################################
# Process transcriptomics data
#   1. Differential gene expression (DGE) analysis
#   2. Gene set enrichment (GSE) analysis 
##################################################

library(dplyr)
library(GEOquery)

# Project Directory
library(this.path)
script.dir = this.dir()

# Helper Functions
source(paste(script.dir, "utils", "constants.R", sep = "/"))
source(paste(script.dir, "utils", "paths.R", sep = "/"))
source(paste(script.dir, "utils", "format.R", sep = "/"))

source(paste(script.dir, "utils", "analyze", "dge.R", sep = "/"))
source(paste(script.dir, "utils", "process", "results.R", sep = "/"))
source(paste(script.dir, "utils", "process", "significant.R", sep = "/"))

# ===== Download Data ===== #

# Metadata
meta.file = paste(DATA.DIR, "GSE313992_series_matrix.txt.gz", sep = "/")
geo = getGEO(filename = meta.file)
series = pData(geo)

meta.all = data.frame(
    name = series$title,
    library = sub("^Library name: ", "", series$description),
    geo.sample = series$geo_accession,
    treatment = series[, "treatment:ch1"],
    conc = as.numeric(series[, "concentration:ch1"]),
    time = as.numeric(series[, "time:ch1"]),
    rep = factor(series[, "replicate:ch1"])
) |> mutate(chem = recode_values(
    treatment,
    "DMSO" ~ "PFOS",
    "PFESA-BP2" ~ "PFESA.BP2",
    "PFESA-BP1" ~ "PFESA.BP1",
    "Branched ADONA" ~ "DOPFLCA",
    "8:2_Cl-PFESA" ~ "8.2.Cl.PFESA",
    default = treatment
))
meta.all$chem = factor(meta.all$chem)
rownames(meta.all) = meta.all$library

# Read counts
cnts.file = paste(DATA.DIR, "GSE313992_count_matrix.txt.gz", sep = "/")
cts.all = read.table(cnts.file, header = TRUE, row.names = 1)

# ===== Analyze ===== #

for (chem in CHEMICALS) {
    run.dge(cts.all, meta.all, chemical = chem, continuous = TRUE)
    run.dge(cts.all, meta.all, chemical = chem, continuous = FALSE)
}
