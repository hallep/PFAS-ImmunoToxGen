##################################################
# Run differential gene expression analyses 
##################################################

library(dplyr)

library(GEOquery)
library(DESeq2)

# Project Directory
library(this.path)
proj.dir = dir(this.dir())

# Output Directories
dge.dir = paste(proj.dir, "analysis", "deseq2_out", sep = "/")
volcano.dir = paste(proj.dir, "analysis", "visualize", "volcano", sep = "/")
gsea.dir = paste(proj.dir, "analysis", "gsea_GO", sep = "/")
dotplot.dir = paste(proj.dir, "analysis", "visualize", "gsea", sep = "/")

for (out.dir in c(dge.dir, volcano.dir, gsea.dir, dotplot.dir)) {
    if (! dir.exists(out.dir)) {
        dir.create(out.dir, recursive = TRUE)
    }
}

# Helper Functions
source(paste(proj.dir, "scripts", "utils", "results.R", sep = "/"))
source(paste(proj.dir, "scripts", "utils", "visualize.R", sep = "/"))

# ===== Download Data ===== #

# Metadata
meta.file = paste(proj.dir, "dataset/GSE313992_series_matrix.txt.gz", sep = "/")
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
cnts.file = paste(proj.dir, "dataset/GSE313992_count_matrix.txt.gz", sep = "/")
cts.all = read.table(cnts.file, header = TRUE, row.names = 1)

# ===== Analyze ===== #

# Analyze chemical of interest
analyze.chemical = function(chemical, continuous, alpha = 0.05, fc.thresh = 1.5, ont = "all") {
    cat(sprintf("\n########## %s ##########", chemical),
        sprintf(" - Continuous: %s", continuous),
        sprintf(" - Significance: p < %.2f, log2FC < log2(%.1f)", alpha, fc.thresh),
        sprintf(" - Gene Ontology: %s\n", ont),
        sep = "\n")

    # Dataset
    meta = meta.all[meta.all$chem == chemical, ]
    cnts = cts.all[, rownames(meta)]
    if (continuous) {
        meta$conc = scale(meta$conc)
        meta$time = scale(meta$time)

        dds.raw = DESeqDataSetFromMatrix(
            countData = cnts, colData = meta, 
            design = ~ conc + time + conc * time
        )
    } else {
        meta$conc = factor(meta$conc)
        meta$time = factor(meta$time)

        dds.raw = DESeqDataSetFromMatrix(
            countData = cnts, colData = meta, 
            design = ~ conc + time
        )
    }

    # filter
    keep = rowSums(counts(dds.raw) >= 10) >= 3
    dds = dds.raw[keep, ]

    # Analyze
    des = DESeq(dds)
    print(resultsNames(des))

    # Results
    comparisons = resultsNames(des)[resultsNames(des) != "Intercept"]
    for (compare in comparisons) {
        cat(sprintf("\n=====\nProcessing results for: %s\n=====\n", compare))
        process.results(des, chemical, compare, alpha = alpha, fc.thresh = fc.thresh, ont = ont)
    }
}

# Continuous
analyze.chemical(chemical = "PFOS", continuous = TRUE)
analyze.chemical(chemical = "PFOA", continuous = TRUE)
analyze.chemical(chemical = "PFHpS", continuous = TRUE)

# Discrete (factors)
analyze.chemical(chemical = "PFOS", continuous = FALSE)
analyze.chemical(chemical = "PFOA", continuous = FALSE)
analyze.chemical(chemical = "PFHpS", continuous = FALSE)
