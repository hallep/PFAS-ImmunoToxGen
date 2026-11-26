library(dplyr)

library(GEOquery)
library(DESeq2)

library(AnnotationDbi)
library(org.Hs.eg.db)

library(ggplot2)
library(EnhancedVolcano)
library(clusterProfiler)
library(enrichplot)

# Project Directory
library(this.path)
proj.dir = this.dir()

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

# Draw volcano plot for DGE analysis results
draw.volcano = function(res, chemical, variable, alpha = 0.05, fc.thresh = 1.5) {
    ngenes = format(nrow(res), big.mark = ",", scientific = FALSE, trim = TRUE)
    chem.name = switch(
        chemical,
        PFOA = "Perfluorooctanoic acid",
        PFOS = "Perfluorooctanesulfonic acid",
        PFHpS = "Perfluoroheptanesulfonic acid"
    )
    chem.conc = switch(
        chemical,
        PFOA = "100 uM, 250 uM, 400 uM",
        PFOS = "300 uM, 400 uM, 500 uM",
        PFHpS = "400 uM, 550 uM, 700 uM"        
    )
    metric = switch(
        variable,
        conc = paste("Concentration:", chem.conc),
        time = "Exposure Duration: 24 h, 48 h, 72 h",
        conc.time = "Concentration & Duration"
    )

    # File
    volcano.png = sprintf("%s/volcano_%s_%s.png", volcano.dir, chemical, variable)
    cat(sprintf("\n--- Drawing volcano ---\n%s\n", volcano.png))
    png(volcano.png, width=10, height = 7, units = "in", res = 512)

    # Volcano
    ev = EnhancedVolcano(
        res, lab = rownames(res), x = "log2FoldChange", y = "padj",
        xlab = bquote(~ Log[2] ~ "Fold Change"),
        ylab = bquote(~ -Log[10] ~ italic(P)),
        title = sprintf("%s (%s)", chem.name, chemical), 
        subtitle = bquote(italic(.(metric))),
        caption = bquote(italic(n) ~ "=" ~ .(ngenes) ~ "genes"),
        pCutoff =  alpha,
        FCcutoff = log2(fc.thresh),
        legendPosition = "none",
        labSize = 0.0
    )

    # Save
    print(ev)
    dev.off()
}

# Run gene set enrichment analysis
run.gsea = function(res, chemical, variable, ont = "all", alpha = 0.05) {
    genes = res$log2FoldChange
    names(genes) = rownames(res)

    # Run GSEA
    gse.tsv = sprintf("%s/gseGO_%s_%s.tsv", gsea.dir, chemical, variable)
    cat(sprintf("\n--- Running Gene Set Enrichment Analysis ---\n%s\n", gse.tsv))
    
    gse = gseGO(
        geneList = sort(genes, decreasing = TRUE),
        ont = ont,
        keyType = "ENSEMBL",
        pvalueCutoff = alpha,
        OrgDb = "org.Hs.eg.db",
        pAdjustMethod = "BH"
    )

    # save
    gse.df = as.data.frame(gse)
    write.table(gse.df, file = gse.tsv, quote = FALSE, row.names = FALSE)

    # Visualize
    if (nrow(gse.df) > 0) {
        dotplot.png = sprintf("%s/gseGO_dotplot_%s_%s.png", dotplot.dir, chemical, variable)
        cat(sprintf("\n--- Drawing dotplot ---\n%s\n", dotplot.png))
        png(dotplot.png, width=7, height = 7, units = "in", res = 1024)

        # draw dotplot
        dp = dotplot(
            gse, 
            showCategory = 10, 
            split = ".sign", 
            font.size = 6
        ) + facet_grid(. ~ .sign)

        # save
        print(dp)
        dev.off()
    } 
}

# Get results and add gene names
get.results = function(des, chemical, variable) {
    res.all = results(des, name = variable)
    res = as.data.frame(res.all[complete.cases(res.all), ])
    res$ensemble.id = rownames(res)

    # gene names
    res$gene = mapIds(
        org.Hs.eg.db,
        keys = rownames(res),
        column = "SYMBOL",
        keytype = "ENSEMBL",
        multiVals = function(x) {paste(x, collapse = ",")}
    )
    res = res[, c(7, 8, 1:6)]

    # save
    res.file = sprintf("%s/deseq2_results_%s_%s.tsv", dge.dir, chemical, variable)
    write.table(res, res.file, quote = FALSE, sep = "\t", row.names = FALSE)

    return(res)
}

# Process results for variable
process.results = function(des, chemical, variable, alpha = 0.05, fc.thresh = 1.5, ont = "all") {
    res = get.results(des, chemical, variable)
    res[(res$padj < alpha) & (abs(res$log2FoldChange) > log2(fc.thresh)), ]

    draw.volcano(res, chemical, variable, alpha = alpha, fc.thresh = fc.thresh)
    run.gsea(res, chemical, variable, ont = ont, alpha = alpha)
}

# Analyze chemical of interest
analyze.chemical = function(chemical, continuous, alpha = 0.05, fc.thresh = 1.5, ont = "all") {
    print(cat(
        sprintf("\n########## %s ##########", chemical),
        sprintf(" - Continuous: %s", continuous),
        sprintf(" - Significance: p < %.2f, log2FC < log2(%.1f)", alpha, fc.thresh),
        sprintf(" - Gene Ontology: %s\n", ont),
        sep = "\n"
    ))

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
