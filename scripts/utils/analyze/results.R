##################################################
# Processing DGE analysis results
##################################################

library(DESeq2)

library(AnnotationDbi)
library(org.Hs.eg.db)
library(EnsDb.Hsapiens.v86)
library(EnsDb.Hsapiens.v75)

library(dplyr)

# Get ensembl ID to gene name mapping
get.mapped = function(res, database, key, col = "SYMBOL", multiVals = "first") {
    return(mapIds(
        x = database,
        keys = rownames(res),
        column = col,
        keytype = key,
        multiVals = multiVals
    ))
}

# Get DGE results + add gene names
get.results = function(des, chemical, variable, out.dir) {

    # directory
    if (! dir.exists(out.dir)) {
        dir.create(out.dir, recursive = TRUE)
    }

    # results
    res.all = results(des, name = variable)
    res = as.data.frame(res.all[complete.cases(res.all), ])
    res$ensembl.id = rownames(res)

    # gene names
    res$gene = coalesce(
        get.mapped(res, org.Hs.eg.db, key = "ENSEMBL", 
                   multiVals = function(x) {paste(x, collapse = ",")}),
        get.mapped(res, EnsDb.Hsapiens.v86, key = "GENEID"),
        get.mapped(res, EnsDb.Hsapiens.v75, key = "GENEID")
    )

    res = res[, c(7, 8, 1:6)]

    # save
    res.rds = sprintf("%s/deseq2_results_%s_%s.rds", out.dir, chemical, variable)
    res.tsv = sprintf("%s/deseq2_results_%s_%s.tsv", out.dir, chemical, variable)
    cat(sprintf("\n--- Extracting DESeq2 results ---\n%s\n%s\n", res.rds, res.tsv))
    saveRDS(res, file = res.rds)
    write.table(res, res.tsv, quote = FALSE, sep = "\t", row.names = FALSE)

    return(res)
}

# Process DGE results for variable
process.results = function(des, chemical, variable, proj.dir, alpha = 0.05, fc.thresh = 1.5, ont = "all") {

    cat(sprintf("\n=====\nProcessing results for: %s\n=====\n", variable))

    # Results
    dge.dir = paste(proj.dir, "analysis", "deseq2_out", sep = "/")
    res = get.results(des, chemical, variable, out.dir = dge.dir)

    # Significant DEGs
    deg.dir = paste(proj.dir, "analysis", "degs", sep = "/")
    deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", deg.dir, chemical, variable)
    get.significant(res, deg.tsv = deg.tsv)
    
    # Volcano plot
    volcano.dir = paste(proj.dir, "analysis", "visualize", "dge_volcano", sep = "/")
    draw.volcano(res, chemical, variable, out.dir = volcano.dir, alpha = alpha, fc.thresh = fc.thresh)

    # Gene set enrichment
    gse.dir = paste(proj.dir, "analysis", "gse_GO_out", sep = "/")
    dotplot.dir = paste(proj.dir, "analysis", "visualize", "gse_dotplot", sep = "/")
    run.gse(res, chemical, variable, out.dir = gse.dir, 
            dotplot.dir = dotplot.dir, ont = ont, alpha = alpha)
}
