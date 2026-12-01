##################################################
# Process DGE analysis results
#   1. Extract results
#   2. Get gene names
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
    saveRDS(res, file = res.rds)
    cat(sprintf("\n * Results (rds): %s\n", res.rds))

    res.tsv = sprintf("%s/deseq2_results_%s_%s.tsv", out.dir, chemical, variable)
    write.table(res, res.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
    cat(sprintf(" * Results (tsv): %s\n", res.tsv))

    return(res)
}

# Process DGE results for variable
process.results = function(des, chemical, variable, proj.dir, alpha = 0.05, fc.thresh = 1.5) {

    cat(sprintf("\n===== %s: %s =====\n", chemical, variable))

    # Results
    dge.dir = paste(proj.dir, "analysis", "deseq2_out", sep = "/")
    res = get.results(des, chemical, variable, out.dir = dge.dir)

    # Significant DEGs
    sig.dir = paste(proj.dir, "analysis", "degs", sep = "/")
    degs = get.significant(res, chemical, variable, out.dir = sig.dir, 
                           alpha = alpha, fc.thresh = fc.thresh)
}
