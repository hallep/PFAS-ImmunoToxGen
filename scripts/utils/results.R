library(DESeq2)

library(AnnotationDbi)
library(org.Hs.eg.db)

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
