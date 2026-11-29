##################################################
# Processing DGE analysis results
##################################################

library(DESeq2)

library(AnnotationDbi)
library(org.Hs.eg.db)

# Get significant DGE results
get.significant = function(res, alpha = 0.05, fc.thresh = 1.5, deg.tsv = NA) {

    cat(sprintf("\n--- Identifying significant DEGs ---\n%s\n", deg.tsv))

    # filter + sort
    degs = res[(res$padj < alpha) & (abs(res$log2FoldChange) > log2(fc.thresh)), ]
    degs = degs[order(degs$log2FoldChange, decreasing = TRUE), ]

    # save
    if (!is.na(deg.tsv)) {

        # directory
        if (! dir.exists(dirname(deg.tsv))) {
            dir.create(dirname(deg.tsv), recursive = TRUE)
        }

        write.table(degs, deg.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
    }

    return(degs)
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
    res$gene = mapIds(
        org.Hs.eg.db,
        keys = rownames(res),
        column = "SYMBOL",
        keytype = "ENSEMBL",
        multiVals = function(x) {paste(x, collapse = ",")}
    )
    res = res[, c(7, 8, 1:6)]

    # save
    res.tsv = sprintf("%s/deseq2_results_%s_%s.tsv", out.dir, chemical, variable)
    cat(sprintf("\n--- Extracting DESeq2 results ---\n%s\n", res.tsv))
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
