##################################################
# KEGG pathway Over-Representation Analyses (ORAs)
##################################################

library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)

# Run KEGG pathway over-representation analysis
run.kegg = function(res, degs, chemical, variable, out.dir, alpha = 0.05, q.thresh = 0.20) {

    if (nrow(degs[degs$log2FoldChange > 0, ]) == 0) {
        return()
    }

    # directory
    if (! dir.exists(out.dir)) {
        dir.create(out.dir, recursive = TRUE)
    }

    # Up-regulated genes
    genes = mapIds(
        org.Hs.eg.db,
        keys = degs[degs$log2FoldChange > 0, "ensembl.id"],
        column = "ENTREZID",
        keytype = "ENSEMBL",
        multiVals = "first"
    )

    # All genes
    bkgd = mapIds(
        org.Hs.eg.db,
        keys = res$ensembl.id,
        column = "ENTREZID",
        keytype = "ENSEMBL",
        multiVals = "first"
    )

    # Run over-representation analysis
    cat("\n--- Running KEGG Over-Representation Analysis ---\n")

    ora = enrichKEGG(
        gene = genes,
        universe = bkgd,
        organism = "hsa",
        keyType = "ncbi-geneid",
        pvalueCutoff = alpha,
        pAdjustMethod = "BH",
        qvalueCutoff = q.thresh,
        minGSSize = 10,
        maxGSSize = 500
    )

    # save
    ora.rds = sprintf("%s/KEGG_%s_%s.rds", out.dir, chemical, variable)
    saveRDS(ora, file = ora.rds)
    cat(sprintf("\n * Results (rds): %s\n", ora.rds))

    ora.tsv = sprintf("%s/KEGG_%s_%s.tsv", out.dir, chemical, variable)
    write.table(as.data.frame(ora), file = ora.tsv, quote = FALSE, row.names = FALSE)
    cat(sprintf(" * Results (tsv): %s\n", ora.tsv))
}
