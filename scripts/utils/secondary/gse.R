##################################################
# Gene Ontology (GO) Gene Set Enrichment (GSE) Analyses
##################################################

library(clusterProfiler)

# Run Gene Ontology gene set enrichment analysis
run.gse = function(res, chemical, variable, out.dir, ont = "all", alpha = 0.05) {

    # directory
    if (! dir.exists(out.dir)) {
        dir.create(out.dir, recursive = TRUE)
    }

    genes = res$log2FoldChange
    names(genes) = rownames(res)

    # Run GSE analysis
    cat("\n--- Running Gene Set Enrichment Analysis ---\n")
    
    gse = gseGO(
        geneList = sort(genes, decreasing = TRUE),
        ont = ont,
        keyType = "ENSEMBL",
        pvalueCutoff = alpha,
        OrgDb = "org.Hs.eg.db",
        pAdjustMethod = "BH"
    )

    # save
    gse.rds = sprintf("%s/gseGO_%s_%s.rds", out.dir, chemical, variable)
    saveRDS(gse, file = gse.rds)
    cat(sprintf("\n * Results (rds): %s\n", gse.rds))

    gse.tsv = sprintf("%s/gseGO_%s_%s.tsv", out.dir, chemical, variable)
    write.table(as.data.frame(gse), file = gse.tsv, quote = FALSE, row.names = FALSE)
    cat(sprintf(" * Results (tsv): %s\n", gse.tsv))
}
