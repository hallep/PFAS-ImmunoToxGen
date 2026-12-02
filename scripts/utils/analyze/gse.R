##################################################
# Gene Ontology (GO) Gene Set Enrichment (GSE) Analyses
##################################################

library(clusterProfiler)

# Run Gene Ontology gene set enrichment analysis
run.gse = function(res, chemical, variable, ont = GENE.ONT, alpha = ALPHA) {

    # directory
    if (! dir.exists(GSE.DIR)) {
        dir.create(GSE.DIR, recursive = TRUE)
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
    gse.rds = sprintf("%s/gseGO_%s_%s.rds", GSE.DIR, chemical, variable)
    saveRDS(gse, file = gse.rds)
    cat(sprintf("\n * Results (rds): %s\n", gse.rds))
}
