library(ggplot2)
library(EnhancedVolcano)

library(clusterProfiler)
library(enrichplot)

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
