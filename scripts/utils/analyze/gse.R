##################################################
# Gene Set Enrichment (GSE) Analyses
##################################################

library(dplyr)
library(ggplot2)

library(clusterProfiler)
library(enrichplot)

# Draw dot plot for GSE analysis results
plot.gse = function(gse, dotplot.png, chemical = "", variable = "") {
    
    # directory
    if (! dir.exists(dirname(dotplot.png))) {
        dir.create(dirname(dotplot.png), recursive = TRUE)
    }

    # split by ontology
    gse.sub = gse
    gse.sub@result = gse@result |>
        mutate(ontology = recode_values(
            ONTOLOGY,
            "BP" ~ "Biological Process",
            "MF" ~ "Molecular Function",
            "CC" ~ "Cellular Component"
        )) |>
        mutate(sign = ifelse(NES > 0, "Activated", "Suppressed")) |>
        group_by(ontology, sign) |>
        arrange(p.adjust) |>
        slice_head(n = 5) |>
        ungroup()

    # figure width
    nc = gse.sub@result |> dplyr::count(sign)
    w = 4 + (3 * nrow(nc))

    # figure height
    nr = gse.sub@result |> 
        dplyr::count(ontology, sign) |>
        group_by(ontology) |>
        summarize(nmax = max(n))
    h = 0.7 * sum(nr$nmax)

    # file
    cat(sprintf("\n--- Drawing dotplot ---\n%s\n", dotplot.png))
    png(dotplot.png, width = w, height = h, units = "in", res = 1024)

    # draw dotplot
    dp = dotplot(
        gse.sub,
        color = "p.adjust",
        showCategory = nrow(gse.sub@result),
        font.size = 8,
        label_format = 40
    ) + facet_grid(
        ontology ~ sign, 
        scales = "free_y",
        space = "free_y"
    ) + theme_bw() + theme(
        plot.title = element_text(size = 18, face = "bold", color = "black"),
        plot.subtitle = element_text(size = 14, face = "italic", color = "black"),
        strip.background = element_rect(fill = "white", color = "white"),
        strip.text = element_text(color = "black", face = "bold")
    ) + labs(
        title = chem.name(chemical),
        subtitle = variable.desc(chemical, variable),
        x = "Expression Ratio",
        size = "Gene Count"
    ) + guides(
        fill = guide_colorbar(title = "Adjusted P", order = 1),
        size = guide_legend(order = 2)
    )

    # save
    print(dp)
    dev.off()
}

# Run gene set enrichment analysis
run.gse = function(res, chemical, variable, out.dir, dotplot.dir, ont = "all", alpha = 0.05) {

    # directory
    if (! dir.exists(out.dir)) {
        dir.create(out.dir, recursive = TRUE)
    }

    genes = res$log2FoldChange
    names(genes) = rownames(res)

    # Run GSE analysis
    gse.rds = sprintf("%s/gseGO_%s_%s.rds", out.dir, chemical, variable)
    gse.tsv = sprintf("%s/gseGO_%s_%s.tsv", out.dir, chemical, variable)
    cat(sprintf("\n--- Running Gene Set Enrichment Analysis ---\n%s\n%s\n", gse.rds, gse.tsv))
    
    gse = gseGO(
        geneList = sort(genes, decreasing = TRUE),
        ont = ont,
        keyType = "ENSEMBL",
        pvalueCutoff = alpha,
        OrgDb = "org.Hs.eg.db",
        pAdjustMethod = "BH"
    )

    # save
    saveRDS(gse, file = gse.rds)
    gse.df = as.data.frame(gse)
    write.table(gse.df, file = gse.tsv, quote = FALSE, row.names = FALSE)

    # Visualize
    if (nrow(gse) > 0) {
        dotplot.png = sprintf("%s/gseGO_dotplot_%s_%s.png", dotplot.dir, chemical, variable)
        plot.gse(gse, dotplot.png = dotplot.png, chemical=chemical, variable=variable)
    } 
}
