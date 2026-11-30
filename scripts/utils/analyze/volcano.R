##################################################
# Visualizing DGE analysis results as volcano plots
##################################################

library(ggplot2)
library(EnhancedVolcano)

# Draw volcano plot for DGE analysis results
draw.volcano = function(res, chemical, variable, out.dir, alpha = 0.05, fc.thresh = 1.5) {

    # directory
    if (! dir.exists(out.dir)) {
        dir.create(out.dir, recursive = TRUE)
    }

    # labels
    ngenes = format(nrow(res), big.mark = ",", scientific = FALSE, trim = TRUE)
    title = chem.name(chemical)
    subtitle = variable.desc(chemical, variable)
    
    # file
    volcano.png = sprintf("%s/volcano_%s_%s.png", out.dir, chemical, variable)
    cat(sprintf("\n--- Drawing volcano ---\n%s\n", volcano.png))
    png(volcano.png, width = 10, height = 7, units = "in", res = 512)

    # volcano plot
    ev = EnhancedVolcano(
        res, lab = rownames(res), x = "log2FoldChange", y = "padj",
        xlab = bquote(~ Log[2] ~ "Fold Change"),
        ylab = bquote(~ -Log[10] ~ italic(P)),
        title = title, 
        subtitle = bquote(italic(.(subtitle))),
        caption = bquote(italic(n) ~ "=" ~ .(ngenes) ~ "genes"),
        pCutoff =  alpha,
        FCcutoff = log2(fc.thresh),
        legendPosition = "none",
        labSize = 0.0
    )

    # save
    print(ev)
    dev.off()
}
