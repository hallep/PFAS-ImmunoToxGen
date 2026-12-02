##################################################
# Visualizing DGE analysis results as volcano plots
##################################################

library(ggplot2)
library(EnhancedVolcano)

# Draw volcano plot for DGE analysis results
draw.volcano = function(res, chemical, variable, alpha = ALPHA, fc.thresh = FC.THRESH) {

    if (nrow(res) == 0) {
        return()
    }

    # output
    volcano.png = sprintf("%s/volcano_%s_%s.png", VOLCANO.DIR, chemical, variable)
    if (! dir.exists(VOLCANO.DIR)) {
        dir.create(VOLCANO.DIR, recursive = TRUE)
    }

    # labels
    ngenes = format(nrow(res), big.mark = ",", scientific = FALSE, trim = TRUE)
    desc = variable.desc(chemical, variable)

    # draw volcano plot
    cat("\n--- Drawing volcano ---\n")
    png(volcano.png, width = 8, height = 5, units = "in", res = 1024)

    ev = EnhancedVolcano(
        res, lab = rownames(res), 
        x = "log2FoldChange", y = "padj",
        xlab = bquote(~ Log[2] ~ "Fold Change"),
        ylab = bquote(~ -Log[10] ~ italic(P)),
        col = c("#454545", "#6f7d1c", "#599baf", "#e16408"),
        title = chem.name(chemical), 
        subtitle = variable.desc(chemical, variable),
        caption = bquote(italic(n) ~ "=" ~ .(ngenes) ~ "genes"),
        pCutoff =  alpha,
        FCcutoff = log2(fc.thresh),
        labSize = 0
    ) + theme_bw() + theme(
        plot.title = element_text(size = 18, face = "bold", color = "black", margin = margin(b = 9)),
        plot.subtitle = element_text(size = 16, face = "italic", color = "black", margin = margin(b = 6)),
        plot.caption = element_text(size = 16, color = "black", lineheight = 1.2, margin = margin(t = 3)),
        axis.title = element_text(size = 18, color = "black"),
        axis.text.x = element_text(size = 15, color = "#333333"),
        axis.text.y = element_text(size = 15, color = "#333333"),
        legend.position = "none",
        panel.border = element_blank(),
        axis.line = element_line(color = "black")
    )

    print(ev)
    dev.off()

    cat(sprintf("\n * Volcano Plot (png): %s\n", volcano.png))
}
