##################################################
# Draw bar charts for KEGG analysis results
##################################################

library(clusterProfiler)
library(ggplot2)

# Draw bar chart for KEGG ora results
plot.kegg = function(ora, chemical, variable) {
    
    if (nrow(ora) == 0) {
        return()
    }

    # output
    barchart.png = sprintf("%s/KEGG_barchart_%s_%s.png", BARCHART.DIR, chemical, variable)
    if (! dir.exists(BARCHART.DIR)) {
        dir.create(BARCHART.DIR, recursive = TRUE)
    }

    h = 1 + (1 * nrow(ora))

    # draw bar chart
    cat("\n--- Drawing bar chart ---\n")
    png(barchart.png, width = 8.5, height = min(h, 5), units = "in", res = 1024)

    bp = barplot(
        ora, 
        showCategory = 5, 
    ) + theme_bw() + theme(
        plot.title = element_text(size = 16, face = "bold", color = "black", margin = margin(b = 6)),
        plot.subtitle = element_text(size = 13, face = "italic", color = "black", margin = margin(b = 12)),
        axis.title.x = element_text(size = 11, color = "black"),
        axis.text.x = element_text(size = 10, color = "#333333"),
        axis.text.y = element_text(size = 11, color = "black"),
        legend.title = element_text(size = 12, color = "black"),
        legend.text = element_text(size = 10, color = "black"),        
    ) + labs(
        title = chem.name(chemical),
        subtitle = variable.desc(chemical, variable),
        x = "Number of Genes"
    ) + scale_fill_gradient(
        name = bquote(~ Adjusted ~ italic(P)),
        low = "#1d4b61",
        high = "#80c3d4",
    )

    print(bp)
    dev.off()

    cat(sprintf("\n * Bar Chart (png): %s\n", barchart.png))
}

