##################################################
# Draw intersections as Venn diagrams
##################################################

library(dplyr)
library(grid)
library(scales)
library(ggplot2)
library(ggVennDiagram)

# Draw Venn diagram
draw.venn = function(variable, colors, value.low = NA, value.high = NA) {
    
    # data
    deg.list = list()
    for (chem in CHEMICALS) {
        
        doses = concentrations(chem)
        if (variable %in% c("low", "medium", "high")) {
            v = sprintf("conc_%s_vs_%s", doses[variable], doses["control"])
        } else {
            v = variable
        }

        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", DEG.DIR, chem, v)
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        if (nrow(degs) > 0) {
            deg.list[[chem]] = degs$ensembl.id
        }
    }

    nc = length(deg.list)

    # output
    venn.png = sprintf("%s/venn_diagram_%s.png", VENN.DIR, variable)
    if (! dir.exists(VENN.DIR)) {
        dir.create(VENN.DIR, recursive = TRUE)
    }

    # plot
    png(venn.png, width = 8, height = 7.5, units = "in", res = 1024)

    ggvd = ggVennDiagram(
        deg.list,
        set_size = 18 / ggplot2::.pt,
        label_size = 15 / ggplot2::.pt,
        label_alpha = 0
    ) + scale_fill_gradientn(
        name = "Gene Count",
        colors = colors,
        labels = label_comma(),
        limits = c(value.low, value.high),
    ) + theme(
        plot.title = element_text(size = 20, hjust = 0.5, face = "bold", color = "black"),
        plot.title.position = "plot",
        legend.title = element_text(size = 16, color = "black", margin = margin(b = 9)),
        legend.text = element_text(size = 13, color = "black"),
        plot.margin = margin(20, 20, 20, 20),
    ) + labs(title = metric.desc(variable)) + coord_equal(clip = "off")

    # adjust labels
    b = ggplot_build(ggvd)
    
    if (nc == 3) {
        b$data[[3]]$x = b$data[[3]]$x + c(0.85, -0.85, 0)
        b$data[[3]]$y = b$data[[3]]$y - c(0.4, 0.4, 0.2)
    } else if (nc == 2) {
       b$data[[3]]$x = b$data[[3]]$x - 0.4
    }

    b$data[[4]]$lineheight = 1

    # save
    gt = ggplot_gtable(b)
    grid.newpage()
    grid.draw(gt)
    dev.off()

    cat(sprintf("\nVenn Diagram (png): %s\n", venn.png))
}
