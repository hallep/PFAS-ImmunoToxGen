##################################################
# Overlap in differentially-expressed genes across chemicals
##################################################

library(dplyr)
library(ggplot2)
library(ggVennDiagram)
library(scales)

# Project Directory
library(this.path)
script.dir = this.dir()
script.dir = "/mnt/c/Users/Halle/OneDrive - North Carolina State University/Fall 2026/BIO 592/Final Project/PFAS-Immuotoxicogenomics/scripts"
proj.dir = dirname(script.dir)

deg.dir = paste(proj.dir, "analysis", "degs", sep = "/")

# output directory
venn.dir = paste(proj.dir, "analysis", "visualize", "intersect", sep = "/")
if (!dir.exists(venn.dir)) {
    dir.create(venn.dir)
}

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))

# ===== Table 2 ===== #

plot.venn = function(variable, title, color.low, color.high) {
    
    # data
    deg.list = list()
    for (chem in CHEMICALS) {
        
        # Discrete
        if (variable == "dose") {
            doses = concentrations(chem)
            v = sprintf("conc_%s_vs_%s", doses["medium"], doses["control"])
        } 
        
        # Continuous
        else {
            v = variable
        }

        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", deg.dir, chem, v)
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        if (nrow(degs) > 0) {
            deg.list[[chem]] = degs$ensembl.id
        }
    }

    # spacing
    if (length(deg.list) == 2) {
        set.names = c()
        for (n in names(deg.list)) {
            set.names = c(set.names, sprintf("%s     ", n))
        }
    } else {
        set.names = c("PFOA", "PFOS", "\nPFHpS")
    }

    # PNG
    venn.png = paste(venn.dir, "/", variable, ".png", sep = "")
    png(venn.png, width = 8, height = 7, units = "in", res = 512)

    # plot
    ggvd = ggVennDiagram(
        deg.list,
        category.names = set.names,
        set_size = 6.5,
        label_size = 5,
        label_percent_digit = 1,
    ) + scale_fill_gradient(
        name = "Gene Count",
        low = color.low,
        high = color.high,
        labels = label_comma()
    ) + labs(title = title) + theme(
        plot.title = element_text(size = 22, face = "bold", color = "black"),
        legend.title = element_text(size = 17),
        legend.text = element_text(size = 13),
        plot.margin = margin(20, 20, 20, 20)
    ) + coord_equal(clip = "off")

    # save
    print(ggvd)
    dev.off()
}

plot.venn("dose", "Medium Dose Concentration", "#ffb62e", "#D14905")
plot.venn("conc", "Concentration-Dependent Expression", "#fde565", "#FAC800")
plot.venn("time", "Exposure Duration-Dependent Expression", "#bfcc46", "#6F7D1C")
plot.venn("conc.time", "Dose x Exposure Duration", "#ffaaff", "#950095")
