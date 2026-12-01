##################################################
# Visualize DGE results
#   1. DEG volcano
#   2. GSE dot plot
#   3. KEGG bar chart
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()
proj.dir = dirname(script.dir)

dge.dir = paste(proj.dir, "analysis", "deseq2_out", sep = "/")
volcano.dir = paste(proj.dir, "analysis", "visualize", "dge_volcano", sep = "/")

gse.dir = paste(proj.dir, "analysis", "gse_GO_out", sep = "/")
dotplot.dir = paste(proj.dir, "analysis", "visualize", "gse_dotplot", sep = "/")

kegg.dir = paste(proj.dir, "analysis", "KEGG_ora_out", sep = "/")
barchart.dir = paste(proj.dir, "analysis", "visualize", "kegg_barchart", sep = "/")

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "volcano.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "dotplot.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "barchart.R", sep = "/"))

# ===== Run ===== #

alpha = 0.05
fc.thresh = 1.5

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    vars = c(paste("conc", doses[names(doses) != "control"], "vs", doses["control"], sep = "_"),
             "conc", "time", "time_48_vs_24", "time_72_vs_24", "conc.time")

    for (v in vars) {

        cat(sprintf("\n===== %s: %s =====\n", chem, v))
        
        # Volcano plot
        res.rds = sprintf("%s/deseq2_results_%s_%s.rds", dge.dir, chem, v)
        res = readRDS(res.rds)
        draw.volcano(res, chem, v, out.dir = volcano.dir, alpha = alpha, fc.thresh = fc.thresh)

        # GO dot plot
        gse.rds = sprintf("%s/gseGO_%s_%s.rds", gse.dir, chem, v)
        if (file.exists(gse.rds)) {
            gse = readRDS(gse.rds)
            plot.go(gse, chem, v, out.dir = dotplot.dir)
        }

        # KEGG bar chart
        ora.rds = sprintf("%s/KEGG_%s_%s.rds", kegg.dir, chem, v)
        if (file.exists(ora.rds)) {
            ora = readRDS(ora.rds)
            plot.kegg(ora, chem, v, out.dir = barchart.dir)
        }
    }
}
