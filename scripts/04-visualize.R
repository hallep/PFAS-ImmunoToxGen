##################################################
# Visualize DGE results
#   1. DEG volcano
#   2. GSE dot plot
#   3. KEGG bar chart
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()

# Helper Functions
source(paste(script.dir, "utils", "constants.R", sep = "/"))
source(paste(script.dir, "utils", "paths.R", sep = "/"))
source(paste(script.dir, "utils", "format.R", sep = "/"))

source(paste(script.dir, "utils", "visualize", "volcano.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "dotplot.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "barchart.R", sep = "/"))

# ===== Run ===== #

for (chem in c("PFHpS")) {
    doses = concentrations(chem)
    vars = c(paste("conc", doses[names(doses) != "control"], "vs", doses["control"], sep = "_"),
             "conc", "time", "time_48_vs_24", "time_72_vs_24", "conc.time")

    for (v in c("conc_700_vs_0")) {

        cat(sprintf("\n===== %s: %s =====\n", chem, v))
        
        # # Volcano plot
        # res.rds = sprintf("%s/deseq2_results_%s_%s.rds", DES.DIR, chem, v)
        # res = readRDS(res.rds)
        # draw.volcano(res, chem, v)

        # GO dot plot
        gse.rds = sprintf("%s/gseGO_%s_%s.rds", GSE.DIR, chem, v)
        if (file.exists(gse.rds)) {
            gse = readRDS(gse.rds)
            plot.go(gse, chem, v)
        }

        # # KEGG bar chart
        # ora.rds = sprintf("%s/KEGG_%s_%s.rds", KEGG.DIR, chem, v)
        # if (file.exists(ora.rds)) {
        #     ora = readRDS(ora.rds)
        #     plot.kegg(ora, chem, v)
        # }
    }
}
