##################################################
# Draw volcano plots for DEG analyses
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()
proj.dir = dirname(script.dir)

dge.dir = paste(proj.dir, "analysis", "deseq2_out", sep = "/")
gse.dir = paste(proj.dir, "analysis", "gse_GO_out", sep = "/")

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "secondary", "gse.R", sep = "/"))

# ===== Run ===== #

ont = "all"
alpha = 0.05

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    vars = c(paste("conc", doses[names(doses) != "control"], "vs", doses["control"], sep = "_"),
             "conc", "time", "time_48_vs_24", "time_72_vs_24", "conc.time")

    for (v in vars) {

        # Load data
        res.rds = sprintf("%s/deseq2_results_%s_%s.rds", dge.dir, chem, v)
        res = readRDS(res.rds)

        # Gene set enrichment
        run.gse(res, chem, v, out.dir = gse.dir, ont = ont, alpha = alpha)
    }
}
