##################################################
# Draw volcano plots for DEG analyses
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()

# Helper Functions
source(paste(script.dir, "utils", "constants.R", sep = "/"))
source(paste(script.dir, "utils", "paths.R", sep = "/"))
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "analyze", "kegg.R", sep = "/"))

# ===== Run ===== #

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    vars = c(paste("conc", doses[names(doses) != "control"], "vs", doses["control"], sep = "_"),
             "conc", "time", "time_48_vs_24", "time_72_vs_24", "conc.time")

    for (v in vars) {

        # Load data
        res.rds = sprintf("%s/deseq2_results_%s_%s.rds", DES.DIR, chem, v)
        res = readRDS(res.rds)

        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", DEG.DIR, chem, v)
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # KEGG over-representation analysis
        run.kegg(res, degs, chem, v)
    }
}
