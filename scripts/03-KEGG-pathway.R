##################################################
# Draw volcano plots for DEG analyses
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()
proj.dir = dirname(script.dir)

dge.dir = paste(proj.dir, "analysis", "deseq2_out", sep = "/")
sig.dir = paste(proj.dir, "analysis", "degs", sep = "/")
kegg.dir = paste(proj.dir, "analysis", "KEGG_ora_out", sep = "/")

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "secondary", "kegg.R", sep = "/"))

# ===== Run ===== #

alpha = 0.05
q.thresh = 0.20

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    vars = c(paste("conc", doses[names(doses) != "control"], "vs", doses["control"], sep = "_"),
             "conc", "time", "time_48_vs_24", "time_72_vs_24", "conc.time")

    for (v in vars) {

        # Load data
        res.rds = sprintf("%s/deseq2_results_%s_%s.rds", dge.dir, chem, v)
        res = readRDS(res.rds)

        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", sig.dir, chem, v)
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # KEGG over-representation analysis
        run.kegg(res, degs, chem, v, out.dir = kegg.dir, alpha = alpha, q.thresh = q.thresh)
    }
}
