##################################################
# Investigate significant results from DGE analyses
#   1. Differentially-expressed genes (DEGs)
#   2. Time- or concentration-dependent significance
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()
script.dir = "/mnt/c/Users/Halle/OneDrive - North Carolina State University/Fall 2026/BIO 592/Final Project/PFAS-Immuotoxicogenomics/scripts"
proj.dir = dirname(script.dir)

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "analyze", "significant.R", sep = "/"))

deg.dir = paste(proj.dir, "analysis", "degs", sep = "/")

ntop = 5
alpha = 0.05
fc.thresh = 1.5

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    variables = c(
        sprintf("conc_%s_vs_%s", doses["medium"], doses["control"]), 
        "conc", "time", "conc.time"
    )
    cols = c("medium", "dose", "time", "dose.time")

    for (i in 1:length(variables)) {
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", deg.dir, chem, variables[i])
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        up.reg = get.top(degs = degs, up.reg = TRUE)
        down.reg = get.top(degs = degs, up.reg = FALSE)

        cat(sprintf("\n===== %s: %s =====\n", chem, variables[i]))

        # up-regulated
        cat(sprintf("\nUp-Regulated: %s\n",
                    format(length(up.reg), big.mark = ",", scientific = FALSE, trim = TRUE)))
        if (length(up.reg) > 0) {
            n = min(length(up.reg), 5)
            cat(sprintf("%s\n", paste(paste(1:n, up.reg[1:n], sep = ". "), collapse = "\n")))
        }

        # down-regulated
        cat(sprintf("\nDown-Regulated: %s\n",
                    format(length(down.reg), big.mark = ",", scientific = FALSE, trim = TRUE)))
        if (length(down.reg) > 0) {
            n = min(length(down.reg), 5)
            cat(sprintf("%s\n", paste(paste(1:n, down.reg[1:n], sep = ". "), collapse = "\n")))
        }
    }
}
