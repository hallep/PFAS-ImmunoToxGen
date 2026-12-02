##################################################
# Identify most differentially-expressed genes
#  * Table S1: Top DEGs by dose
#  * Table S3: Top gradient-based DEGs
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()

# Helper Functions
source(paste(script.dir, "utils", "constants.R", sep = "/"))
source(paste(script.dir, "utils", "paths.R", sep = "/"))
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "process", "significant.R", sep = "/"))

ntop = 5

df = data.frame(
    chemical = rep(CHEMICALS, each = ntop),
    rank = rep(1:ntop, times = 3),
    low.up = character(ntop * 3),
    low.down = character(ntop * 3),
    medium.up = character(ntop * 3),
    medium.down = character(ntop * 3),
    high.up = character(ntop * 3),
    high.down = character(ntop * 3),
    dose.up = character(ntop * 3),
    dose.down = character(ntop * 3),
    time.up = character(ntop * 3),
    time.down = character(ntop * 3),
    dose.time.up = character(ntop * 3),
    dose.time.down = character(ntop * 3),
    row.names = paste(rep(CHEMICALS, each = ntop), 1:ntop, sep = ".")
)

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    vars = c(sprintf("conc_%s_vs_%s", doses[names(doses) != "control"], doses["control"]), 
             "conc", "time", "conc.time")
    cols = c("low", "medium", "high", "dose", "time", "dose.time")

    rows = sprintf("%s.%d", chem, 1:ntop)

    for (i in 1:length(vars)) {

        # load data
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", DEG.DIR, chem, vars[i])
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # up-regulated
        up.reg = get.top(degs = degs, up.reg = TRUE)
        df[rows, sprintf("%s.up", cols[i])] = up.reg[1:ntop]

        # down-regulated
        down.reg = get.top(degs = degs, up.reg = FALSE)
        df[rows, sprintf("%s.down", cols[i])] = down.reg[1:ntop]
    }
}

# Table S1
dose.tsv = paste(SUMMARY.DIR, "tableS1_top_degs_doses.tsv", sep = "/")
write.table(df[, c(1:8)], file = dose.tsv, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\nTop Dose DEGs (tsv): %s\n", dose.tsv))

# Table S3
grad.tsv = paste(SUMMARY.DIR, "tableS3_top_degs_gradients.tsv", sep = "/")
write.table(df[, c(1, 9:14)], file = grad.tsv, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\nTop Gradient DEGs (tsv): %s\n", grad.tsv))



