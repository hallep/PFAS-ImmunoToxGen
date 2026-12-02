##################################################
# Count differentially-expressed genes
#  * Table 2: Significant differentially-expressed genes
#  * Table 3: Concentration- and exposure duration-dependent expression 
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()

# output directory
if (!dir.exists(SUMMARY.DIR)) {
    dir.create(SUMMARY.DIR, recursive = TRUE)
}

# Helper Functions
source(paste(script.dir, "utils", "constants.R", sep = "/"))
source(paste(script.dir, "utils", "paths.R", sep = "/"))
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "process", "significant.R", sep = "/"))

# ===== Run ===== #

df = data.frame(
    chemical = CHEMICALS,
    low.up = character(3),
    low.down = character(3),
    medium.up = character(3),
    medium.down = character(3),
    high.up = character(3),
    high.down = character(3),
    dose.up = character(3),
    dose.down = character(3),
    time.up = character(3),
    time.down = character(3),
    dose.time.up = character(3),
    dose.time.down = character(3),
    row.names = CHEMICALS
)

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    vars = c(sprintf("conc_%s_vs_%s", doses[names(doses) != "control"], doses["control"]),
             "conc", "time", "conc.time")
    cols = c("low", "medium", "high", "dose", "time", "dose.time")

    for (i in 1:length(vars)) {

        # get data
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", DEG.DIR, chem, vars[i])
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # up-regulated
        up.reg = get.top(degs = degs, up.reg = TRUE)
        df[chem, sprintf("%s.up", cols[i])] = length(up.reg)

        # down-regulated
        down.reg = get.top(degs = degs, up.reg = FALSE)
        df[chem, sprintf("%s.down", cols[i])] = length(down.reg)
    }
}

# Table 2
t2.tsv = paste(SUMMARY.DIR, "table2_nDEGs_doses.tsv", sep = "/")
write.table(df[, 1:7], file = t2.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
cat(sprintf("\nTable 2: %s\n", t2.tsv))

# Table 3
t3.tsv = paste(SUMMARY.DIR, "table3_nDEGs_gradient.tsv", sep = "/")
write.table(df[, c(1, 8:13)], file = t3.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
cat(sprintf("\nTable 3: %s\n", t3.tsv))

print(df)
