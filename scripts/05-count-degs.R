##################################################
# Count differentially-expressed genes
#  * Table 2: Significant differentially-expressed genes
#  * Table 3: Concentration- and exposure duration-dependent expression 
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()
proj.dir = dirname(script.dir)

deg.dir = paste(proj.dir, "analysis", "degs", sep = "/")

# output directory
summary.dir = paste(proj.dir, "analysis", "summarize", sep = "/")
if (!dir.exists(summary.dir)) {
    dir.create(summary.dir)
}

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "primary", "significant.R", sep = "/"))

# ===== Table 2 ===== #

t2 = data.frame(
    chemical = CHEMICALS,
    low.up = character(3),
    low.down = character(3),    
    medium.up = character(3),
    medium.down = character(3),
    high.up = character(3),
    high.down = character(3),    
    row.names = CHEMICALS
)

for (chem in CHEMICALS) {
    doses = concentrations(chem)
    vars = sprintf("conc_%s_vs_%s", doses[names(doses) != "control"], doses["control"])
    cols = c("low", "medium", "high", "dose", "time", "dose.time")

    for (i in 1:length(vars)) {

        # get data
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", deg.dir, chem, vars[i])
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # up-regulated
        up.reg = get.top(degs = degs, up.reg = TRUE)
        t2[chem, sprintf("%s.up", cols[i])] = length(up.reg)

        # down-regulated
        down.reg = get.top(degs = degs, up.reg = FALSE)
        t2[chem, sprintf("%s.down", cols[i])] = length(down.reg)
    }
}

# save
t2.tsv = paste(summary.dir, "table2.tsv", sep = "/")
write.table(t2, file = t2.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
cat(sprintf("\nTable 2: %s\n", t2.tsv))

print(t2)

# ===== Table 3 ===== #

t3 = data.frame(
    chemical = CHEMICALS,
    dose.up = character(3),
    dose.down = character(3),
    time.up = character(3),
    time.down = character(3),
    dose.time.up = character(3),
    dose.time.down = character(3),
    row.names = CHEMICALS
)

for (chem in CHEMICALS) {
    vars = c("conc", "time", "conc.time")
    cols = c("dose", "time", "dose.time")

    for (i in 1:length(vars)) {

        # get data
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", deg.dir, chem, vars[i])
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # up-regulated
        up.reg = get.top(degs = degs, up.reg = TRUE)
        t3[chem, paste(cols[i], "up", sep = ".")] = length(up.reg)

        # down-regulated
        down.reg = get.top(degs = degs, up.reg = FALSE)
        t3[chem, paste(cols[i], "down", sep = ".")] = length(down.reg)
    }
}

# save
t3.tsv = paste(summary.dir, "table3.tsv", sep = "/")
write.table(t3, file = t3.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
cat(sprintf("\nTable 3: %s\n", t3.tsv))

print(t3)

