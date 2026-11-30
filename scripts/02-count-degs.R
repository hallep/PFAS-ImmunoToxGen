##################################################
# Table 2: Significant differentially-expressed genes
# Table 3: Concentration- and exposure duration-dependent expression 
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()
script.dir = "/mnt/c/Users/Halle/OneDrive - North Carolina State University/Fall 2026/BIO 592/Final Project/PFAS-Immuotoxicogenomics/scripts"
proj.dir = dirname(script.dir)

table.dir = paste(proj.dir, "analysis", "tables", sep = "/")
if (!dir.exists(table.dir)) {
    dir.create(table.dir)
}

deg.dir = paste(proj.dir, "analysis", "degs", sep = "/")

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "analyze", "significant.R", sep = "/"))

# ===== Table 2 ===== #
t2 = data.frame(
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
    variables = c(sprintf("conc_%s_vs_%s", doses[names(doses) != "control"], doses["control"]), 
                  "conc", "time", "conc.time")
    cols = c("low", "medium", "high", "dose", "time", "dose.time")

    for (i in 1:6) {
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", deg.dir, chem, variables[i])
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # up-regulated
        up.reg = get.top(degs = degs, up.reg = TRUE)
        t2[chem, paste(cols[i], "up", sep = ".")] = length(up.reg)

        # down-regulated
        down.reg = get.top(degs = degs, up.reg = FALSE)
        t2[chem, paste(cols[i], "down", sep = ".")] = length(down.reg)
    }
}

# save
t2.tsv = paste(table.dir, "table2.tsv", sep = "/")
write.table(t2, file = t2.tsv, quote = FALSE, sep = "\t", row.names = FALSE)

print(t2)
