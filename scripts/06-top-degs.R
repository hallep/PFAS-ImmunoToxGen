##################################################
# Identify most differentially-expressed genes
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

ntop = 5
alpha = 0.05
fc.thresh = 1.5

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
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", deg.dir, chem, vars[i])
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # up-regulated
        up.reg = get.top(degs = degs, up.reg = TRUE)
        df[rows, sprintf("%s.up", cols[i])] = up.reg[1:ntop]

        # down-regulated
        down.reg = get.top(degs = degs, up.reg = FALSE)
        df[rows, sprintf("%s.down", cols[i])] = down.reg[1:ntop]
    }
}

# save
top.tsv = paste(summary.dir, "top_degs.tsv", sep = "/")
write.table(df, file = top.tsv, quote = FALSE, sep = "\t", row.names = FALSE)

cat(sprintf("\nTop DEGs (tsv): %s\n", top.tsv))
print(df)
