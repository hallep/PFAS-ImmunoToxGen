##################################################
# Directionally-consistent DEGs
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()

# output directory
if (! dir.exists(CONSISTENT.DIR)) {
    dir.create(CONSISTENT.DIR, recursive = TRUE)
}

# Helper Functions
source(paste(script.dir, "utils", "constants.R", sep = "/"))
source(paste(script.dir, "utils", "paths.R", sep = "/"))
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "process", "significant.R", sep = "/"))

# ===== Top Consistent ===== #

load.sig = function(chemical, variable) {

    doses = concentrations(chemical)
    if (variable %in% c("low", "medium", "high")) {
        v = sprintf("conc_%s_vs_%s", doses[variable], doses["control"])
    } else {
        v = variable
    }

    deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", DEG.DIR, chemical, v)
    degs = read.table(deg.tsv, sep = "\t", header = TRUE)

    up.reg = get.top(degs = degs, up.reg = TRUE)
    down.reg = get.top(degs = degs, up.reg = FALSE)

    return(list(up = up.reg, down = down.reg))
}

for (v in c("low", "medium", "high", "conc", "time", "conc.time")) {
    pfoa = load.sig("PFOA", v)
    pfos = load.sig("PFOS", v)
    pfhps = load.sig("PFHpS", v)

    # up-regulated
    up = intersect(intersect(pfoa$up, pfos$up), pfhps$up)
    cat(paste(up, collapse = "\n"), file = sprintf("%s/%s_consistent_up_degs.txt", CONSISTENT.DIR, v))

    # down-regulated
    down = intersect(intersect(pfoa$down, pfos$down), pfhps$down)
    cat(paste(down, collapse = "\n"), file = sprintf("%s/%s_consistent_down_degs.txt", CONSISTENT.DIR, v))    
}

