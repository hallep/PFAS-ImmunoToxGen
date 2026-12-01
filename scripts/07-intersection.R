##################################################
# Overlap in differentially-expressed genes across chemicals
##################################################

# Project Directory
library(this.path)
script.dir = this.dir()
proj.dir = dirname(script.dir)

deg.dir = paste(proj.dir, "analysis", "degs", sep = "/")

# output directory
intersect.dir = paste(proj.dir, "analysis", "visualize", "intersect_degs", sep = "/")
if (!dir.exists(intersect.dir)) {
    dir.create(intersect.dir)
}

# Helper Functions
source(paste(script.dir, "utils", "format.R", sep = "/"))
source(paste(script.dir, "utils", "primary", "significant.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "venn.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "upset.R", sep = "/"))

# ===== Venn Diagrams ===== #

draw.venn("dose", "Medium Dose Concentration", data.dir = deg.dir, out.dir = intersect.dir, 
          color.low = "#91f2cb", color.high = "#008473", value.low = 0, value.high = 2200)
draw.venn("conc", "Concentration-Dependent Expression", data.dir = deg.dir, out.dir = intersect.dir,
          color.low = "#ffaaff", color.high = "#950095", value.low = 20, value.high = 750)
draw.venn("time", "Exposure Duration-Dependent Expression", data.dir = deg.dir, out.dir = intersect.dir, 
          color.low = "#84a0dc", color.high = "#4156A1", value.low = 50, value.high = 580)
draw.venn("conc.time", "Dose x Exposure Duration", data.dir = deg.dir, out.dir = intersect.dir, 
          color.low = "#fde565", color.high = "#FAC800", value.low = 0, value.high = 700)

# ===== Upset Plots ===== #

plot.upset("dose", "Medium Dose Concentration", data.dir = deg.dir, out.dir = intersect.dir)
plot.upset("conc", "Concentration-Dependent Expression", data.dir = deg.dir, out.dir = intersect.dir)
plot.upset("time", "Exposure Duration-Dependent Expression", data.dir = deg.dir, out.dir = intersect.dir)
plot.upset("conc.time", "Dose x Exposure Duration", data.dir = deg.dir, out.dir = intersect.dir)

# ===== Top Consistent ===== #

load.sig = function(chemical) {
    doses = concentrations(chemical)
    deg.tsv = sprintf("%s/diff_expressed_genes_%s_conc_%s_vs_%s.tsv", deg.dir, chemical, doses["medium"], doses["control"])
    degs = read.table(deg.tsv, sep = "\t", header = TRUE)

    up.reg = get.top(degs = degs, up.reg = TRUE)
    down.reg = get.top(degs = degs, up.reg = FALSE)

    return(list(up = up.reg, down = down.reg))
}

pfoa = load.sig("PFOA")
pfos = load.sig("PFOS")
pfhps = load.sig("PFHpS")

# up-regulated
up = intersect(intersect(pfoa$up, pfos$up), pfhps$up)
cat(paste(up, collapse = "\n"), file = sprintf("%s/consistent_up_degs.txt", intersect.dir))

# down-regulated
down = intersect(intersect(pfoa$down, pfos$down), pfhps$down)
cat(paste(down, collapse = "\n"), file = sprintf("%s/consistent_down_degs.txt", intersect.dir))
