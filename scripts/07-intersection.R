##################################################
# Overlap in differentially-expressed genes across chemicals
##################################################

library(dplyr)

# Project Directory
library(this.path)
script.dir = this.dir()

# Helper Functions
source(paste(script.dir, "utils", "constants.R", sep = "/"))
source(paste(script.dir, "utils", "paths.R", sep = "/"))
source(paste(script.dir, "utils", "format.R", sep = "/"))

source(paste(script.dir, "utils", "process", "intersect.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "venn.R", sep = "/"))
source(paste(script.dir, "utils", "visualize", "upset.R", sep = "/"))

# ===== Venn Diagrams ===== #

draw.venn("low", colors = c("#eaf7a1", "#badb00", "#829900"), value.low = 0, value.high = 2400)
draw.venn("medium", colors = c("#f5e089", "#ffcc00"), value.low = 0, value.high = 2200)
draw.venn("high", colors = c("#f7c5a1", "#ff6200", "#cc4400"), value.low = 0, value.high = 2850)
draw.venn("conc", colors = c("#b8f9f1", "#0ce4c7", "#009985"), value.low = 20, value.high = 750)
draw.venn("time", colors = c("#a1b3f7", "#5773db", "#2848bd"), value.low = 50, value.high = 580)
draw.venn("conc.time", colors = c("#ffb3ee", "#db00ac", "#990078"), value.low = 0, value.high = 700)

# ===== Upset Plots ===== #

plot.upset("low", threshold = 200)
plot.upset("medium", threshold = 200)
plot.upset("high", threshold = 300)
plot.upset("conc", threshold = 50)
plot.upset("time", threshold = 50)
plot.upset("conc.time", threshold = 50)

# ===== Intersection Sizes ===== #

# output directory
if (!dir.exists(SUMMARY.DIR)) {
    dir.create(SUMMARY.DIR, recursive = TRUE)
}

metrics = c("low", "medium", "high", "conc", "time", "conc.time")
summed.dfs = list()
for (i in 1:length(metrics)) {
    sizes.tsv = sprintf("%s/intersect_sizes_%s.tsv", INTERSECT.DIR, metrics[i])
    df = read.table(sizes.tsv, header = TRUE, sep = "\t")
    summed = df |> 
        group_by(nSets, direction) |>
        summarize(total = sum(nDEGs))

    summed.dfs[[i]] = summed
}

df = Reduce(function(x, y) merge(x, y, by = c("nSets", "direction"), all = TRUE), summed.dfs)
colnames(df) = c("nSets", "direction", metrics)
s2 = df[c(1, 4, 7, 2, 5, 3, 6), ]

s2.tsv = paste(SUMMARY.DIR, "tableS2_intersection_sizes.tsv", sep = "/")
write.table(s2, file = s2.tsv, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\nIntersection Size Summary (tsv): %s\n", s2.tsv))

print(s2)
