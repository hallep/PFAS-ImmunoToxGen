##################################################
# Draw intersections as upset plots
##################################################

library(dplyr)
library(ggplot2)
library(scales)
library(ComplexUpset)

# Make query lists
make.query = function(params, color) {
    return(upset_query(
        query = intersects,
        intersect = params,
        color = color, 
        fill = color
    ))
}

# Get list of queries
get.queries = function(dataset, single = "#454545", same.up = "#6F7D1C", same.down = "#008473", opposite = "#D14905") {
    combos = expand.grid(chem = CHEMICALS, dir = c("up", "down"))
    sets = sprintf("%s %s-regulated", combos$chem, combos$dir)

    queries = list()

    # Unique
    for (i in 1:length(sets)) {
        if (!(sets[i] %in% colnames(dataset))) {
            next
        }

        # not observed
        intersect.size = nrow(dataset[(rowSums(dataset) == 1) & (dataset[, sets[i]] == 1), ])
        if (intersect.size == 0) {
            next
        }

        queries[[i]] = make.query(c(sets[i]), single)
    }

    # Pairs
    comb2 = combn(sets, 2)
    for (i in 1:ncol(comb2)) {
        a = strsplit(comb2[1, i], " ")[[1]]
        b = strsplit(comb2[2, i], " ")[[1]]

        if ((a[1] == b[1]) | !(comb2[1, i] %in% colnames(dataset)) | !(comb2[2, i] %in% colnames(dataset))) {
            next
        }

        # not observed
        intersect.size = nrow(dataset[(rowSums(dataset) == 2) & (rowSums(dataset[, comb2[, i]]) == 2), ])
        if (intersect.size == 0) {
            next
        }

        j = i + 6
        if (a[2] != b[2]) {
            queries[[j]] = make.query(comb2[, i], opposite)
        } else if (a[2] == "up-regulated") {
            queries[[j]] = make.query(comb2[, i], same.up)
        } else if (a[2] == "down-regulated") {
            queries[[j]] = make.query(comb2[, i], same.down)
        }
    }

    # Trios
    comb3 = combn(sets, 3)
    for (i in 1:ncol(comb3)) {
        a = strsplit(comb3[1, i], " ")[[1]]
        b = strsplit(comb3[2, i], " ")[[1]]
        c = strsplit(comb3[3, i], " ")[[1]]

        if ((length(unique(c(a[1], b[1], c[1]))) < 3) | 
            !(comb3[1, i] %in% colnames(dataset)) | !(comb3[2, i] %in% colnames(dataset)) | 
            !(comb3[3, i] %in% colnames(dataset))) {
            next
        }

        # not observed
        intersect.size = nrow(dataset[(rowSums(dataset) == 3) & (rowSums(dataset[, comb3[, i]]) == 3), ])
        if (intersect.size == 0) {
            next
        }

        j = i + 6 + ncol(comb2)
        if (length(unique(c(a[2], b[2], c[2]))) > 1) {
            queries[[j]] = make.query(comb3[, i], opposite)
        } else if (a[2] == "up-regulated") {
            queries[[j]] = make.query(comb3[, i], same.up)
        } else if (a[2] == "down-regulated") {
            queries[[j]] = make.query(comb3[, i], same.down)
        }
    }
    
    return(Filter(Negate(is.null), queries))
}

# Plot intersection
plot.upset = function(variable, title, data.dir, out.dir, bar.color = "#454545") {
    
    # data
    deg.list = list()
    for (chem in CHEMICALS) {
        
        doses = concentrations(chem)
        if (variable == "dose") {
            v = sprintf("conc_%s_vs_%s", doses["medium"], doses["control"])
        } else {
            v = variable
        }

        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", data.dir, chem, v)
        if (!file.exists(deg.tsv)) {
            next
        }

        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        degs.up = degs[degs$log2FoldChange > 0, "ensembl.id"]
        if (length(degs.up) > 0) {
            deg.list[[sprintf("%s up-regulated", chem)]] = degs.up
        }

        degs.down = degs[degs$log2FoldChange < 0, "ensembl.id"]
        if (length(degs.down) > 0) {
            deg.list[[sprintf("%s down-regulated", chem)]] = degs.down
        }
    }

    dataset = fromList(deg.list)
    
    # png
    upset.png = sprintf("%s/upset_%s.png", out.dir, variable)
    png(upset.png, width = 13.5, height = 7.5, units = "in", res = 1024)

    # plot    
    up = upset(
        dataset,
        intersect = names(deg.list),
        name = "Differentially-Expressed Genes",
        sort_intersections_by = "cardinality",
        width_ratio = 0.2,
        min_size = 1,
        base_annotations = list(
            "Number of Common DEGs" = intersection_size(
                bar_number_threshold = 1,
                text = list(size = 3, vjust = -0.8),
                text_mapping = aes(label = comma(!!get_size_mode("exclusive_intersection")))
            ) + scale_y_continuous(
                labels = label_comma(), 
                limits = c(0, NA),
                expand = expansion(mult = c(0, 0.05))
            ) + theme(
                panel.grid = element_blank(),
                axis.title.y = element_text(color = "black", size = 12),
                axis.text.y = element_text(color = "#333333", size = 10)
            )
        ), 
        set_sizes = (
            upset_set_size(
                geom = geom_bar(fill = bar.color, width = 0.6)
            ) + ylab("Number of DEGs") +
            scale_y_reverse(labels = label_comma())
        ),
        matrix = intersection_matrix(
            geom = geom_point(size = 3.5),
            segment = geom_segment(linewidth = 1.5),
            outline_color = list(active = "transparent", inactive = "#CCCCCC")
        ),
        themes = upset_modify_themes(
            list(
                "overall_sizes" = theme(
                    panel.grid = element_blank(),
                    axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 6)),
                    axis.text.x = element_text(color = "#333333", size = 10)
                ),

                "intersections_matrix" = theme(
                    panel.grid = element_blank(),
                    plot.margin = margin(t = 6, r = 6, b = 0, l = 6),
                    axis.text.y = element_text(color = "black", size = 12),
                    axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 6))
                )
            )
        ),
        queries = get.queries(dataset),
        wrap = TRUE
    ) + ggtitle(title) + theme(
        plot.title = element_text(color = "black", face = "bold", size = 16, hjust = 0.47, margin = margin())
    )

    print(up)
    dev.off()

    cat(sprintf("\nUpset Plot (png): %s\n", upset.png))
}
