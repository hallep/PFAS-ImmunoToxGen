##################################################
# Draw intersections as UpSet plots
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
get.queries = function(intersects, single = "#454545", same.up = "#6F7D1C", same.down = "#008473", opposite = "#D14905") {
    
    queries = list()

    # for each intersection:
    for (i in 1:nrow(intersects)) {
        if (intersects[i, "nDEGs"] == 0) {
            next
        }

        params = strsplit(intersects[i, "sets"], ",")[[1]]
        color = switch(
            intersects[i, "direction"],
            single = single,
            up = same.up,
            down = same.down,
            opposite = opposite
        )

        queries[[i]] = make.query(params, color)
    }

    return(Filter(Negate(is.null), queries))
}

# Plot intersection
plot.upset = function(variable, threshold = 0, bar.color = "#454545") {
    
    # data
    dataset = get.deg.sets(variable)

    # intersections
    intersects = get.DEG.intersects(dataset)
    intersect.tsv = sprintf("%s/intersect_sizes_%s.tsv", INTERSECT.DIR, variable)
    if (! dir.exists(INTERSECT.DIR)) {
        dir.create(INTERSECT.DIR, recursive = TRUE)
    }
    write.table(intersects, file = intersect.tsv, sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("\nIntersection Sizes (tsv): %s\n", intersect.tsv))
    
    # output
    upset.png = sprintf("%s/upset_%s.png", VENN.DIR, variable)
    if (! dir.exists(VENN.DIR)) {
        dir.create(VENN.DIR, recursive = TRUE)
    }

    # plot
    png(upset.png, width = 11.5, height = 6, units = "in", res = 1024)

    up = upset(
        dataset,
        intersect = colnames(dataset),
        name = "Differentially-Expressed Genes",
        sort_sets = FALSE,
        sort_intersections_by = "cardinality",
        width_ratio = 0.25,
        min_size = 1,
        set_sizes = (
            upset_set_size(
                geom = geom_bar(fill = bar.color, width = 0.6)
            ) + geom_text(
                aes(label = after_stat(ifelse(count > threshold, comma(count), ""))),
                hjust = -0.1, color = "white", stat = "count", size = 3
            ) + geom_text(
                aes(label = after_stat(ifelse(count <= threshold, comma(count), ""))),
                hjust = 1.1, color = "black", stat = "count", size = 3
            ) + ylab("Number of DEGs")
        ),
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
        matrix = intersection_matrix(
            geom = geom_point(size = 3.5),
            segment = geom_segment(linewidth = 1.5),
            outline_color = list(active = "transparent", inactive = "#CCCCCC")
        ),
        themes = upset_modify_themes(
            list(
                "overall_sizes" = theme(
                    panel.grid = element_blank(),
                    axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 9)),
                    axis.text.x = element_blank()
                ),

                "intersections_matrix" = theme(
                    panel.grid = element_blank(),
                    plot.margin = margin(t = 6, r = 6),
                    axis.text.y = element_text(color = "black", size = 12),
                    axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 9))
                )
            )
        ),
        queries = get.queries(intersects),
        wrap = TRUE
    ) + ggtitle(metric.desc(variable)) + theme(
        plot.title = element_text(color = "black", face = "bold", size = 16, hjust = 0.47, margin = margin())
    )

    print(up)
    dev.off()

    cat(sprintf("\nUpset Plot (png): %s\n", upset.png))
}
