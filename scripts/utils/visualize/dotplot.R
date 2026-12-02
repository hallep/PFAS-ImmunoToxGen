##################################################
# Draw dot plots for GSE results
##################################################

library(clusterProfiler)

library(dplyr)
library(ggplot2)
library(enrichplot)

# Draw dot plot for GO GSE analysis results
plot.go = function(gse, chemical, variable) {

    if (nrow(gse) == 0) {
        return()
    }

    # output
    dotplot.png = sprintf("%s/gseGO_dotplot_%s_%s.png", DOTPLOT.DIR, chemical, variable)
    if (! dir.exists(DOTPLOT.DIR)) {
        dir.create(DOTPLOT.DIR, recursive = TRUE)
    }

    # split by ontology
    gse.sub = gse
    gse.sub@result = gse@result |>
        mutate(sign = ifelse(NES > 0, "Activated", "Suppressed")) |>
        group_by(ONTOLOGY, sign) |>
        arrange(p.adjust) |>
        slice_head(n = 5) |>
        ungroup()

    # figure width
    nc = gse.sub@result |> dplyr::count(sign)
    w = 4 + (2 * nrow(nc))

    # figure height
    nr = gse.sub@result |> 
        dplyr::count(ONTOLOGY, sign) |>
        group_by(ONTOLOGY) |>
        summarize(nsum = sum(n))
    h = 1.5 + (0.35 * sum(nr$nsum))

    if ((chemical == "PFHpS") & (variable == "conc_700_vs_0")) {
        h = 12
        fs = 8.5
        wrap = 50
    } else {
        fs = 11
        wrap = 40
    }

    # sub-ontology labels
    ns = nr$nsum
    names(ns) = nr$ONTOLOGY

    gse.sub@result = gse.sub@result |> 
        mutate(ontology = replace_values(
            ONTOLOGY,
            "BP" ~ case_when(
                is.na(ns["BP"]) ~ "BP",
                (nrow(nr) == 1) | (ns["BP"] > 5) ~ "Biological Process",
                (nrow(nr) == 2) | (ns["BP"] > 3) ~ "Bio. Process"
            ),
            "MF" ~ case_when(
                is.na(ns["MF"]) ~ "MF",
                (nrow(nr) == 1) | (ns["MF"] > 5) ~ "Molecular Function",
                (nrow(nr) == 2) | (ns["MF"] > 3) ~ "Mol. Func."
            ),
            "CC" ~ case_when(
                is.na(ns["CC"]) ~ "CC",
                (nrow(nr) == 1) | (ns["CC"] > 5) ~ "Cellular Component",
                (nrow(nr) == 2) | (ns["CC"] > 3) ~ "Cell. Comp."
            ),          
        ))
    
    # draw dotplot
    cat("\n--- Drawing dotplot ---\n")
    png(dotplot.png, width = max(w, 8.5), height = max(h, 5), units = "in", res = 1024)

    dp = dotplot(
        gse.sub,
        color = "p.adjust",
        showCategory = nrow(gse.sub@result),
        font.size = 8,
        label_format = wrap
    ) + facet_grid(
        ontology ~ sign, 
        scales = "free_y",
        space = "free_y"
    ) + theme_bw() + theme(
        plot.title = element_text(size = 16, face = "bold", color = "black", margin = margin(b = 6)),
        plot.subtitle = element_text(size = 13, face = "italic", color = "black", margin = margin(b = 12)),
        axis.title.x = element_text(size = 11, color = "black"),
        axis.text.x = element_text(size = 10, color = "#333333"),
        axis.text.y = element_text(size = fs, color = "black"),
        legend.title = element_text(size = 12, color = "black"),
        legend.text = element_text(size = 10, color = "black"),        
        strip.text.x.top = element_text(size = 12, color = "black", face = "bold", margin = margin(b = 4.5)),
        strip.text.y.right = element_text(size = 12, color = "black", face = "bold", margin = margin(l = 4.5)),
        strip.background = element_rect(fill = "white", color = "white"),
    ) + labs(
        title = chem.name(chemical),
        subtitle = variable.desc(chemical, variable),
        x = "Proportion of Genes",
        size = "Gene Count"
    ) + scale_fill_gradientn(
        name = bquote(~ Adjusted ~ italic(P)),
        colors = c("#074488", "#600060", "#cc3366"),
    )
    
    print(dp)
    dev.off()

    cat(sprintf("\n * GSE Dot Plot (png): %s\n", dotplot.png))
}

