##################################################
# Significant DGE results
##################################################

library(dplyr)

# Get significant DGE results
get.significant = function(res, chemical, variable, save = TRUE, alpha = ALPHA, fc.thresh = FC.THRESH) {

    # filter + sort
    degs = res[(res$padj < alpha) & (abs(res$log2FoldChange) > log2(fc.thresh)), ]
    degs = degs[order(degs$log2FoldChange, decreasing = TRUE), ]

    # save
    if (save) {

        # directory
        if (! dir.exists(DEG.DIR)) {
            dir.create(DEG.DIR, recursive = TRUE)
        }

        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", DEG.DIR, chemical, variable)
        write.table(degs, deg.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
        cat(sprintf("\n * Significant DEGs (tsv): %s\n", deg.tsv))
    }

    return(degs)
}

# Get top up-regulated/down-regulated genes
get.top = function(degs = NA, deg.tsv = NA, up.reg = TRUE, ntop = NA, alpha = NA, fc.thresh = NA) {

    # load data
    if (!is.na(deg.tsv)) {
        degs = read.table(deg.tsv, sep = "\t", header = TRUE)
    }

    # filter
    if (!is.na(alpha) & !is.na(fc.thresh)) {
        degs = get.significant(degs, alpha = alpha, fc.thresh = fc.thresh)
    }

    # sort
    if (up.reg) {
        degs = degs[degs$log2FoldChange > 0, ]
        degs = degs[order(degs$log2FoldChange, decreasing = TRUE), ]
    } else {
        degs = degs[degs$log2FoldChange < 0, ]
        degs = degs[order(degs$log2FoldChange, decreasing = FALSE), ]
    }
    
    all.genes = degs |> 
        mutate(name = ifelse(
            is.na(gene), 
            ensembl.id, 
            sprintf("%s (%s)", ensembl.id, gene)
        )) |> pull(name)

    # full list
    if (is.na(ntop)) {
        return(all.genes)
    }

    # top n
    return(all.genes[1:ntop])
}
