##################################################
# Significant DGE results
##################################################

# Get significant DGE results
get.significant = function(res, alpha = 0.05, fc.thresh = 1.5, deg.tsv = NA) {

    cat(sprintf("\n--- Identifying significant DEGs ---\n%s\n", deg.tsv))

    # filter + sort
    degs = res[(res$padj < alpha) & (abs(res$log2FoldChange) > log2(fc.thresh)), ]
    degs = degs[order(degs$log2FoldChange, decreasing = TRUE), ]

    # save
    if (!is.na(deg.tsv)) {

        # directory
        if (! dir.exists(dirname(deg.tsv))) {
            dir.create(dirname(deg.tsv), recursive = TRUE)
        }

        write.table(degs, deg.tsv, quote = FALSE, sep = "\t", row.names = FALSE)
    }

    return(degs)
}

# Get top up-regulated/down-regulated genes
get.top = function(degs = NA, deg.tsv = NA, up.reg = TRUE, ntop = NA, 
                   alpha = NA, fc.thresh = NA) {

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

    all.genes = sprintf("%s (%s)", degs$ensembl.id, degs$gene)

    # full list
    if (is.na(ntop)) {
        return(all.genes)
    }

    # top n
    return(all.genes[1:ntop])
}
