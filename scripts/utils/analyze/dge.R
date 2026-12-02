##################################################
# Differential Gene Expression (DEG) Analyses
##################################################

library(DESeq2)

# Run differential gene expression (DGE) analysis for chemical of interest
run.dge = function(cts.all, meta.all, chemical, continuous) {

    cat(sprintf("\n########## %s ##########", chemical),
        sprintf(" - Continuous: %s", continuous),
        sprintf(" - Significance: p < %.2f, log2FC < log2(%.1f)\n", ALPHA, FC.THRESH),
        sep = "\n")

    doses = concentrations(chemical)

    # Dataset
    meta = meta.all[meta.all$chem == chemical, ]
    if (continuous) {

        # normalize
        meta = meta |> mutate(
            conc = conc / (doses["high"] - doses["medium"]),
            time = time / 24
        )

        # design    
        cnts = cts.all[, rownames(meta)]
        dds.raw = DESeqDataSetFromMatrix(
            countData = cnts, colData = meta, 
            design = ~ conc + time + conc:time
        )

    } else {

        # convert to factors
        meta$conc = factor(meta$conc)
        meta$time = factor(meta$time)
        meta$condition = factor(paste0("dose", meta$conc, "time", meta$time))

        # design
        cnts = cts.all[, rownames(meta)]
        dds.raw = DESeqDataSetFromMatrix(
            countData = cnts, colData = meta, 
            design = ~ conc + time
        )
    }

    # filter
    keep = rowSums(counts(dds.raw) >= 10) >= 3
    dds = dds.raw[keep, ]

    # Analyze
    des = DESeq(dds)

    # save
    des.rds = sprintf("%s/deseq2_%s.rds", DES.DIR, chemical)
    if (! dir.exists(DES.DIR)) {
        dir.create(DES.DIR, recursive = TRUE)
    }
    saveRDS(des, file = des.rds)

    cat(sprintf("\n * DESeq2 Object (rds): %s\nResults: %s\n", des.rds, 
                paste(resultsNames(des), collapse = ", ")))

    # Results
    comparisons = resultsNames(des)[resultsNames(des) != "Intercept"]
    for (variable in comparisons) {
        process.results(des, chemical, variable)
    }
}
