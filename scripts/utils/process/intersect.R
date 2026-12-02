library(UpSetR)

# Get DEGs, split by regulation direction
get.deg.sets = function(variable) {
    deg.list = list()

    # for each chemical:
    for (chem in rev(CHEMICALS)) {
        
        doses = concentrations(chem)
        if (variable %in% c("low", "medium", "high")) {
            v = sprintf("conc_%s_vs_%s", doses[variable], doses["control"])
        } else {
            v = variable
        }

        # DEG file
        deg.tsv = sprintf("%s/diff_expressed_genes_%s_%s.tsv", DEG.DIR, chem, v)
        if (!file.exists(deg.tsv)) {
            next
        }

        degs = read.table(deg.tsv, sep = "\t", header = TRUE)

        # down-regulated
        degs.down = degs[degs$log2FoldChange < 0, "ensembl.id"]
        if (length(degs.down) > 0) {
            deg.list[[sprintf("%s down-regulated", chem)]] = degs.down
        }

        # up-regulated
        degs.up = degs[degs$log2FoldChange > 0, "ensembl.id"]
        if (length(degs.up) > 0) {
            deg.list[[sprintf("%s up-regulated", chem)]] = degs.up
        }
    }

    dataset = fromList(deg.list)
    return(dataset)
}

# Get number of common DEGs
get.DEG.intersects = function(dataset) {

    # all sets
    combos = expand.grid(chem = CHEMICALS, dir = c("up", "down"))
    sets = sprintf("%s %s-regulated", combos$chem, combos$dir)

    df = data.frame(
        sets = character(),
        nSets = numeric(),
        direction = character(),
        nDEGs = numeric()
    )

    # Unique
    for (i in 1:length(sets)) {
        if (!(sets[i] %in% colnames(dataset))) {
            ovlp.size = 0
        } else {
            ovlp.size = nrow(dataset[(rowSums(dataset) == 1) & (dataset[, sets[i]] == 1), ])
        }
        df[nrow(df)+1, ] = c(sets[i], 1, "single", ovlp.size)
    }

    # Pairs
    comb2 = combn(sets, 2)
    for (i in 1:ncol(comb2)) {
        a = strsplit(comb2[1, i], " ")[[1]]
        b = strsplit(comb2[2, i], " ")[[1]]

        dir.type = case_when(
            a[2] != b[2] ~ "opposite",
            a[2] == "up-regulated" ~ "up",
            a[2] == "down-regulated" ~ "down"
        )

        # number of overlapping DEGs
        if ((a[1] == b[1]) | 
            !(comb2[1, i] %in% colnames(dataset)) | 
            !(comb2[2, i] %in% colnames(dataset))) {
            ovlp.size = 0
        } else {
            ovlp.size = nrow(
                dataset[(rowSums(dataset) == 2) & 
                        (rowSums(dataset[, comb2[, i]]) == 2), ]
            )
        }

        df[nrow(df)+1, ] = c(paste(comb2[, i], collapse = ","), 2, dir.type, ovlp.size)
    }

    # Trios
    comb3 = combn(sets, 3)
    for (i in 1:ncol(comb3)) {
        a = strsplit(comb3[1, i], " ")[[1]]
        b = strsplit(comb3[2, i], " ")[[1]]
        c = strsplit(comb3[3, i], " ")[[1]]

        dir.type = case_when(
            length(unique(c(a[2], b[2], c[2]))) > 1 ~ "opposite",
            a[2] == "up-regulated" ~ "up",
            a[2] == "down-regulated" ~ "down"
        )

        # number of overlapping DEGs
        if ((length(unique(c(a[1], b[1], c[1]))) < 3) | 
            !(comb3[1, i] %in% colnames(dataset)) | 
            !(comb3[2, i] %in% colnames(dataset)) | 
            !(comb3[3, i] %in% colnames(dataset))) {
            ovlp.size = 0
        } else {
            ovlp.size = nrow(
                dataset[(rowSums(dataset) == 3) & 
                        (rowSums(dataset[, comb3[, i]]) == 3), ]
            )
        }

        df[nrow(df)+1, ] = c(paste(comb3[, i], collapse = ","), 3, dir.type, ovlp.size)
    }
    
    return(df)
}

