#!/bin/bash

PROJECT_DIR=$(dirname "${BASH_SOURCE[0]}")
cd "${PROJECT_DIR}"

# Ensure data was downloaded
./scripts/00-setup.sh

# Run analyses
Rscript scripts/01-differential-expression.R
Rscript scripts/02-gene-ontology.R
Rscript scripts/03-KEGG-pathway.R
Rscript scripts/04-visualize.R

# Rscript scripts/05-count.degs.R
# Rscript scripts/06-top-degs.R > "${PROJECT_DIR}/analysis/degs/summary.txt"
# Rscript scripts/07-venn-diagram.R
