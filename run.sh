#!/bin/bash

PROJECT_DIR=${BASH_SOURCE[0]}
cd ${PROJECT_DIR}/scripts

# Ensure data was downloaded
./00-setup.sh

# Run analyses
Rscript scripts/01-transcriptomics.R

Rscript scripts/02-count.degs.R
Rscript scripts/03-top-degs.R > analysis/degs/summary.txt

Rscript scripts/04-venn-diagram.R
