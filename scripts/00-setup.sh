#!/bin/bash

##################################################
# Download GSE313992 RNA-seq data from GEO 
##################################################

PROJECT_DIR=$(dirname ${BASH_SOURCE[0]})
mkdir -p "${PROJECT_DIR}/dataset"
cd "${PROJECT_DIR}/dataset"

# count data
if [[ ! -f "GSE313992_count_matrix.txt.gz" ]]; then
    wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/suppl/GSE313992_count_matrix.txt.gz
fi

# metadata
if [[ ! -f "GSE313992_series_matrix.txt.gz" ]]; then
    wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/matrix/GSE313992_series_matrix.txt.gz
fi
