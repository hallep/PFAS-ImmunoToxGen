#!/bin/bash

PROJECT_DIR=${BASH_SOURCE[0]}
mkdir -p ${PROJECT_DIR}/dataset
cd ${PROJECT_DIR}/dataset

# count data
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/suppl/GSE313992_count_matrix.txt.gz

# metadata
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313992/matrix/GSE313992_series_matrix.txt.gz
