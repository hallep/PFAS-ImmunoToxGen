#!/bin/bash

PROJECT_DIR=${BASH_SOURCE[0]}
cd ${PROJECT_DIR}/scripts

# Ensure data was downloaded
./00-setup.sh

# Run analyses
Rscript dge.R
