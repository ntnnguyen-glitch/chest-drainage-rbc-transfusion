#!/usr/bin/env bash
# Usage: DATA_ROOT=/path/to/raw bash run_all.sh   (run from the repository root)
set -e
mkdir -p private out figures
Rscript R/01_extract.R mimic
Rscript R/01_extract.R eicu
DOC=all Rscript R/02_cohort.R
Rscript R/02_cohort.R
Rscript R/03_analysis.R
Rscript R/04_added.R
Rscript R/05_figures.R
