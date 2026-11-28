#!/usr/bin/env bash
# Build the R Journal submission archive: paper/AMRvalid-submission.zip
# Run from the package root or from paper/: bash paper/make_submission.sh
set -euo pipefail
cd "$(dirname "$0")"

# 1. Render the article (HTML + PDF) and the motivating letter (PDF)
Rscript -e 'rmarkdown::render("AMRvalid.Rmd", quiet = TRUE)'
Rscript -e 'rmarkdown::render("motivation-letter.md", quiet = TRUE)'

# 2. Collect the files in a clean staging folder
stage="$(mktemp -d)/AMRvalid-submission"
mkdir -p "$stage/scripts/simulation"
cp AMRvalid.pdf AMRvalid.html AMRvalid.Rmd AMRvalid.bib AMRvalid.tex AMRvalid.R \
   RJwrapper.tex RJournal.sty _Rpackages.txt motivation-letter.pdf "$stage/"
cp -R data figures "$stage/"
cp ../simulation/run_study.R ../simulation/run_extension.R ../simulation/run_ridge_optimism.R \
   ../simulation/make_figures.R ../simulation/README.md "$stage/scripts/simulation/"
cp scripts/validation.R "$stage/scripts/"

# 3. Zip it (the R Journal limit is 10 Mb)
rm -f AMRvalid-submission.zip
(cd "$(dirname "$stage")" && zip -qr - AMRvalid-submission) > AMRvalid-submission.zip
echo "Created paper/AMRvalid-submission.zip"
unzip -l AMRvalid-submission.zip
