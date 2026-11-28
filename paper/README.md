# R Journal article

Source of the article "AMRvalid: Population-Aware Evaluation of Antimicrobial
Resistance Predictions in R", prepared for *The R Journal* with the
[rjtools](https://CRAN.R-project.org/package=rjtools) template. This folder
is excluded from the package build.

| File | Contents |
|---|---|
| `AMRvalid.Rmd` | Article source; code chunks run with the installed package |
| `AMRvalid.bib` | References |
| `data/summary.csv`, `data/run_info.txt` | Simulation study results, copied from `simulation/results/` |
| `data/extension_*.csv`, `data/ridge_optimism_summary.csv` | Results of the simulation extension, copied from `simulation/results/extension/` |
| `scripts/validation.R`, `data/validation.csv` | Cross-check of AMRvalid metrics against pROC and yardstick, and its output |
| `figures/fig_optimism.png`, `figures/fig_coverage.png` | Simulation study figures, copied from `simulation/results/` |
| `motivation-letter.md` | Motivating letter required with the submission (rendered to PDF) |
| `_Rpackages.txt` | R packages needed to build the article, one per line |
| `make_submission.sh` | Renders everything and builds `AMRvalid-submission.zip` for the submission form |

## Rendering

From this folder, with AMRvalid, rjtools and a LaTeX installation available:

```r
rmarkdown::render("AMRvalid.Rmd")
```

This writes `AMRvalid.html` and `AMRvalid.pdf`. Before submitting, run the
rjtools checks:

```r
rjtools::initial_check_article(".")
```

## Reproducing the simulation study

From the package root:

```bash
Rscript simulation/run_study.R 200 2 200
cp simulation/results/summary.csv simulation/results/run_info.txt paper/data/
cp simulation/results/fig_optimism.png simulation/results/fig_coverage.png paper/figures/
Rscript simulation/run_extension.R 200 2 200
Rscript simulation/run_ridge_optimism.R 200 2
cp simulation/results/extension/summary.csv paper/data/extension_summary.csv
cp simulation/results/extension/run_info.txt paper/data/extension_run_info.txt
cp simulation/results/extension/ridge_optimism_summary.csv paper/data/
Rscript paper/scripts/validation.R
```

Results do not depend on the number of cores, because each bootstrap is
seeded separately.

## Building the submission archive

```bash
bash paper/make_submission.sh
```

This renders the article and the letter, collects the article files, the
simulation scripts and `_Rpackages.txt`, and writes
`paper/AMRvalid-submission.zip` (not tracked in git).
