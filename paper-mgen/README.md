# Microbial Genomics manuscript

Source of the manuscript prepared for *Microbial Genomics* (Research Article,
Methods and Software collection), reframed from the R Journal version in
`../paper/`, which is kept unchanged as submitted.

- `AMRvalid-mgen.Rmd`: manuscript source; renders to Word with line numbers,
  as the journal requires, and writes Figures 1-3 to `figures/` (PNG and
  300 dpi TIFF)
- `S1-worked-examples.Rmd`: Supplementary Material S1, worked examples with
  code; renders to Word, to be converted to PDF for submission
- `make_table_s1.R`: writes `table-s1.csv`, Table S1 (accessions,
  phenotypes and rule predictions of the case-study isolates)
- `references.bib`: references
- `microbiology-society.csl`: Microbiology Society citation style (Vancouver)
- `reference.docx`: Word template (Times New Roman, 1.5 spacing, continuous
  line numbers)

Results are read from `../paper/data/` and `../simulation/results/`, produced
by the scripts in `../simulation/` and `../paper/scripts/`.

Render from this folder:

    Rscript -e 'rmarkdown::render("AMRvalid-mgen.Rmd")'
    Rscript -e 'rmarkdown::render("S1-worked-examples.Rmd")'
    Rscript make_table_s1.R
