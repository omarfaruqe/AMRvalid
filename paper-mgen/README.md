# Microbial Genomics manuscript

Source of the manuscript prepared for *Microbial Genomics* (Methods and
Software collection), reframed from the R Journal version in `../paper/`,
which is kept unchanged as submitted.

- `AMRvalid-mgen.Rmd`: manuscript source; renders to Word, as the journal requires
- `references.bib`: references
- `microbiology-society.csl`: Microbiology Society citation style (Vancouver)
- `reference.docx`: Word template with continuous line numbers

Results are read from `../paper/data/`, produced by the scripts in
`../simulation/` and `../paper/scripts/`.

Render from this folder:

    Rscript -e 'rmarkdown::render("AMRvalid-mgen.Rmd")'
