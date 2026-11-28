---
output: pdf_document
geometry: "top=2cm, bottom=2cm, left=2.5cm, right=2.5cm"
fontsize: 11pt
pagestyle: empty
---

27 November 2026

The Editor-in-Chief\
The R Journal

Dear Editor,

We submit the article "AMRvalid: Population-Aware Evaluation of
Antimicrobial Resistance Predictions in R" for consideration as a
contributed research article in The R Journal.

Antimicrobial resistance is increasingly predicted from bacterial genome
sequences, by rule-based tools and by machine-learning models. These
predictions are usually validated on collections of closely related
isolates and reported as a single pooled score, which can make them look
far better than they will be on new strains. The article introduces
AMRvalid, a package on CRAN since November 2026, which evaluates such
predictions against laboratory reference results. It reports performance
per species and antimicrobial, in machine-learning terms and in the error
categories used for antimicrobial susceptibility tests, and it accounts for
the population structure of the isolates through split checks, performance
by genomic distance to the training data, cluster bootstrap intervals and
cluster weighting.

We believe the article is suitable for The R Journal for three reasons.

1. It describes a contributed package and the reasoning behind its design,
   which is useful beyond the package documentation: why evaluations need to
   be stratified, why two different vocabularies of performance must be
   reported together, and how population structure distorts both point
   estimates and intervals.
2. It contains material that is not part of the package vignettes: a
   simulation study, with a follow-up including a realistic learner, that
   quantifies how much a random train/test split overstates performance on
   new lineages and how often bootstrap intervals miss the true value, and a
   cross-check of the package's metrics against pROC and yardstick.
3. It is fully reproducible. All examples run from the R Markdown source with
   the CRAN version of the package and its built-in public data, and the
   simulation study can be re-run with the scripts included in this
   submission; it gives identical results on any machine.

The article is written with the rjtools template and passes
rjtools::initial_check_article(). The package and article were developed
with the assistance of an AI model, as stated in the acknowledgements. The
work received no specific funding, and the authors declare no competing
interests. The article has not been published or submitted elsewhere.

Dr. Md. Humayun Kabir is the corresponding author
(hkj_cse@ru.ac.bd).

Yours sincerely,

\vspace{1em}
\noindent
\begin{minipage}[t]{0.49\textwidth}
Md Omar Faruqe\\
Associate Professor\\
Department of Computer Science and Engineering\\
University of Rajshahi\\
Rajshahi 6205, Bangladesh\\
faruqe@ru.ac.bd
\end{minipage}\hfill
\begin{minipage}[t]{0.49\textwidth}
Md. Humayun Kabir\\
Professor\\
Department of Computer Science and Engineering\\
University of Rajshahi\\
Rajshahi 6205, Bangladesh\\
hkj\_cse@ru.ac.bd
\end{minipage}
