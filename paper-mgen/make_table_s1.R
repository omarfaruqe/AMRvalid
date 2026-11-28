# Table S1: the isolates of the case study, with accessions, phenotypes and
# the predictions of the four genotype rules. Writes table-s1.csv; run from
# this folder.
library(AMRvalid)
d <- amr_example_data()
rules <- c("carbapenemase genes" = "MEM_carbapenemase",
           "carbapenemase or porin + ESBL/AmpC" = "MEM_carbapenemase_or_porin_ESBL_AmpC",
           "QRDR mutations" = "CIP_QRDR",
           "QRDR mutations or PMQR genes" = "CIP_QRDR_or_PMQR")
iso <- unique(d[, c("isolate_id", "bioproject", "collection_year", "country",
                    "genomic_cluster", "amrfinder_version")])
pheno <- unique(d[, c("isolate_id", "drug", "truth")])
for (drug in c("meropenem", "ciprofloxacin")) {
  p <- pheno[pheno$drug == drug, ]
  iso[[paste0(drug, "_phenotype")]] <- p$truth[match(iso$isolate_id, p$isolate_id)]
}
for (m in names(rules)) {
  p <- d[d$model_id == m, ]
  iso[[paste0("prediction_", rules[[m]])]] <- p$prediction[match(iso$isolate_id, p$isolate_id)]
}
names(iso)[1:5] <- c("biosample", "bioproject", "collection_year", "country", "snp_cluster")
iso <- iso[order(iso$biosample), ]
utils::write.csv(iso, "table-s1.csv", row.names = FALSE, na = "")
cat(nrow(iso), "isolates written to table-s1.csv\n")
