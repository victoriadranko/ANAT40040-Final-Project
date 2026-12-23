#runs the whole analysis in order

#run from the project folder (the folder containing these R files)
scripts <- c("01_data_preparation.R",
             "02_differential_expression.R",
             "03_enrichment.R",
             "04_survival.R",
             "05_lasso_cox.R",
             "06_metabric_preparation.R",
             "07_validation_DESeq2.R",
             "08_validation_PCA.R",
             "09_validation_KMCox.R")

for (script in scripts) {
  message("Running ", script)
  source(script, echo = FALSE) 
}
