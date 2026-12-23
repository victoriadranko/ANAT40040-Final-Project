#preparation of METABRIC independant cohort for TCGA validation

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("06_metabric_preparation")

#loads objects from earlier scripts
load_objects("01_data_preparation", c("patient_matched"))

#validation data pulled from cBioPortal: 
#https://www.cbioportal.org/study/summary?id=brca_metabric

#import METABRIC data corresponding to TCGA data files used prior
metabric_patient <- read_cbioportal(metabric_dir, "data_clinical_patient.txt")
metabric_expression <- read_cbioportal(metabric_dir,
                    "data_mrna_illumina_microarray_zscores_ref_diploid_samples.txt")
metabric_CNA <- read_cbioportal(metabric_dir, "data_cna.txt")


#match patients and samples as in TCGA 


#utilises the function to convert gene expression data to a numeric matrix
metabric_expression_matrix <- to_gene_matrix(metabric_expression)
#utilises the function to convert CNA data to a numeric matrix
metabric_CNA_matrix <- to_gene_matrix(metabric_CNA)
 
#keeps only patients present in all three datasets & places in the same order
metabric_common <- Reduce(intersect, list(colnames(metabric_expression_matrix),
                                          colnames(metabric_CNA_matrix),
                                          metabric_patient$PATIENT_ID))
metabric_expression_matrix <- metabric_expression_matrix[, metabric_common]
metabric_CNA_matrix <- metabric_CNA_matrix[, metabric_common]
metabric_matched <- metabric_patient[match(metabric_common, 
                                           metabric_patient$PATIENT_ID), ]
print(paste("METABRIC patients in all three datasets:", length(metabric_common)))
#prints common patients to confirm no errors


#group data by ERBB2 as in TCGA


#assigns ERBB2 groups exactly as in the TCGA analysis (GISTIC > 0 = Amplified)
metabric_ERBB2_CNA <- metabric_CNA_matrix["ERBB2", ]
table(metabric_ERBB2_CNA, useNA = "ifany")
metabric_ERBB2_class <- factor(ifelse(!is.na(metabric_ERBB2_CNA) 
                                      & metabric_ERBB2_CNA > 0,
                                      "Amplified", "Non_Amplified"),
                               levels = c("Non_Amplified", "Amplified"))

#saves the objects later scripts need
save_objects("06_metabric_preparation", c("metabric_expression_matrix",
                                         "metabric_matched",
                                         "metabric_ERBB2_class"))
