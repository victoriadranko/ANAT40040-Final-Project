#TCGA data preparation: import, clinical overview, sample matching & ERBB2 groups

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("01_data_preparation")

#import necessary data
data_patient <- read_cbioportal(tcga_dir, "data_clinical_patient.txt")
data_RNAseq <- read_cbioportal(tcga_dir, "data_mrna_seq_v2_rsem.txt")
data_CNA <- read_cbioportal(tcga_dir, "data_cna.txt")


#preform basic statistical analysis of patient data


#assess data and column names
str(data_patient) 

#set plots to come side by side
par(mfrow = c(1, 3))

#get histogram of age
col_age <- which(colnames(data_patient)=='AGE')

hist(as.numeric(data_patient[,col_age]), 
     main = "Histogram of Age at Diagnosis of Breast Cancer Patients", 
     breaks = 50, xlab = "Age at Diagnosis",
     col = "steelblue", border = "white")

#get histogram of stage
col_stage <- which(colnames(data_patient) == "AJCC_PATHOLOGIC_TUMOR_STAGE")

#for simplicity remove the A,B,C subcategories. 
stage = data_patient[,col_stage]
stage = gsub("I[^VI]", "I", stage)
stage = gsub("V[^\\s]", "V", stage)
barplot(table(as.factor(stage)), las = 2, cex.names = 1,
        main = "Histogram of Stage of Breast Cancer Patients",
        ylab = "Frequency",
        col = "darkorange", border = "white")

#get histogram of (uncensored) survival times 
col_OS <- which(colnames(data_patient) == "OS_STATUS")
uncensored <- which(data_patient[,col_OS] == "1:DECEASED")
col_OS_T <- which(colnames(data_patient) == "OS_MONTHS")

hist(as.numeric(data_patient[uncensored,col_OS_T]), breaks = 50, 
     main = "Histogram of Overall survival Months [UC] of Breast Cancer Patients", 
     xlab = "Survival [Months]",
     col = "seagreen", border = "white")

#saves the three clinical plots as one image, then resets to one plot per window
save_current_plot("TCGA Clinical Overview", width = 15, height = 5)
par(mfrow = c(1, 1))
#assesses labelling of samples/patients across each dataset

colnames(data_RNAseq)[1:5]
colnames(data_CNA)[1:5]
head(data_patient[, 1:4])


#mismatch in sample and patient labeling, convert RNAseq & CNA to patient format


#extracts data in the RNAseq and CNA cols starting with TCGA (samples)
RNAseq_sample_cols <- startsWith(colnames(data_RNAseq), "TCGA")
CNA_sample_cols <- startsWith(colnames(data_CNA), "TCGA")

#converts data into numeric matrices for easy use later (DESeq2 analysis)
RNAseq_matrix <- as.matrix(data_RNAseq[, RNAseq_sample_cols])
CNA_matrix <- as.matrix(data_CNA[, CNA_sample_cols])
#stores the gene names not accounted for in the matrices for later reference
RNAseq_genes <- data_RNAseq$Hugo_Symbol
CNA_genes <- data_CNA$Hugo_Symbol

#attaches gene names as row names so they travel with the data
#(blank symbols are replaced by Entrez IDs & duplicates are made unique)
gene_labels <- ifelse(RNAseq_genes == "" | is.na(RNAseq_genes),
                      paste0("Entrez_", data_RNAseq$Entrez_Gene_Id),
                      RNAseq_genes) #stores Entrez for NA
rownames(RNAseq_matrix) <- make.unique(gene_labels) #makes duplicates unique

#converts dots between components of ID to hyphens to match patient data
colnames(RNAseq_matrix) <- gsub("\\.", "-", colnames(RNAseq_matrix))
colnames(CNA_matrix) <- gsub("\\.", "-", colnames(CNA_matrix))

print(paste("RNAseq samples:", ncol(RNAseq_matrix))) #no. samples in RNAseq data
print(paste("CNA samples:", ncol(CNA_matrix))) #no. samples in CNA data
patient_ids <- data_patient$PATIENT_ID
print(paste("Clinical patients:", length(patient_ids))) 
#no. patients in patient data


#mismatch in sample/patient number, ensure all patients shared throughout data


#samples common in both RNAseq and CNA data
common_samples <- intersect(colnames(RNAseq_matrix), colnames(CNA_matrix))
print(paste("Samples in RNAseq and CNA datasets:", length(common_samples)))
#common samples with recorded clinical patient data, converted to same format
#(drops sample type identifier at end of sample IDs)
common_samples <- common_samples[substr(common_samples, 1, 12) 
                                 %in% patient_ids]
print(paste("Samples/patients in all three datasets:", length(common_samples)))

#overwrite matrices to common samples only and places samples in order
RNAseq_matrix <- RNAseq_matrix[, common_samples]
CNA_matrix <- CNA_matrix[, common_samples]

#matches rows to reformatted common samples and places in same order 
patient_matched <- data_patient[match(substr(common_samples, 1, 12), patient_ids), ]

#check that sample IDs have been correctly converted to match patient IDs
head(patient_matched[, 1:4])
str(RNAseq_matrix)
str(CNA_matrix)


#check alignment to ensure analysis can run smoothly


#stops the script and returns an error if any check returns FALSE
stopifnot(
  identical(colnames(RNAseq_matrix), colnames(CNA_matrix)), #identical sample IDs
  identical(substr(colnames(RNAseq_matrix), 1, 12), patient_matched$PATIENT_ID),
  #identical patient and sample IDs
  !anyNA(patient_matched$PATIENT_ID) #NA patient values
)
#proceeds and returns message if all data aligned
print(paste("All three datasets are aligned"))


#construct metadata for DESeq2


#finds & stores the ERBB2 row in genes previously stored with the CNA matrix
ERBB2_row <- which(CNA_genes == "ERBB2")

#finds & stores the ERBB2 CNA value for every sample in matrix-column order
ERBB2_CNA <- as.numeric(CNA_matrix[ERBB2_row, ])

#confirms correct storage of ERBB2 data
table(ERBB2_CNA)

#constructs amplified / non amplified classification 
ERBB2_class <- ifelse(!is.na(ERBB2_CNA) & ERBB2_CNA > 0,
                      "Amplified", "Non_Amplified") 
#if > 0 = Amplified, else = Non Amplified

#convert to dataframe where ERBB2 class is stored as a factor
sample_patient_ids <- substr(common_samples, 1, 12)
metadata <- data.frame(ERBB2 = factor(ERBB2_class,
                                      levels = c("Non_Amplified", "Amplified")),
                       #sets levels, non amplified = baseline 
                       row.names = sample_patient_ids)
#labels based on sample IDs converted to patient format

#prints the table of the metadata dataframe to confirm alterations
table(metadata$ERBB2)

#saves the objects later scripts need
save_objects("01_data_preparation",
             c("data_patient", "patient_matched", "RNAseq_matrix", "CNA_matrix",
               "CNA_genes", "common_samples", "ERBB2_CNA", "ERBB2_class",
               "sample_patient_ids", "metadata"))
