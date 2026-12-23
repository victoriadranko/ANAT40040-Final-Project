#METABRIC validation of TCGA PCA plot

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("08_metabric_PCA")

load_package("DESeq2") 

#loads objects from earlier scripts
load_objects("01_data_preparation", c("patient_matched", "metadata"))
load_objects("02_differential_expression", c("VST_values"))
load_objects("06_metabric_preparation", c("metabric_matched", "metabric_ERBB2_class"))
load_objects("07_validation_DESeq2", c("metabric_expression_ok"))


#assess TCGA drivers (ERBB2 status vs subtype) via PCA


#construct PCA of 500 most variable genes same as TCGA
top_variable <- names(sort(apply(metabric_expression_ok, 1, var), 
                           decreasing = TRUE))[1:500] #extracts top 500 variables
metabric_pca <- prcomp(t(metabric_expression_ok[top_variable, ]), 
                       center = TRUE) #constructs PCA of 500 variables
summary(metabric_pca)$importance[2, 1:2] * 100 #summarises metabric PCA

#constructs dataframe containing PC1/PC2 data for ERBB2 and subtype
metabric_pca_df <- data.frame(PC1 = metabric_pca$x[, 1], PC2 = metabric_pca$x[, 2],
                              subtype = clean_subtype(metabric_matched$CLAUDIN_SUBTYPE,
                                                      missing = c("", "NC")),
                              ERBB2 = metabric_ERBB2_class)
#patients with no usable subtype (blank or "NC") are set to NA by clean_subtype()

#finds eta squared of each PC on subtype and on ERBB2 status
sapply(c("PC1", "PC2"), function(pc) c(
  subtype = eta2(metabric_pca_df[[pc]], metabric_pca_df$subtype),
  ERBB2 = eta2(metabric_pca_df[[pc]], metabric_pca_df$ERBB2)))
#applies eta2() to PC1 & PC2 for both groupings

#constructs & saves PCA plot by ERBB2 status
save_plot(ggplot(metabric_pca_df, aes(PC1, PC2, colour = ERBB2)) +
            geom_point(size = 1.5, alpha = 0.7) +
            scale_colour_manual(values = ERBB2_colours, name = "ERBB2") +
            ggtitle("METABRIC PCA by ERBB2 Status vs. Subtype") +
            theme_minimal(),
          "METABRIC PCA by ERBB2 Status")


#construct summary of TCGA vs METABRIC PCA analysis


#stores TCGA PCA values
tcga_pca_df <- plotPCA(VST_values, intgroup = "ERBB2", returnData = TRUE)
#stores raw PCA data
tcga_pca_var <- round(attr(tcga_pca_df, "percentVar") * 100, 1)
#stores % variance of PCA

#stores TCGA subtype in the same order as VST columns (same cleaning as KM plot)
tcga_subtype <- clean_subtype(patient_matched$SUBTYPE, prefix = "BRCA_")

#computes metabric % variance of PC1 & PC2, rounded to 1 decimal point
metabric_pca_var <- round(summary(metabric_pca)$importance[2, 1:2] * 100, 1)

#constructs a dataframe with one row per component & grouping
eta2_df <- data.frame(
  component = rep(c(paste0("TCGA PC1\n(", tcga_pca_var[1], "% var.)"),
                    paste0("TCGA PC2\n(", tcga_pca_var[2], "% var.)"),
                    paste0("METABRIC PC1\n(", metabric_pca_var[1], "% var.)"),
                    paste0("METABRIC PC2\n(", metabric_pca_var[2], "% var.)")),
                  each = 2),
  #assigns components
  grouping = rep(c("Cancer subtype", "ERBB2 status"), times = 4),
  #assigns groupings (enough to satisfy components)
  eta2 = c(eta2(tcga_pca_df$PC1, tcga_subtype), eta2(tcga_pca_df$PC1, metadata$ERBB2),
           eta2(tcga_pca_df$PC2, tcga_subtype), eta2(tcga_pca_df$PC2, metadata$ERBB2),
           eta2(metabric_pca_df$PC1, metabric_pca_df$subtype),
           eta2(metabric_pca_df$PC1, metabric_pca_df$ERBB2),
           eta2(metabric_pca_df$PC2, metabric_pca_df$subtype),
           eta2(metabric_pca_df$PC2, metabric_pca_df$ERBB2))
  #computes eta squared for each component in each group
)

#keeps components in the order written above 
eta2_df$component <- factor(eta2_df$component, levels = unique(eta2_df$component))

#saves the eta squared values
save_table(eta2_df, "PCA Variance Explained by Subtype and ERBB2")

#constructs & saves the summary plot
save_plot(ggplot(eta2_df, aes(x = component, y = eta2, fill = grouping)) +
            geom_col(position = position_dodge(width = 0.8), width = 0.7) +
            #specifies column width and spacing
            geom_text(aes(label = sprintf("%.2f", eta2)),
                      position = position_dodge(width = 0.8), vjust = -0.4, size = 3) +
            scale_fill_manual(values = c("Cancer subtype" = "#257de0",
                                         "ERBB2 status" = "#f47230"), name = "") +
            #assigns unique colour to subtype / ERBB2 
            scale_y_continuous(limits = c(0, 1)) +
            #makes the y axis continuous
            labs(title = "Global Expression Structure Tracks Subtype, Not ERBB2 Status",
                 x = NULL, y = "Share of PC variance explained (eta squared)") +
            #assigns plot title and axis labels
            theme_minimal(),
          "PCA Variance Explained by Subtype and ERBB2")

#saves the PCA results object
save_objects("08_validation_PCA", c("metabric_pca", "metabric_pca_df",
                                  "tcga_pca_df", "eta2_df"))