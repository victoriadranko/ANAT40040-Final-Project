#TCGA differential expression (DESeq2), PCA & heatmap

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("02_differential_expression")

load_package("DESeq2")
load_package("pheatmap")

#loads objects from 01_data_preparation.R
load_objects("01_data_preparation", c("RNAseq_matrix", "sample_patient_ids", "metadata"))


#create DESeq2 object


assay <- RNAseq_matrix
assay[is.na(assay)] = 0  #imputes with zeros as the NA
assay[assay<0] = 0 #ensures no non-zero values

#renames cols to match metadata
colnames(assay) <- sample_patient_ids 

#filter out genes with too many missing values
smallestGroupSize = 3
keep = rowSums(assay >= 10) >= smallestGroupSize
assay = assay[keep,]

dds = DESeqDataSetFromMatrix(countData = round(assay), #integers for DESeq2
                             colData = metadata,
                             design = ~ ERBB2)

#prints the resulting DESeq2 object
dds 


#normalize & perform differential expression analysis


dds <- DESeq(dds) #preforms the analysis
resultsNames(dds) #lists the coefficients

res = results(dds) #stores the results of the analysis

res[order(res$padj)[1:10],] #prints the top 10 most differentially expressed

#saves all DESeq2 results, most significant first (row names = gene names)
save_table(as.data.frame(res[order(res$padj), ]), "TCGA DESeq2 Results",
           row_names = TRUE)


#visualize the data via PCA & heatmap to compare the data


#generate a PCA plot using VST values

#obtain variance-stabilising transformed (VST) expression values
VST_values = vst(dds)

#constructs the plot
save_plot(plotPCA(VST_values, intgroup=c("ERBB2")) +
            ggtitle("PCA of VST Expression by ERBB2 Status") +
            scale_color_manual(values = ERBB2_colours, name = "ERBB2"),
          "TCGA PCA by ERBB2 Status")


#generate a heatmap using VST values

#find top 20 genes from VST values
top_genes = order(res$padj)
VSD_genes = assay(VST_values)[top_genes[1:20],]

#assigns colours for the two groups in the annotation bar
annotation_colors <- list(ERBB2 = ERBB2_colours)

#constructs annotation bar showing each sample's ERBB2 group above the heatmap
annotation_col <- data.frame(ERBB2 = colData(VST_values)$ERBB2,
                             row.names = colnames(VST_values))

#plots the heatmap & stores it so it can be saved
heatmap_plot <- pheatmap(
  VSD_genes,
  scale = "row", #compares each gene across samples
  cluster_rows = TRUE, #groups genes with similar patterns
  cluster_cols = TRUE, #groups samples with similar profiles
  show_colnames = FALSE, #hides sample names as they would be unreadable
  annotation_col = annotation_col, #assigns previously constructed annotations
  annotation_colors = annotation_colors, #assigns previously defined colours
  main = "Top 20 Differentially Expressed Genes (VST) by ERBB2 Status")

#saves the heatmap (show = FALSE because pheatmap has already drawn it)
save_plot(heatmap_plot$gtable, "TCGA Heatmap Top 20 Genes",
          width = 10, height = 8, show = FALSE)

#saves the objects later scripts need
save_objects("02_differential_expression", c("dds", "res", "VST_values"))
