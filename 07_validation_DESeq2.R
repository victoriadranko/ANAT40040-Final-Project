#METABRIC validation of TCGA DESeq analysis

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("07_validation_DESeq2")

load_package("DESeq2") 

#loads objects from earlier scripts
load_objects("02_differential_expression", c("res"))
load_objects("06_metabric_preparation", c("metabric_expression_matrix",
                                          "metabric_ERBB2_class"))


#assess TCGA top amplification-related genes determined by DESeq2


#perform Welch t-test per metabric gene to compare amplified vs non amplified 
#(metabric uses z-scores instead of counts therefore DESeq2 can't be used)
metabric_expression_ok <- metabric_expression_matrix[complete.cases(metabric_expression_matrix), ]
#isolates complete cases, i.e. removes NA values 
#(complete = TRUE, NA = FALSE)
metabric_amplified <- metabric_ERBB2_class == "Amplified"
#categorises amplified & non amplified data
#(amplified = TRUE, non amplified = FALSE)
metabric_ttest <- apply(metabric_expression_ok, 1, 
                        function(x) t.test(x[metabric_amplified], 
                                           x[!metabric_amplified])$statistic)
#generates a t-statistic for each gene
metabric_pvalue <- apply(metabric_expression_ok, 1, 
                         function(x) t.test(x[metabric_amplified], 
                                            x[!metabric_amplified])$p.value)
#generates a p-value for each gene
metabric_DE <- data.frame(gene = rownames(metabric_expression_ok), 
                          t = metabric_ttest,
                          padj = p.adjust(metabric_pvalue, method = "BH"))
#constructs a dataframe for results, including adjusted p-value
metabric_DE <- metabric_DE[order(metabric_DE$t, decreasing = TRUE), ]
#orders table to display most significant first
metabric_DE$rank <- seq_len(nrow(metabric_DE))
#assigns rank via sequence length

#selects top 20 TCGA genes from TCGA DESeq2
tcga_top20 <- rownames(res)[order(res$padj)][1:20]
#substitutes C17orf37 for MIEN1 in the metabric array (same gene, different name)
tcga_top20_metabric <- sub("^C17orf37$", "MIEN1", tcga_top20)

#saves the full METABRIC t-test results
save_table(metabric_DE, "METABRIC t-test Results")

#selects only metabric data matching each TCGA top gene, prints & saves it
top20_comparison <- data.frame(tcga_rank = 1:20, tcga_gene = tcga_top20,
                               metabric_DE[match(tcga_top20_metabric, metabric_DE$gene), ])
print(top20_comparison)
save_table(top20_comparison, "TCGA Top 20 Genes in METABRIC")

#lists the number of overlapping genes between the top 20 genes in each cohort
length(intersect(tcga_top20_metabric, metabric_DE$gene[1:20]))


#construct summary of TCGA vs METABRIC top amplification genes


#compute & record TCGA DESeq2 Wald statistic per gene 
#(remember: C17orf37 renamed MIEN1 to match)
tcga_statistics <- data.frame(gene = sub("^C17orf37$", "MIEN1", rownames(res)),
                              tcga_statistic = res$stat)

#store genes only measured in both cohorts 
comparison_df <- merge(tcga_statistics, 
                       metabric_DE[, c("gene", "t")], by = "gene")
#matches rows by gene name
comparison_df <- comparison_df[!is.na(comparison_df$tcga_statistic), ]
#overwrites dataframe to remove NA values

#marks only the TCGA top 20 genes
comparison_df$top20 <- comparison_df$gene %in% tcga_top20_metabric

#computes Spearman correlation to assess rank order
spearman_rho <- cor(comparison_df$tcga_statistic, comparison_df$t, 
                    method = "spearman")

#stores gene names to label on the plot
label_genes <- c("ERBB2", "GRB7", "STARD3", "PGAP3", "PSMD3", "ORMDL3")

#saves the gene-level statistics from both cohorts
save_table(comparison_df, "TCGA vs METABRIC Gene Statistics")

#constructs & saves plot comparing gene expression across TCGA vs METABRIC
save_plot(ggplot(comparison_df, aes(x = tcga_statistic, y = t)) +
            #displays all shared genes as grey points
            geom_point(data = subset(comparison_df, !top20),
                       colour = "grey70", size = 0.6, alpha = 0.5) +
            #highlights TCGA top 20 genes 
            geom_point(data = subset(comparison_df, top20),
                       colour = ERBB2_colours["Amplified"], size = 2.5) +
            geom_text(data = subset(comparison_df, gene %in% label_genes),
                      aes(label = gene), hjust = -0.15, size = 3) +
            geom_hline(yintercept = 0, colour = "grey50") +
            geom_vline(xintercept = 0, colour = "grey50") +
            labs(title = paste0("Gene-Level Agreement Between Cohorts (Spearman rho = ",
                                round(spearman_rho, 2), ")"),
                 subtitle = "Highlighted: TCGA top 20 genes",
                 x = "TCGA DESeq2 Wald statistic (Amplified vs Non-amplified)",
                 y = "METABRIC t-statistic (Amplified vs Non-amplified)") +
            #assigns plot title, subtitle and axis labels
            theme_minimal(),
          "TCGA vs METABRIC Gene-Level Agreement")

#saves the objects later validation scripts need
save_objects("07_validation_DESeq2", c("metabric_expression_ok"))