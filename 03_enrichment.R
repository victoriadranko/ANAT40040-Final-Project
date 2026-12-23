#TCGA gene ontology & pathway enrichment (GO, KEGG, Reactome)

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("03_enrichment")

load_package("DESeq2")
load_package("clusterProfiler")
load_package("enrichplot")
load_package("org.Hs.eg.db")
load_package("ReactomePA")
load_package("pathview")

#loads objects from 02_differential_expression.R
load_objects("02_differential_expression", c("res"))


#poorly separated data, therefore attempt pathway enrichment


#first get subset of deferentially expressed genes
res_sig = res[res$padj<0.05,]

#separate the subset into over and under expressed genes using log2foldchange
DE_over = rownames(res_sig[res_sig$log2FoldChange>0,])
DE_under = rownames(res_sig[res_sig$log2FoldChange<0,])


#perform gene ontology enrichment enrichment using the separated subset


#compute over & under expressed genes
#(prints the top results & plots a dot plot for each)
go_results_over <- run_enrichment("GO", DE_over,
                                  "Gene Ontology Enrichment Over Expressed")
go_results_under <- run_enrichment("GO", DE_under,
                                   "Gene Ontology Enrichment Under Expressed")


#attempt pathway enrichment as well


#map into entrez for Reactome and Keggs

#map over expression into entrez
gene_entrez_over <- bitr(
  DE_over,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

#map under expression into entrez
gene_entrez_under <- bitr(
  DE_under,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)


#perform Kegg pathway enrichment


#perform Kegg pathway enrichment on over & under expressed genes
kegg_results_over <- run_enrichment("KEGG", gene_entrez_over[, 2],
                                    "Kegg Pathway Enrichment Over Expressed")
kegg_results_under <- run_enrichment("KEGG", gene_entrez_under[, 2],
                                     "Kegg Pathway Enrichment Under Expressed")


#perform Reactome pathway enrichment 

#perform Reactome pathway enrichment on over & under expressed genes
reactome_results_over <- run_enrichment("Reactome", gene_entrez_over[, 2],
                                        "Reactome Pathway Enrichment Over Expressed")
reactome_results_under <- run_enrichment("Reactome", gene_entrez_under[, 2],
                                         "Reactome Pathway Enrichment Under Expressed")


#visualise enrichment results using tree plots


plot_treeplot(go_results_over, "GO Enrichment Over Expressed")
plot_treeplot(go_results_under, "GO Enrichment Under Expressed")
plot_treeplot(kegg_results_over, "KEGG Enrichment Over Expressed")
plot_treeplot(kegg_results_under, "KEGG Enrichment Under Expressed")
plot_treeplot(reactome_results_over, "Reactome Enrichment Over Expressed")
plot_treeplot(reactome_results_under, "Reactome Enrichment Under Expressed")

#saves the enrichment results (no later script needs them, but they can be reloaded)
save_objects("03_enrichment",
             c("go_results_over", "go_results_under", "kegg_results_over",
               "kegg_results_under", "reactome_results_over", "reactome_results_under"))
