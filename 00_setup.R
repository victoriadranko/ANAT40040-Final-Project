#setup: shared paths, packages & colours & functions 

#run all scripts from the project folder
#(folder that contains brca_tcga_pan_can_atlas_2018, brca_metabric & R files)
project_dir <- getwd()

#data folders downloaded from cBioPortal
tcga_dir <- file.path(project_dir, "brca_tcga_pan_can_atlas_2018")
#https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018
metabric_dir <- file.path(project_dir, "brca_metabric")
#https://www.cbioportal.org/study/summary?id=brca_metabric

#main results folder, plus a shared subfolder for objects passed between scripts
results_dir <- file.path(project_dir, "results")
objects_dir <- file.path(results_dir, "objects")
dir.create(objects_dir, recursive = TRUE, showWarnings = FALSE)
#creates results if it doesn't exist yet

#default output folder 
#(each script changes this with set_output_folder())
output_dir <- results_dir

#BiocManager needed to install Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

#colours shared by plots across scripts
ERBB2_colours <- c(Non_Amplified = "#9370db",
                   Amplified = "#7ecf41")


#basic functions (save, load, etc.)


#function 1: reads a cBioPortal text file from a folder
#(skips the description lines at the top of files)
read_cbioportal <- function(folder, file) {
  read.delim(file.path(folder, file), comment.char = "#")
}

#function 2: installs a package only if it is missing, then loads it
#(bioc = TRUE installs from Bioconductor, bioc = FALSE from CRAN)
load_package <- function(pkg, bioc = TRUE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (bioc) {
      BiocManager::install(pkg, update = FALSE) 
    } else {
      install.packages(pkg)
    }
  }
  library(pkg, character.only = TRUE) #pkg holds the name as text
}

#function 3: turns a title into a safe file name
make_file_name <- function(title) {
  name <- gsub("[^a-z0-9]+", "_", tolower(title)) 
  #converts non letters / numbers -> "_"
  gsub("^_|_$", "", name) #removes "_" left over at the start or end
}

#function 4: shows a ggplot or other grid plot & saves it as a PNG in output_dir
save_plot <- function(plot, title, width = 8, height = 6, show = TRUE) {
  if (show) print(plot) #draws the plot 
  ggsave(file.path(output_dir, paste0(make_file_name(title), ".png")),
         plot = plot, width = width, height = height, dpi = 300, bg = "white")
  invisible(plot) #returns the plot without printing it again
}

#function 5: saves base R plot (hist, barplot, plot) as a PNG
save_current_plot <- function(title, width = 8, height = 6) {
  dev.copy(png, file.path(output_dir, paste0(make_file_name(title), ".png")),
           width = width, height = height, units = "in", res = 300)
  dev.off() #closes PNG copy while on-screen plot stays open
}

#function 6: saves a table as a CSV file in output_dir
#keeps row names such as gene names in results)
save_table <- function(table, title, row_names = FALSE) {
  write.csv(table, file.path(output_dir, paste0(make_file_name(title), ".csv")),
            row.names = row_names)
}

#function 7: saves objects from one script so later scripts can load them
save_objects <- function(stage, objects) {
  save(list = objects, envir = .GlobalEnv,
       file = file.path(objects_dir, paste0(stage, ".RData")))
  message("Saved ", length(objects), " objects from ", stage)
}

#function 8: loads script's saved objects only if they aren't already in memory
load_objects <- function(stage, needed) {
  if (all(sapply(needed, exists))) return(invisible(NULL)) #already in memory
  file <- file.path(objects_dir, paste0(stage, ".RData"))
  if (!file.exists(file)) 
    stop("Objects from ", stage, " not found. Run ", stage, ".R first.")
  load(file, envir = .GlobalEnv) #puts the objects in the main workspace
  message("Loaded objects from ", stage)
}

#function 9: creates a results subfolder for a script & sends plots/tables there
set_output_folder <- function(stage) {
  folder <- file.path(results_dir, stage)
  dir.create(folder, showWarnings = FALSE)
  assign("output_dir", folder, envir = .GlobalEnv) #changes the main output_dir
  message("Saving plots & tables to ", folder)
}


#specialised functions (survival analysis, enrichment, etc.)


#function 10: builds survival data
#(time in months, event 1 = deceased / 0 = censored)
make_surv_df <- function(clinical) {
  data.frame(
    OS_TIME = as.numeric(clinical$OS_MONTHS), #converts OS_MONTHS to numeric
    OS_STATUS = as.numeric(substr(clinical$OS_STATUS, 1, 1))
    #converts only the 1st character of OS_STATUS to numeric, i.e. 1 / 0
  )
}

#function 11: cleans subtype labels, removing prefix & unusable labels become NA
clean_subtype <- function(subtype, prefix = NULL, missing = "") {
  if (!is.null(prefix)) subtype <- sub(prefix, "", subtype) 
  subtype[subtype %in% missing] <- NA 
  subtype
}

#function 12: finds share of PC's variance explained by a grouping 
#(eta squared = R-squared)
eta2 <- function(pc, group) summary(lm(pc ~ group))$r.squared

#function 13: runs GO, KEGG or Reactome enrichment, prints top results & plots 
#(GO needs gene symbols; KEGG & Reactome need Entrez IDs)
run_enrichment <- function(method, genes, title) {
  result <- switch(method,
                   GO = enrichGO(gene = genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                                 ont = "BP", pAdjustMethod = "BH",
                                 pvalueCutoff = 0.05, qvalueCutoff = 0.05),
                   KEGG = enrichKEGG(gene = genes, organism = "human", pAdjustMethod = "BH",
                                     pvalueCutoff = 0.05, qvalueCutoff = 0.05),
                   Reactome = enrichPathway(gene = genes, organism = "human", pAdjustMethod = "BH",
                                            pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  )
  print(head(result)) #prints the top enriched terms
  save_table(as.data.frame(result), title) #saves all enriched terms
  save_plot(dotplot(result, showCategory = 10) + ggtitle(title),
            paste("dotplot", title)) #shows & saves the dot plot
  result #returns the enrichment result
}

#function 14: plots tree plot of enrichment results with similar terms clustered
plot_treeplot <- function(result, title) {
  save_plot(treeplot(pairwise_termsim(result)) + ggtitle(title),
            paste("treeplot", title), width = 12, height = 8)
}

#function 15: fits KM curves for groups, runs a log-rank test & plots the curves
plot_km_groups <- function(time, status, group, title, legend_title,
                           colours = NULL) {
  
  #combine inputs & drop patients missing time, status or group
  km_data <- data.frame(time = time, status = status, group = group)
  km_data <- km_data[complete.cases(km_data), ]
  km_data$group <- droplevels(factor(km_data$group))
  
  #fits one KM curve per group
  fit <- survfit(Surv(time, status) ~ group, data = km_data)
  
  #log-rank test: do the survival curves differ between groups?
  logrank <- survdiff(Surv(time, status) ~ group, data = km_data)
  #finds logrank between groups
  p_value <- pchisq(logrank$chisq, df = length(logrank$n) - 1,
                    lower.tail = FALSE)
  #finds p-value of group differences determined by Chi-squared
  
  #prints the KM summary (n, events, median per group) & log-rank test result
  print(fit)
  print(logrank)
  
  #saves n, events & median survival per group, plus the log-rank p-value
  km_summary <- as.data.frame(summary(fit)$table)
  km_summary$group <- sub("group=", "", rownames(km_summary))
  km_summary$logrank_p <- p_value
  save_table(km_summary, paste("km summary", title))
  
  #stores the group names without the "group=" prefix survfit adds
  group_labels <- sub("group=", "", names(fit$strata))
  
  #extracts all curves into one data frame, labelled by group
  km_data_groups <- data.frame(
    time = fit$time,
    survival = fit$surv,
    censored = fit$n.censor,
    group = rep(group_labels, fit$strata)
    #repeats each group name once per time point in that group
  )
  
  #adds starting point (time 0, 100% survival, 0 censored events) for each group
  km_data_groups <- rbind(
    data.frame(time = 0, survival = 1, censored = 0, group = group_labels),
    km_data_groups
  )
  
  #assigns legend labels showing the number of patients in each group
  legend_labels <- paste0(group_labels, " (n = ", fit$n, ")")
  
  #uses ggplot's default colours if none are given
  if (is.null(colours)) {
    colour_scale <- scale_colour_discrete(breaks = group_labels,
                                          labels = legend_labels,
                                          name = legend_title)
    #else uses the supplied colours
  } else {
    colour_scale <- scale_colour_manual(values = colours,
                                        breaks = group_labels,
                                        labels = legend_labels,
                                        name = legend_title)
  }
  
  #plots the KM curve
  km_plot <- ggplot(km_data_groups, aes(x = time, y = survival, colour = group)) +
    geom_step(linewidth = 1) +
    #assigns crosses to mark censored patients
    geom_point(data = subset(km_data_groups, censored > 0),
               shape = 3, size = 2) +
    #assigns dotted line marks 50% survival
    geom_hline(yintercept = 0.5, linetype = "dotted") +
    #adds the log-rank p-value to the bottom left of the plot
    annotate("text", x = 0, y = 0.05, hjust = 0,
             label = paste("Log-rank p =", signif(p_value, 3))) +
    colour_scale +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(title = title,
         x = "Time since diagnosis (months)",
         y = "Proportion of patients surviving") + #assigns title and axis labels
    theme_minimal()
  
  save_plot(km_plot, paste("km", title)) #shows & saves the KM plot
}

#function 16: converts a cBioPortal expression or CNA table to a numeric matrix
#(genes as row names)
to_gene_matrix <- function(df) {
  df <- df[df$Hugo_Symbol != "" & !is.na(df$Hugo_Symbol), ] #removes blank & NA symbols
  matrix <- as.matrix(df[, startsWith(colnames(df), "MB")]) #keeps only sample columns
  matrix <- rowsum(matrix, df$Hugo_Symbol) / as.vector(table(df$Hugo_Symbol))
  #averages duplicated symbols
  colnames(matrix) <- gsub("\\.", "-", colnames(matrix)) #MB.0000 -> MB-0000
  #substitutes the dot for a dash to match naming
  matrix
  #returns the resulting matrix
}

#ggplot2 used for plotting in every script
load_package("ggplot2")
