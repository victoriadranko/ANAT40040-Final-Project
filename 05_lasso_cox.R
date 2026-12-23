#TCGA LASSO-regularised Cox survival model

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("05_lasso_cox")

load_package("DESeq2") 
load_package("survival")
load_package("glmnet", bioc = FALSE) 

#loads objects from earlier scripts
load_objects("02_differential_expression", c("res", "VST_values"))
load_objects("04_survival", c("surv_matched"))


#use VST to build LASSO-regularised Cox survival model


#prepare the predictors, i.e. genes

#names of DE genes (padj < 0.05); which() skips genes whose padj is NA
DE_genes <- rownames(res)[which(res$padj < 0.05)]
print(paste("DE genes used as predictors:", length(DE_genes)))

#VST expression of DE genes, transposed so rows = samples & cols = genes
#(glmnet expects one row per patient and one column per predictor)
x_all <- t(SummarizedExperiment::assay(VST_values)[DE_genes, ])

#prepare the outcome, i.e. survival status / events

#keeps samples with known survival & follow-up time (above 0)
usable_surv_matched <- !is.na(surv_matched$OS_TIME) & !is.na(surv_matched$OS_STATUS) &
  surv_matched$OS_TIME > 0
  
x_all <- x_all[usable_surv_matched, ]
time_all <- surv_matched$OS_TIME[usable_surv_matched]
status_all <- surv_matched$OS_STATUS[usable_surv_matched]

print(paste("Samples used in the model:", nrow(x_all)))
print(paste("Deaths (events):", sum(status_all)))


#splits into training (70%) and test (30%) sets


#assigns a random seed for splitting & cross-validation reproducibility
set.seed(123)
train_idx <- sample(seq_len(nrow(x_all)), size = round(0.7 * nrow(x_all)))

x_train <- x_all[train_idx, ]
x_test  <- x_all[-train_idx, ]

#survival outcome objects (time + event) for each set
y_train <- Surv(time_all[train_idx],  status_all[train_idx])
y_test  <- Surv(time_all[-train_idx], status_all[-train_idx])


#fits the LASSO Cox model with 10-fold cross-validation using the training set


cv_fit <- cv.glmnet(
  x = x_train,
  y = y_train,
  family = "cox", #assigns the model as Cox proportional hazards
  alpha = 1, #assigns LASSO penalty to shrink some coefficients to 0
  nfolds = 10, # 10 fold cross-validation to choose lambda
  type.measure = "C" #judges each lambda by concordance (C) index
)

#plots cross-validated C-index against log lambda, i.e. penalty strength
plot(cv_fit)
title("LASSO Cox Cross-Validation", line = 2.5)
save_current_plot("LASSO Cox Cross-Validation")

#assigns a left dotted line indicating best C-index
print(paste("lambda.min:", signif(cv_fit$lambda.min, 3)))
#assigns a right dotted line indicating the simplest model within 1 SE of best x
print(paste("lambda.1se:", signif(cv_fit$lambda.1se, 3)))


#extract genes selected by model


#selects coefficients at best C-index
lasso_coefs <- as.matrix(coef(cv_fit, s = "lambda.min"))
#selects lasso coefficients
selected_lasso_coefs <- lasso_coefs[lasso_coefs[, 1] != 0, , drop = FALSE]
#constructs dataframe from lasso coefficients
selected_lasso_genes <- data.frame(gene = rownames(selected_lasso_coefs),
                             lasso_coefficient = as.numeric(selected_lasso_coefs[, 1]))
#orders lasso coefficients
selected_lasso_genes <- selected_lasso_genes[order(selected_lasso_genes$lasso_coefficient), ]

#prints the resulting genes & dataframe
print(paste("Genes selected by LASSO:", nrow(selected_lasso_genes)))
print(selected_lasso_genes)
save_table(selected_lasso_genes, "LASSO Selected Genes")


#plots genes & their coefficients 


#proceeds only if at least 1 gene was selected
if (nrow(selected_lasso_genes) > 0) {
  #assigns pos values to higher risk group and neg values to lower risk group
  selected_lasso_genes$direction <- ifelse(selected_lasso_genes$lasso_coefficient > 0,
                                     "Higher risk", "Lower risk")
  
  #plots & saves high and low risk genes (taller image when many genes are selected)
  save_plot(
    ggplot(selected_lasso_genes,
           aes(x = lasso_coefficient, y = reorder(gene, lasso_coefficient),
               fill = direction)) +
      geom_col() +
      scale_fill_manual(values = c("Higher risk" = "#d95f02",
                                   "Lower risk" = "#1b9e77"),
                        name = "") +
      labs(title = "Genes Selected by LASSO Cox Regression",
           x = "Cox coefficient (log hazard ratio)", 
           y = "Gene") + #assigns plot title and axis labels
      theme_minimal(),
    "LASSO Selected Genes", height = max(6, 0.15 * nrow(selected_lasso_genes))
  )
}


#evaluate model on test set


#finds risk score for each patient, i.e. weighted sum of selected genes' expression
risk_train <- as.numeric(predict(cv_fit, newx = x_train,
                                 s = "lambda.min", type = "link"))
risk_test  <- as.numeric(predict(cv_fit, newx = x_test,
                                 s = "lambda.min", type = "link"))

#determines C-index of training and test sets
print(paste("Training C-index:", round(Cindex(risk_train, y_train), 3)))
print(paste("Test C-index:", round(Cindex(risk_test, y_test), 3)))

#saves a summary of the model's settings & performance
save_table(data.frame(lambda_min = cv_fit$lambda.min,
                      lambda_1se = cv_fit$lambda.1se,
                      genes_selected = nrow(selected_lasso_genes),
                      training_C_index = Cindex(risk_train, y_train),
                      test_C_index = Cindex(risk_test, y_test)),
           "LASSO Model Performance")

#splits test patients into high / low risk using the training cut-off
risk_cutoff <- median(risk_train)
risk_group_test <- factor(ifelse(risk_test > risk_cutoff,
                                 "High risk", "Low risk"),
                          levels = c("Low risk", "High risk"))

table(risk_group_test) #checks group sizes before plotting

#constructs KM plot of the test set by predicted risk group
plot_km_groups(
  time = time_all[-train_idx], #times excluding training set
  status = status_all[-train_idx], #status excluding training set
  group = risk_group_test,
  title = "Overall Survival by LASSO Cox Risk Group",
  legend_title = "Predicted risk",
  colours = c("Low risk" = "#1b9e77", "High risk" = "#d95f02")
)

#saves the model & its outputs
save_objects("05_lasso_cox", c("cv_fit", "selected_lasso_genes", "risk_train",
                               "risk_test", "train_idx"))
