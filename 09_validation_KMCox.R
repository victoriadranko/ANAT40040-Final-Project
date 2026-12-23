##METABRIC validation of TCGA KM Plots

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("09_metabric_KMCox") 

load_package("survival") 

load_objects("06_metabric_preparation", c("metabric_matched", "metabric_ERBB2_class"))


#assess TCGA survival (KM plot) by ERBB2 status


#construct dataframe containing key data for survival analysis
metabric_survival <- make_surv_df(metabric_matched) #OS_TIME & OS_STATUS
#adds breast cancer deaths only (other causes of death count as censored)
metabric_survival$DSS_STATUS <- ifelse(metabric_matched$VITAL_STATUS == "Died of Disease", 1,
                                       ifelse(metabric_matched$VITAL_STATUS == "", NA, 0))
#adds age at diagnosis as a numeric value
metabric_survival$AGE <- as.numeric(metabric_matched$AGE_AT_DIAGNOSIS)

#construct KM plot of overall survival, same as TCGA
plot_km_groups(time = metabric_survival$OS_TIME, status = metabric_survival$OS_STATUS,
               group = metabric_ERBB2_class,
               title = "METABRIC Overall Survival by ERBB2 Status",
               legend_title = "ERBB2", colours = ERBB2_colours)

#construct KM plot of disease-specific survival
plot_km_groups(time = metabric_survival$OS_TIME, status = metabric_survival$DSS_STATUS,
               group = metabric_ERBB2_class,
               title = "METABRIC Disease-Specific Survival by ERBB2 Status",
               legend_title = "ERBB2", colours = ERBB2_colours)

#assess Cox proportional hazards of survival analysis
cox_summary <- summary(coxph(Surv(OS_TIME, OS_STATUS) ~ metabric_ERBB2_class + 
                               AGE, data = metabric_survival))
cox_summary #prints the full model summary

#saves hazard ratios, 95% confidence intervals & p-values (one row per variable)
save_table(data.frame(variable = rownames(cox_summary$conf.int),
                      hazard_ratio = cox_summary$conf.int[, "exp(coef)"],
                      lower_95 = cox_summary$conf.int[, "lower .95"],
                      upper_95 = cox_summary$conf.int[, "upper .95"],
                      p_value = cox_summary$coefficients[, "Pr(>|z|)"]),
           "METABRIC Cox Model ERBB2 and Age")

#saves the KM survival objects
save_objects("09_validation_KMCox", c("cox_summary"))