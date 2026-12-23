#TCGA survival: Kaplan-Meier plots overall & by group

source("00_setup.R") #paths, packages, colours & functions
set_output_folder("04_survival")

load_package("DESeq2") #needed to read expression from the VST object
load_package("survival")

#loads objects from earlier scripts
load_objects("01_data_preparation", c("data_patient", "patient_matched", "metadata", "ERBB2_CNA"))
load_objects("02_differential_expression", c("VST_values"))


#investigate overall survival of patients


#construct a Kaplan-Meier (KM) survival plot

#prepare data by converting OS_TIME & OS_STATUS to numeric
surv_data <- make_surv_df(data_patient)

#fits the KM curve, dropping patients with missing time or status 
km_fit <- survfit(Surv(OS_TIME, OS_STATUS) ~ 1, data = surv_data)
#fits 1 curve, no grouping

#prints the KM values (number of patients, number of deaths, median survival)
km_fit
save_table(t(summary(km_fit)$table), "KM Summary TCGA Overall Survival")
#t() turns the one-row summary into a table with named columns

#extracts the KM curve into a data frame, adding a starting time (0)
km_data <- data.frame(time = c(0, km_fit$time), 
                      #assigns start time (0) & time points
                      survival = c(1, km_fit$surv), 
                      #assigns starting survival (100%) & survival data
                      lower = c(1, km_fit$lower),
                      #determines lower confidence
                      upper = c(1, km_fit$upper),
                      #determines upper confidence
                      censored = c(0, km_fit$n.censor))
                      #assigns censored values (accounts for survival events)

#extracts and labels the median survival value
median_survival <- summary(km_fit)$table["median"]

#plots & saves the KM curve
save_plot(ggplot(km_data, aes(x = time, y = survival)) +
  #dashed lines show the upper and lower 95% confidence intervals
  geom_step(aes(y = lower), linetype = "dashed", colour = "grey50") +
  geom_step(aes(y = upper), linetype = "dashed", colour = "grey50") +
  geom_step(colour = "#1f78b4", linewidth = 1) +
  #assigns crosses to mark censored patients
  geom_point(data = subset(km_data, censored > 0),
             shape = 3, size = 2, colour = "#1f78b4") +
  #dotted lines mark 50% survival and the median survival time
  geom_hline(yintercept = 0.5, linetype = "dotted") +
  geom_vline(xintercept = median_survival, linetype = "dotted") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(title = "Kaplan-Meier Curve of Overall Survival of Breast Cancer Patients",
       x = "Time since diagnosis (months)",
       y = "Proportion of patients surviving") +
  theme_minimal(),
  "KM TCGA Overall Survival")


#use VST values to construct KM plots comparing groups


#prepare survival data for the matched samples (same order as metadata & VST)
surv_matched <- make_surv_df(patient_matched)

#construct KM plot by ERBB2 amplification status using the group plot function

plot_km_groups(
  time = surv_matched$OS_TIME,
  status = surv_matched$OS_STATUS,
  group = metadata$ERBB2,
  title = "Overall Survival by ERBB2 Amplification Status",
  legend_title = "ERBB2",
  colours = ERBB2_colours #same colours as PCA & heatmap
)

#construct KM plot by ERBB2 copy-number level using the group plot function

#groups samples by GISTIC level & drops NA values
CNA_level <- ifelse(ERBB2_CNA == 2, "Amplification (2)",
                    ifelse(ERBB2_CNA == 1, "Gain (1)", "No gain (<=0)"))
CNA_level <- factor(CNA_level,
                    levels = c("No gain (<=0)", "Gain (1)", "Amplification (2)"))

table(CNA_level, useNA = "ifany") #checks group sizes before plotting

plot_km_groups(
  time = surv_matched$OS_TIME,
  status = surv_matched$OS_STATUS,
  group = CNA_level,
  title = "Overall Survival by ERBB2 Copy-Number Level",
  legend_title = "ERBB2 CNA level",
  colours = c("No gain (<=0)" = "#9370db",
              "Gain (1)" = "#f4a261",
              "Amplification (2)" = "#7ecf41")
)

#construct KM plot by ERBB2 expression using the group plot function

#extracts ERBB2 VST expression for every sample
ERBB2_expression <- SummarizedExperiment::assay(VST_values)["ERBB2", ]

#splits samples at the median, using it to label as low or high 
ERBB2_expression_group <- factor(ifelse(ERBB2_expression > median(ERBB2_expression),
                                  "High", "Low"),
                           levels = c("Low", "High"))

table(ERBB2_expression_group) #checks group sizes before plotting

plot_km_groups(
  time = surv_matched$OS_TIME,
  status = surv_matched$OS_STATUS,
  group = ERBB2_expression_group,
  title = "Overall Survival by ERBB2 Expression (Median Split)",
  legend_title = "ERBB2 expression",
  colours = c("Low" = "#9370db", "High" = "#7ecf41")
)

#construct KM plot by cancer subtype using the group plot function

#removes the "BRCA_" prefix & sets blank subtypes to NA
subtype <- clean_subtype(patient_matched$SUBTYPE, prefix = "BRCA_")

table(subtype, useNA = "ifany") #checks group sizes before plotting

plot_km_groups(
  time = surv_matched$OS_TIME,
  status = surv_matched$OS_STATUS,
  group = subtype,
  title = "Overall Survival by Cancer Subtype",
  legend_title = "Subtype"
)

#saves the objects later scripts need
save_objects("04_survival", c("surv_matched", "subtype", "CNA_level",
                              "ERBB2_expression_group"))
