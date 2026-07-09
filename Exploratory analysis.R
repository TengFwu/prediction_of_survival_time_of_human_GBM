

# --- Projeto - Aprendizado de máquina Supervisionado aplicado à dados da saúde --- #


# Professor responsável: Ricardo Puziol de Oliveira

# --------------------------------------------------------------------------------- #

# Grupo 4

# Authors:

#  Iris Moreira da Silva

#  Joyce Alessandra Lima

# Teng Fwu Shing

# --------------------------------------------------------------------------------- #



# --- Where you can get the data --- #


# The Glioma Longitudinal Analysis Consortium
# Access -> https://www.synapse.org/Synapse:syn17038081/wiki/585622


# --- Question to answer --- #

# Can we predict a death risk of patients diagnosed with glioblastoma using clinical and molecular data?

# Considerations:

# The median survival for glioblastoma patients is estimated to be 14.6 months. (https://www.gbmresearch.org/blog/glioblastoma-survival-rate - data access 06/29/2026)

# Low risk - More than 14.6 months (X >= 14.6)

# High risk - Less than 14.6 months (X < 14.6)


# --------------------------------------------------------------------------------- #

# Date: 06/29/2026

# Data dictionary

# Glioblastoma --> We are only using the WHO classification == "Glioblastoma, IDH-wildtype"




# --- Packages --- #

library(tidyverse)             # Data manipulation
library(patchwork)             # For combining plots
library(synapser)              # Access the data
library(summarytools)          # Summarize the data
library(survival)              # Survival analysis
library(survminer)             # Survival analysis
library(caret)                 # Machine learning implementation
library(randomForest)          # Random Forest implementation
library(rpart)                 #
library(pROC)                  # ROC Curves
library(randomForestSRC)       #
library(riskRegression)        #
library(forcats)               #  


# --- Getting the raw data --- #


synapser::synLogin(authToken = "") # You need to create a synapse account and get your own token

# Choosen files

clin_sur            <- synapser::synTableQuery("SELECT * FROM syn69931127") # clinical and surgical records
clin_cas            <- synapser::synTableQuery("SELECT * FROM syn69931132") # clinical records
bio_sample          <- synapser::synTableQuery("SELECT * FROM syn69931134") # 
tumor_pair          <- synapser::synTableQuery("SELECT * FROM syn69931139") # 
trans_subtype       <- synapser::synTableQuery("SELECT * FROM syn69930919") # Transcriptional subtype


# Clinical and surgical data

clinical_surgery <- read.table(
  clin_sur$filepath,
  sep = ",",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Clinical data

clinical_cases <- read.table(
  clin_cas$filepath,
  sep = ",",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Biological sample information

biolo_sample <- read.table(
  bio_sample$filepath,
  sep = ",",
  header = TRUE,
  stringsAsFactors = FALSE
)

# tumor pairs

tumor_pairs <- read.table(
  tumor_pair$filepath,
  sep = ",",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Transcriptional subtypes

trans_sub <- read.table(
  trans_subtype$filepath,
  sep = ",",
  header = TRUE,
  stringsAsFactors = FALSE
)


# --- Data manipulation --- #


# Filter the data to get only "Glioblastoma, IDH-wildtype" cases

glio_clin_surgery <- clinical_surgery %>% 
  filter(str_detect(who_classification, "Glioblastoma, IDH-wildtype")) %>% 
  select(-c(ROW_ID, ROW_VERSION)) # remove unnecessary columns



# Getting the case_barcodes from the filtered cases

cases <- glio_clin_surgery$case_barcode 

# Filtering all "cases" from the others datasets

glio_clin_case <- clinical_cases %>% 
  filter(case_barcode %in% cases) %>% 
  select(-c(ROW_ID, ROW_VERSION)) # remove unnecessary columns

glio_bio_sam <- biolo_sample %>% 
  filter(case_barcode %in% cases) %>% 
  select(-c(ROW_ID, ROW_VERSION)) # remove unnecessary columns

glio_tumor_pairs <- tumor_pairs %>% 
  filter(case_barcode %in% cases) %>% 
  select(-c(ROW_ID, ROW_VERSION)) # remove unnecessary columns

glio_trans_sub <- trans_sub %>% 
  filter(str_detect(aliquot_barcode, str_c(cases, collapse = "|"))) %>% 
  select(-c(ROW_ID, ROW_VERSION))

glio_trans_sub <- glio_trans_sub %>% 
  mutate(sample_barcode = str_split_fixed(aliquot_barcode, "-", 6)[, 1:4] %>% 
           apply(1, paste, collapse = "-"))



# Exploring the features

str(glio_clin_surgery)
str(glio_clin_case)
str(glio_bio_sam)
str(glio_tumor_pairs)
str(glio_trans_sub)


# Merging the data to get all the features we need

glio_merged <- glio_clin_case %>% 
  left_join(glio_bio_sam, by = "case_barcode")



glio_merged <- glio_merged %>% 
  left_join(glio_clin_surgery, by = "sample_barcode")


# Transform the long data in wide data

glio_trans_sub_wider <- glio_trans_sub %>%
  pivot_wider(
    names_from = signature_name,
    values_from = c(p_value, enrichment_score)
  )

# Merge

glio_merged <- glio_merged %>% 
  left_join(glio_trans_sub_wider, by = "sample_barcode", relationship = "many-to-many")


# We need only the information of Tumor primary (TP)
glio <- glio_merged %>% 
  filter(sample_type == "TP")


# Inspecting the data before select all data

glio %>% 
  select(-case_id,
         -case_source,
         -sample_id,
         -sample_barcode,
         -comments) %>% 
  summarytools::dfSummary()


# Select only the variables we will use in the ML

glio <- glio %>% 
  select(case_id,                           
         case_sex,
         case_age_diagnosis_years,
         case_vital_status,
         case_overall_survival_mo,
         surgery_location,
         treatment_tmz,
         treatment_radiotherapy,
         p_value_Proneural,
         p_value_Classical, 
         p_value_Mesenchymal, 
         enrichment_score_Proneural, 
         enrichment_score_Classical, 
         enrichment_score_Mesenchymal) %>%
  mutate(across(where(is.character), as.factor)) %>%   # Transform in factor
  mutate(treatment_tmz = as.factor(treatment_tmz),
         treatment_radiotherapy = as.factor(treatment_radiotherapy),
         case_overall_survival_mo = as.numeric(case_overall_survival_mo)
         )
  

glio <- glio %>% 
  mutate(
    #Creating the risk based on median survival
    
    death_risk = as.factor(ifelse(
      case_overall_survival_mo > 14.6, "Low", "High")),
    # Defining the molecular subtype pattern based on p value and enrichment score
    
    enrichment_score_Proneural = ifelse(p_value_Proneural < 0.05,
                                        enrichment_score_Proneural, 0),
    enrichment_score_Mesenchymal = ifelse(p_value_Mesenchymal < 0.05,
                                          enrichment_score_Mesenchymal, 0),
    enrichment_score_Classical = ifelse(p_value_Classical < 0.05,
                                        enrichment_score_Classical, 0)
  ) %>% 
  mutate(
    mole = case_when(
      enrichment_score_Proneural > enrichment_score_Mesenchymal &
        enrichment_score_Proneural > enrichment_score_Classical ~ "Proneural",
      enrichment_score_Mesenchymal > enrichment_score_Proneural &
        enrichment_score_Mesenchymal > enrichment_score_Classical ~ "Mesenchymal",
      enrichment_score_Classical > enrichment_score_Mesenchymal &
        enrichment_score_Classical > enrichment_score_Proneural ~ "Classical"
    ) 
  ) %>% 
  select(-p_value_Mesenchymal,
         -p_value_Proneural,
         -p_value_Classical,
         -enrichment_score_Proneural,
         -enrichment_score_Mesenchymal,
         -enrichment_score_Classical
         )


# --- Exploratory analysis --- #

# Remove all NAs

glio <- glio %>% 
  drop_na()

# Summarize the data

glio %>% 
  dfSummary()



# --- plots --- #
# Histogram for Age at Diagnosis
ggplot(glio, aes(x = case_age_diagnosis_years)) +
  geom_histogram(binwidth = 5, fill = "skyblue", color = "black", alpha = 0.7) +
  theme_minimal() +
  labs(title = "Distribution of Age at Diagnosis", x = "Age (Years)", y = "Frequency")

# Histogram for Overall Survival
ggplot(glio, aes(x = case_overall_survival_mo)) +
  geom_histogram(binwidth = 5, fill = "salmon", color = "black", alpha = 0.7) +
  theme_minimal() +
  labs(title = "Distribution of Overall Survival", x = "Months", y = "Frequency")

# Categorical features

# Sex
p1 <- ggplot(glio, aes(x = case_sex)) +
  geom_bar(fill = "#66c2a5", color = "black", alpha = 0.8) +
  theme_minimal() +
  labs(title = "Case Sex", x = "Sex", y = "Count")

# Treatment TMZ 
p2 <- ggplot(glio, aes(x = factor(treatment_tmz))) +
  geom_bar(fill = "#fc8d62", color = "black", alpha = 0.8) +
  theme_minimal() +
  labs(title = "Treatment: TMZ", x = "Received TMZ (0=No, 1=Yes)", y = "Count")

# Treatment Radiotherapy
p3 <- ggplot(glio, aes(x = factor(treatment_radiotherapy))) +
  geom_bar(fill = "#8da0cb", color = "black", alpha = 0.8) +
  theme_minimal() +
  labs(title = "Treatment: Radiotherapy", x = "Received Radiotherapy (0=No, 1=Yes)", y = "Count")

# Surgery Location
p4 <- glio %>%
  count(surgery_location) %>%
  # Sort by frequency so the bars look clean
  mutate(surgery_location = reorder(surgery_location, n)) %>%
  ggplot(aes(x = surgery_location, y = n)) +
  geom_col(fill = "#e78ac3", color = "black", alpha = 0.8) +
  coord_flip() + # Flips to horizontal for readability of long names
  theme_minimal() +
  labs(title = "Surgery Location", x = "Location", y = "Count")

p5 <- ggplot(glio, aes(x = factor(mole))) +
  geom_bar(fill = "#8da", color = "black", alpha = 0.8) +
  theme_minimal() +
  labs(title = "Molecular subtype", x = "Pattern", y = "Count")

p6 <- ggplot(glio, aes(x = factor(death_risk))) +
  geom_bar(fill = "#e78", color = "black", alpha = 0.8) +
  theme_minimal() +
  labs(title = "Risk of death", x = "Risk", y = "Count") 

p7 <-  ggplot(glio, aes(x = factor(case_vital_status))) +
  geom_bar(fill = "#8da", color = "black", alpha = 0.8) +
  theme_minimal() +
  labs(title = "Survival data", x = "Pattern", y = "Count")

(p1 | p2 | p3) / (p4 | p5) / (p6 | p7) # Plot all together



# Survival analysis (Kaplan-Meier & Median Survival)

# Create a numeric event column: 1 for dead (event occurred), 0 for alive (censored)
glio$event <- ifelse(glio$case_vital_status == "dead", 1, 0)

# Fit the basic Kaplan-Meier survival model for the overall cohort
surv_fit <- survfit(Surv(case_overall_survival_mo, event) ~ 1, data = glio)

# Get the exact Median Survival and 95% Confidence Intervals
print(surv_fit)

# Plot the Kaplan-Meier Survival Curve
ggsurvplot(
  surv_fit, 
  data = glio, 
  conf.int = TRUE,        
  risk.table = TRUE,        
  title = "Kaplan-Meier Overall Survival Estimate", 
  xlab = "Time (Months)", 
  ylab = "Survival Probability",
  palette = "navy",
  ggtheme = theme_minimal()
)


