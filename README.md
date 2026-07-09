# Supervised Machine Learning Applied to Health Data: Glioblastoma Survival Analysis

## 📌 Project Overview
This project aims to predict the death risk of patients diagnosed with glioblastoma using clinical and molecular data.

Academic Context: This project was created for the Machine Learning Portfolio discipline at UNESP (São Paulo State University), specifically for the Supervised Learning Applied to Biological and Health Data module.

Group 4:  Iris Moreira da Silva,  Joyce Alessandra Lima, Teng Fwu Shing

Professor: Ricardo Puziol de Oliveira

The median survival for glioblastoma patients is historically estimated to be 14.6 months. This project applies two distinct Machine Learning approaches—Classification and Survival Regression—to analyze patient outcomes.

## 🎯 Objective
* Can we predict the death risk of patients diagnosed with glioblastoma using clinical and molecular data?
* **Low risk:** Survival of more than 14.6 months.
* **High risk:** Survival of less than 14.6 months.

## 📊 Data Source
* Data is sourced from **The Glioma Longitudinal Analysis Consortium** via Synapse. 
* The analysis is strictly filtered to cases with the WHO classification of **"Glioblastoma, IDH-wildtype"**.
* The dataset encompasses clinical records, surgical records, biological sample information, tumor pairs, and transcriptional subtypes.

## 🛠️ Technologies & Libraries Used
This project is built in R. Key packages include:
* **Data Manipulation & EDA:** `tidyverse`, `patchwork`, `summarytools`, `forcats`.
* **Machine Learning & Modeling:** `caret`, `randomForest`, `rpart`, `randomForestSRC`, `riskRegression`.
* **Survival Analysis:** `survival`, `survminer`.
* **Evaluation:** `pROC`.

## 🚀 Methodology

### 1. Data Preprocessing & Exploratory Analysis
* Filtered raw data to focus exclusively on primary tumors (Sample Type: TP) and IDH-wildtype Glioblastoma.
* Missing values (NAs) were removed prior to model training.
* Created categorical risk labels based on the 14.6-month survival median.
* Defined molecular subtype patterns (Proneural, Mesenchymal, Classical) based on p-values and enrichment scores.

### 2. Random Forest Classification
* **Target:** Predict "High" vs "Low" death risk (excluding censored/alive data).
* **Resampling:** Utilized a custom bootstrap splitting function with 20 iterations to generate robust training and Out-Of-Bag (OOB) test sets.
* **Model:** A Random Forest classifier was trained with 1000 trees.
* **Evaluation:** Confusion matrices were generated alongside metrics such as Accuracy, Kappa, Sensitivity, Specificity, and F1-score. Variable importance was also plotted.

### 3. Random Survival Forest (RSF) Regression
* **Target:** Predict time-to-event (Overall survival months and vital status event) including censored cases.
* **Data Split:** A 70/30 train-test split was used, stratified by the event occurrence.
* **Hyperparameter Tuning:** Tuned `mtry` and `nodesize` using a step factor approach.
* **Model:** Fitted an RSF model with 5000 trees.
* **Evaluation:** Evaluated using Kaplan-Meier empirical survival comparisons, Harrell's C-index, and Brier Scores across a specified time grid.

## ⚙️ How to Run
1. Ensure you have a Synapse account and generate an authentication token.
2. Add your token to the `synapser::synLogin(authToken = "")` function.
3. Run the scripts sequentially: load functions, extract/preprocess data, and execute the classification and survival modeling scripts.
