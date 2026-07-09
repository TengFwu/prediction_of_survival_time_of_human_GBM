# --- Regression data split --- #

glio_reg_ml <- glio 

# Getting the data for regression model
df <- glio_reg_ml %>%
  mutate(
    Event = ifelse(grepl("dead", case_vital_status), 1, 0),
    Time = case_overall_survival_mo
  ) %>%
  select(-case_vital_status, -case_overall_survival_mo, -death_risk, -case_id, -event) %>% 
  mutate(across(where(is.character), as.factor))

# Data partition considering the censored cases
set.seed(seed)
train_frac <- 0.7

idx1 <- which(df$Event == 1)
idx0 <- which(df$Event == 0)

train_idx <- c(sample(idx1, ceiling(length(idx1) * train_frac)),
               sample(idx0, ceiling(length(idx0) * train_frac)))

train <- df[train_idx, , drop = FALSE]
test  <- df[-train_idx, , drop = FALSE]

cat("Train:", nrow(train), "Test:", nrow(test), "\n")
cat("Events (Train):", sum(train$Event == 1), "Cens (Train):", sum(train$Event == 0), "\n")
cat("Events (Test):", sum(test$Event == 1), "Cens (Test):", sum(test$Event == 0), "\n")

# Tuning the model

# Formula
covars <- setdiff(names(df), c("Time", "Event"))
f_rsf  <- as.formula(paste0("Surv(Time, Event) ~ ", paste(covars, collapse = " + ")))

# Tuning
set.seed(seed)

do_tuning <- TRUE

if (do_tuning) {
  tune_obj <- tune.rfsrc(
    formula = f_rsf,
    data = train,
    ntreeitry = 5000,
    stepFactor = 1.5,
    improve = 1e-5,
    trace = TRUE,
    na.action = "na.impute"
  )
  mtry_opt     <- tune_obj$optimal[["mtry"]]
  nodesize_opt <- tune_obj$optimal[["nodesize"]]
} else {
  mtry_opt     <- max(1, floor(sqrt(length(covars))))
  nodesize_opt <- 15
}

cat("mtry =", mtry_opt, "nodesize =", nodesize_opt, "\n")

# Fitting
set.seed(seed)
rsf_fit <- rfsrc(
  formula = f_rsf,
  data = train,
  ntree = 5000,
  mtry = mtry_opt,
  nodesize = nodesize_opt,
  nsplit = 20,
  importance = "permute",
  forest = TRUE,
  na.action = "na.impute"
)

print(rsf_fit)

# Prediction with the best model

# Prediction on Test Data
rsf_pred <- predict(rsf_fit, newdata = test)
time_rsf <- rsf_pred$time.interest
Smat     <- rsf_pred$survival
Smean    <- colMeans(Smat)

# Kaplan-Meier on Test Data
km     <- survfit(Surv(Time, Event) ~ 1, data = test)
km_sum <- summary(km)

# Kaplan-Meier x RSF 
df_rsf  <- data.frame(time = time_rsf, surv = Smean, Model = "Mean RSF Predicted Survival")
df_km   <- data.frame(time = km_sum$time, surv = km_sum$surv, Model = "KM (Test)")
plot_df <- bind_rows(df_rsf, df_km)

p_km <- ggplot(plot_df, aes(x = time, y = surv, color = Model)) +
  geom_step(linewidth = 0.5) +
  scale_color_manual(
    values = c("Mean RSF Predicted Survival" = "red", "KM (Test)" = "black"),
    labels = c("RSF: Mean Predicted Survival", "Kaplan-Meier: Empirical Survival")
  ) +
  labs(x = "Time", y = expression(hat(S)(t)), color = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.text = element_text(size = 11))

print(p_km)

# Predicted Cumulative Incidence 
df_rsf_risk  <- data.frame(time = time_rsf, risk = 1 - Smean, Model = "Mean RSF Predicted Risk")
df_km_risk   <- data.frame(time = km_sum$time, risk = 1 - km_sum$surv, Model = "1 - KM (Test)")
plot_df_risk <- bind_rows(df_rsf_risk, df_km_risk)

p_inc <- ggplot(plot_df_risk, aes(x = time, y = risk, color = Model)) +
  geom_step(linewidth = 0.5) +
  scale_color_manual(
    values = c("Mean RSF Predicted Risk" = "#D73027", "1 - KM (Test)" = "#1A1A1A"),
    labels = c("RSF: Mean Predicted Cumulative Incidence", "Kaplan-Meier: Empirical Cumulative Incidence")
  ) +
  labs(x = "Time", y = expression(1 - hat(S)(t)), color = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.text = element_text(size = 11))

print(p_inc)



# Metrics


t_grid <- quantile(test$Time, probs = seq(0.2, 0.8, by = 0.1), na.rm = TRUE)
t_grid <- sort(unique(as.numeric(t_grid)))

sc <- Score(
  object = list(RSF = rsf_fit),
  formula = Surv(Time, Event) ~ 1,
  data = test,
  times = t_grid,
  metrics = c("brier", "auc"),
  summary = "risks",
  plots = "calibration",
  conf.int = TRUE,
  cens.model = "aalen",
  conservative = TRUE
)

print(sc)

# Harrell's C 
t_star      <- as.numeric(quantile(test$Time, probs = 0.6, na.rm = TRUE))
k_star      <- which.min(abs(time_rsf - t_star))
risk_tstar  <- 1 - Smat[, k_star] # Escalar de risco por sujeito
c_test      <- concordance(Surv(Time, Event) ~ risk_tstar, data = test)$concordance
cat("Harrell's C-index no Teste:", c_test, "\n")

# OOB Error Graphic 
oob_df <- tibble(ntree = seq_along(rsf_fit$err.rate), oob_error = rsf_fit$err.rate) %>% 
  filter(!is.na(oob_error))

p_oob <- ggplot(oob_df, aes(x = ntree, y = oob_error)) +
  geom_line(linewidth = 0.5, color = "black") +
  labs(x = "Number of Trees", y = "OOB Prediction Error (1 - Harrell's C)") +
  theme_classic(base_size = 11)

print(p_oob)

# Brier Score Graphic 
brier_df <- as.data.frame(sc$Brier$score) %>% 
  mutate(model = as.character(model), 
         model = recode(model, "Null model" = "Baseline (no predictors)", "RSF" = "RSF"))

brier_rsf  <- brier_df %>% filter(model == "RSF")
brier_null <- brier_df %>% filter(model == "Baseline (no predictors)")

p_brier <- ggplot(brier_df, aes(x = times, y = Brier, color = model, fill = model)) +
  geom_ribbon(data = brier_rsf, aes(x = times, ymin = lower, ymax = upper), fill = "#56B4E9", alpha = 0.05) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 2) +
  scale_color_manual(values = c("RSF" = "#56B4E9", "Baseline (no predictors)" = "#1A1A1A")) +
  labs(x = "Time", y = "Prediction Error (Brier score)", color = NULL, fill = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.text = element_text(size = 11))

print(p_brier)

# Variable Importance 
vimp    <- rsf_fit$importance
vimp_df <- tibble(variable = names(vimp), vimp = as.numeric(vimp)) %>% 
  arrange(desc(vimp))

p_vimp <- ggplot(vimp_df, aes(x = fct_reorder(variable, vimp), y = vimp)) +
  geom_col(fill = "#56B4E9") +
  coord_flip() +
  labs(x = NULL, y = "Permutation Variable Importance") +
  theme_classic(base_size = 11)

print(p_vimp)
