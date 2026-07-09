
# --- Selecting only the non-censored data --- #

glio_class_ml <- glio %>% 
  filter(!(case_vital_status == "alive")) %>% # Remove all incomplete data
  mutate(death_risk = factor(death_risk, levels = c("High", "Low"))) %>% 
  select(-case_overall_survival_mo,
         -case_vital_status,
         -event,
         -case_id)



# --- Data partition using bootstrap --- #

# To reprodutibility

seed  <- 42 # reprodutibility
B     <- 20 # number of bootstraping


# Run the Random Forest evaluation

# Train the first Random Forest model
# Generate and save the splits (using your previous function)
my_bootstrap_data <- generate_bootstrap_splits(
  df = glio_class_ml, 
  target_col = "death_risk", 
  B = B, 
  seed = seed, 
  n_show = 0, 
  verbose = TRUE 
)


#  Run the Random Forest evaluation
set.seed(seed)

rf_results <- evaluate_rf_bootstrap(
  bootstrap_splits = my_bootstrap_data, 
  target_col = "death_risk",
  verbose = TRUE 
)

# View the final validation parameters dataframe
print(rf_results$validation_metrics)


# Train your standard Random Forest model
rf_formula <- as.formula("death_risk ~ .")
train_set <- my_bootstrap_data[[17]]$train # Recover the best one
test_set <- my_bootstrap_data[[17]]$test

min_class_size <- min(table(train_set$death_risk)) 


set.seed(seed)


rf_model <- randomForest(rf_formula, 
                         ntree = 1000, 
                         replace = TRUE,
                         data = train_set,
                         sampsize = c(min_class_size,            
                                      min_class_size),
                         cutoff = c("Low" = 0.5, "High" = 0.5),
                         importance = TRUE)


# Prediction and metrics

prediction <- predict(rf_model, newdata = test_set)
cm <- confusionMatrix(prediction, test_set$death_risk, mode = "everything")

cm


# Since you used importance = TRUE when training the model, you can plot this directly:
varImpPlot(rf_model, 
           main = "Top Variables Predicting Death Risk",
           col = "darkred", 
           pch = 16)

# Plot the error rate across the trees
plot(rf_model, main = "Random Forest Error Rate")

# Add a legend so you know which line is which
legend("topright", 
       colnames(rf_model$err.rate), 
       col = 1:3, # Default colors used by the plot
       lty = 1:3)


