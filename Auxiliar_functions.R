# --- Functions to load --- #


# --- Data partition --- # 

# Create a function to use professor script

generate_bootstrap_splits <- function(df, target_col = NULL, B = 10, seed = 42, n_show = 10, verbose = TRUE) {
  
  set.seed(seed)
  n_samples <- nrow(df)
  
  # List to store the results for each iteration so you can use them later
  bootstrap_results <- list()
  
  for (b in 1:B) {
    # ---- Bootstrap Sample (With Replacement) ---- #
    train_indices <- sample(1:n_samples, size = n_samples, replace = TRUE)
    train_set     <- df[train_indices, , drop = FALSE]
    
    # ---- OOB Set (Out-Of-Bag) ---- #
    oob_indices   <- setdiff(1:n_samples, unique(train_indices))
    test_set      <- df[oob_indices, , drop = FALSE]
    
    # Store the sets in our results list
    bootstrap_results[[b]] <- list(
      train = train_set,
      test = test_set,
      oob_indices = oob_indices
    )
    
    # ---- Textual Summary (Only prints if verbose = TRUE) ---- #
    if (verbose) {
      cat(
        " # ----------------------------------------------------------------- #\n",
        sprintf("# Summary of Data Splitting via Bootstrap (Iteration %d of %d) #\n", b, B),
        "# ----------------------------------------------------------------- #\n\n",
        
        "Reproducibility:\n",
        sprintf("  - Random Seed: %d\n\n", seed),
        
        "Subset Sizes:\n",
        sprintf("  - Training (bootstrap): %d observations (With replacement)\n", nrow(train_set)),
        sprintf("  - Test (OOB):             %d observations (%.1f%% of total)\n\n",
                nrow(test_set),
                100 * nrow(test_set) / n_samples),
        
        "Resampling Behavior:\n",
        sprintf("  - No. of distinct observations in training: %d (%.1f%%)\n",
                length(unique(train_indices)),
                100 * length(unique(train_indices)) / n_samples),
        sprintf("  - No. of repetitions in training:           %d\n\n",
                nrow(train_set) - length(unique(train_indices)))
      )
      
      # ---- Class Distribution (Only if target_col is provided) ---- #
      if (!is.null(target_col) && target_col %in% colnames(df)) {
        cat("Class Distribution (Training — bootstrap):\n")
        cat(paste("",
                  capture.output(
                    cbind(
                      Frequency = table(train_set[[target_col]]),
                      Percentage = round(100 * prop.table(table(train_set[[target_col]])), 1)
                    )
                  ),
                  collapse = "\n"
        ))
        
        cat("\n\n Class Distribution (Test — OOB):\n")
        if (nrow(test_set) > 0) {
          cat(paste("",
                    capture.output(
                      cbind(
                        Frequency = table(test_set[[target_col]]),
                        Percentage = round(100 * prop.table(table(test_set[[target_col]])), 1)
                      )
                    ),
                    collapse = "\n"
          ))
        } else {
          cat("  - (OOB set empty in this iteration)\n")
        }
        cat("\n")
      }
      
      # ---- Table Preview ---- #
      train_view <- head(train_set, n_show)
      test_view  <- head(test_set,  n_show)
      
      cat("\n Table (Sample) — Training Set (Bootstrap):\n")
      print(train_view, row.names = TRUE)
      
      cat("\n Table (Sample) — Test Set (OOB):\n")
      if (nrow(test_view) > 0) {
        print(test_view, row.names = TRUE)
      } else {
        cat("  (OOB empty in this iteration)\n")
      }
      cat("\n\n=====================================================================\n\n")
    }
  }
  
  # Return the data invisibly so it doesn't flood the console if assigned to a variable
  invisible(bootstrap_results)
}



# --- Training model using bootstrap data --- #

evaluate_rf_bootstrap <- function(bootstrap_splits, target_col, verbose = TRUE) {
  
  # 1. Initialize storage for our results
  cm_list <- list()
  metrics_df <- data.frame()
  
  # 2. Create the formula dynamically
  rf_formula <- as.formula(paste(target_col, "~ .")) 
  
  for (b in seq_along(bootstrap_splits)) {
    
    # Extract the training and testing sets for this specific iteration
    train_set <- bootstrap_splits[[b]]$train
    test_set  <- bootstrap_splits[[b]]$test
    
    # Skip if OOB is empty (rare, but good for safety)
    if (nrow(test_set) == 0) {
      warning(sprintf("Iteration %d has an empty test set. Skipping.", b))
      next
    }
    
    # 3. Train the Random Forest Model
    # We use the training set from the current bootstrap iteration
    min_class_size <- min(table(train_set[[target_col]])) # Not necessary
    
    rf_model <- randomForest(rf_formula, 
                             data = train_set,
                             cutoff = c("High" = 0.5, "Low" = 0.5),
                             ntree = 1000,
                             replace = TRUE,
                             #sampsize = c(min_class_size,            # Not necessary
                                         # min_class_size),
                             importance = TRUE)
    
    # 4. Make Predictions on the OOB (test) set
    predictions <- predict(rf_model, newdata = test_set)
    
    # Ensure the prediction factors match the test set factors perfectly
    predictions <- factor(predictions, levels = levels(test_set[[target_col]]))
    
    # 5. Generate Confusion Matrix and Metrics using caret
    cm <- confusionMatrix(predictions, test_set[[target_col]], mode = "everything", positive = "High")
    
    # Store the raw confusion matrix table
    cm_list[[b]] <- cm$table
    
    # Extract metrics safely
    overall_metrics <- cm$overall
    class_metrics   <- cm$byClass
    
    # Create a single row of metrics for this iteration
    iter_metrics <- data.frame(
      Iteration      = b,
      Accuracy       = round(overall_metrics["Accuracy"], 4),
      Kappa          = round(overall_metrics["Kappa"], 4),
      Sensitivity    = round(class_metrics["Sensitivity"], 4),
      F1             = round(class_metrics["F1"], 4),
      Specificity    = round(class_metrics["Specificity"], 4),
      Pos_Pred_Value = round(class_metrics["Pos Pred Value"], 4),
      Neg_Pred_Value = round(class_metrics["Neg Pred Value"], 4),
      row.names      = NULL
    )
    
    # Append to our main dataframe
    metrics_df <- rbind(metrics_df, iter_metrics)
    
    # 6. Print the Confusion Matrix if verbose is TRUE
    if (verbose) {
      cat("\n======================================================\n")
      cat(sprintf(" Confusion Matrix - Bootstrap Iteration: %d \n", b))
      cat("======================================================\n")
      print(cm$table)
    }
  }
  
  if (verbose) {
    cat("\n\n======================================================\n")
    cat(" Random Forest Bootstrap Evaluation Complete! \n")
    cat("======================================================\n\n")
  }
  
  # Return a list containing both the matrices and the dataframe
  return(list(
    confusion_matrices = cm_list,
    validation_metrics = metrics_df
  ))
}





