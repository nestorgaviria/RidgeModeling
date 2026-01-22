# Functions developed by Nestor Gaviria Lugo
# neg.mail@protonmail.com
# Last update January 12th 2026
print(">>> Loading main analysis function")

#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#*****************   THE ANALYSIS ENGINE  *****************
#*#***********************   ⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇︎    ****************************** 
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
run_analysis_engine <- function(df, model_list, dataset_name, cfg) {
  
  # START TIMER
  start_time <- Sys.time()
  print(paste(">>> Processing:", dataset_name, "| N =", nrow(df)))
  print(paste("    Started at:", start_time))
  
  # --- PARALLELIZATION SETUP ----------------------------------------------
  # Detect cores (leave 1 free for OS/Stability)
  num_cores <- parallel::detectCores(logical = FALSE) - 1
  cl <- makePSOCKcluster(num_cores)
  registerDoParallel(cl)
  print(paste("    >>> Parallel Cluster Initiated with", num_cores, "cores."))
  # # ----------------------------------------------------------------------------
  
  
  # 1. Transform Target
  y_col <- cfg$response_var
  if(cfg$response_transform == "log") {
    df$target_y <- log(df[[y_col]])
  } else {
    df$target_y <- df[[y_col]]
  }
  
  # 1. DEFINE GROUPS
  
  # Group A: Strictly Positive Physical Magnitudes -> Log(x)
  log_vars <- cfg$Positive_to_Log
  
  # Group B: Proportions (0 to 1) -> Logit(x)
  # NOTE: We handle 0s and 1s by squeezing the data slightly [0.001, 0.999]
  logit_vars <- cfg$Proportions_to_Logit
  
  # 2. APPLY TRANSFORMATIONS
  
  # A. Apply Log (with safety)
  for(col in log_vars) {
    if(col %in% names(df)) {
      # If Kelvin or similar is present, it's positive. If PGA has 0, replace with tiny value.
      vals <- df[[col]]
      if(any(vals <= 0, na.rm=TRUE)) {
        vals <- ifelse(vals <= 0, min(vals[vals>0], na.rm=TRUE)/2, vals) # Impute tiny value
      }
      df[[paste0("log_", col)]] <- log(vals)
    }
  }
  
  # B. Apply Logit (with safety squeezing)
  for(col in logit_vars) {
    if(col %in% names(df)) {
      vals <- df[[col]]
      
      # Proportions often come as 0-100 or 0-1. Normalize to 0-1 first if needed.
      if(max(vals, na.rm=TRUE) > 1) vals <- vals / 100
      
      # Squeeze strictly inside (0,1) to avoid Inf
      epsilon <- 1e-5
      vals <- pmax(epsilon, pmin(1 - epsilon, vals))
      
      # Logit Transform: log( p / (1-p) )
      df[[paste0("logit_", col)]] <- log(vals / (1 - vals))
    }
  }
  
  # FIX WARNINGS: Convert to standard data.frame (removes tibble rowname issues)
  df <- as.data.frame(df)
  
  # =========================================================
  # 2.-- SENSITIVITY ANALYSIS LOOP ---
  # =========================================================
  # We test multiple fold strategies to prove robustness
  folds_to_test <- cfg$cv_folds
  
  # Limit folds if N is very small (e.g. can't do 5 folds on 4 samples)
  max_folds_possible <- floor(nrow(df) / 2) # Ensure at least 2 samples per fold
  folds_to_test <- folds_to_test[folds_to_test <= max_folds_possible]
  
  print(paste("    Running Sensitivity Analysis on Folds:", paste(folds_to_test, collapse=", ")))
  
  # Custom_metrics are define INSIDE the loop so the parallel computing can "see" 'cfg'
  # -----------------------------------------------------------
  custom_metrics_internal <- function(data, lev = NULL, model = NULL) {
    
    # 1. Real Space Calculations (Back-transformed, e.g., Tonnes)
    # data$obs and data$pred from caret are the *transformed* values (i.e., log)
    # We must rely on the global 'config' or pass the transform status.
    # Assuming the global 'config' is available and response_transform = "log"
    if(cfg$response_transform == "log") {
      real_obs <- exp(data$obs)
      real_pred <- exp(data$pred)
      log_obs  <- data$obs
      log_pred <- data$pred
    } else {
      real_obs <- data$obs
      real_pred <- data$pred
      log_obs  <- data$obs # log metrics will be same as real metrics if no transform
      log_pred <- data$pred
    }
    
    # --- REAL SPACE (Back-transformed, for Final Report R2/RMSE) ---
    rmse_real <- sqrt(mean((real_obs - real_pred)^2))
    mae_real  <- mean(abs(real_obs - real_pred))
    
    # --- LOG SPACE (Model's optimization space) ---
    sse_log <- sum((log_obs - log_pred)^2)
    sst_log <- sum((log_obs - mean(log_obs))^2)
    r2_log  <- 1 - (sse_log / sst_log)
    rmse_log <- sqrt(mean((log_obs - log_pred)^2))
    
    # --- RANK CORRELATION (Robustness Check) ---
    # Does the model correctly predict which catchments have high vs low erosion?
    spearman_rho <- cor(log_obs, log_pred, method = "spearman")
    # The output MUST be a named vector of metrics
    
    c(
      RMSE = rmse_log,        # Optimization Target
      Rsquared = r2_log,      # Physics Fit
      Spearman = spearman_rho,# Ranking Fit 
      
      RMSE_Real = rmse_real,  # Geomorphology real units Error
      MAE_Real = mae_real     # Robust Error 
    )
  }
  
  # ***  Initialize storage OUTSIDE the 'k-folds' loop ***
  df_model_metrics      <- data.frame()
  df_predictor_metrics  <- data.frame()
  
  for(k in folds_to_test) {
    print(paste("       > Running k =", k, "folds..."))
    
    # 2. Setup CV for this K
    # NOTE: allowParallel = TRUE is the default, but ensuring it here implies
    # caret will use the registered backend we set up above.
    tr_ctrl <- trainControl(
      method = "repeatedcv", 
      number = k, 
      repeats = cfg$cv_repeats, 
      savePredictions = "final", 
      summaryFunction = custom_metrics_internal,
      allowParallel = TRUE  # <--- Ensures caret uses the parallel cluster
    )
    
    # 3. Model Loop
    for (m_name in names(model_list)) {
      raw_preds <- model_list[[m_name]]
      final_preds <- c()
      
      # Select correct columns (Log, Logit, or Raw)
      for(p in raw_preds) {
        if(p %in% log_vars && paste0("log_", p) %in% names(df)) {
          final_preds <- c(final_preds, paste0("log_", p))
        } else if(p %in% logit_vars && paste0("logit_", p) %in% names(df)) {
          final_preds <- c(final_preds, paste0("logit_", p))
        } else {
          # Fallback (Categorical or untransformed)
          final_preds <- c(final_preds, p) 
        }
      }
      
      # ##### NOTE ON PARALLEL PROCESSING ######
      # Because seed is set here, caret generates sub-seeds for workers 
      # deterministically on the master before distribution.
      set.seed(cfg$master_seed)
      
      # 4. FIT WITH SCALING
      # preProcess will now scale the 'log_Slope' and the raw 'MAT' 
      # so they are comparable for the Ridge penalty.
      fit <- train(
        x = df[, final_preds],           #<--- Log-Logit Predictors used here
        y = df$target_y,
        method = "glmnet",
        metric = "RMSE",                # Optimizing Log-RMSE
        trControl = tr_ctrl,
        preProcess = c("center", "scale"),
        
        # --- REGULARIZATION DEFINITION ---
        # alpha = 0 is RIDGE. alpha = 1 is LASSO. alpha = 0.5 is ELASTIC NET.
        tuneGrid = expand.grid(alpha = 0, lambda = seq(0.001, 1, length = 30))
      )
      
      # --- A. CALCULATE AND STORE MODEL METRICS 
      # --------(TRAINING vs CV) ---
      
      # 1. Get CV Metrics (Predictive Power - The "Honest" Metric)
      best_perf <- fit$results[rownames(fit$bestTune), ]
      
      # Store Metrics (Tagging the K-Fold used)
      model_row <- data.frame(
        Dataset     = dataset_name,
        Model_ID    = m_name,
        K_Folds     = k,  # <--- NEW: Track which K was used
        Best_Lambda = fit$bestTune$lambda,
        
        CV_R2_Log   = best_perf$Rsquared,
        CV_Spearman = best_perf$Spearman,
        CV_RMSE_Real= best_perf$RMSE_Real,
        CV_MAE_Real = best_perf$MAE_Real
      )
      
      # *** ACCUMULATE RESULTS FOR ALL MODELS***
      df_model_metrics <- rbind(df_model_metrics, model_row)
      
      # --- B. STORE FEATURE/PREDICTOR IMPORTANCE & COEFFICIENTS ---
      # 1. Extract Coefficients from the Final Model
      # glmnet stores coefficients in a sparse matrix. We extract them for the best lambda.
      best_lambda <- fit$bestTune$lambda
      
      # coef() returns a matrix with row names = variable names
      raw_coefs <- coef(fit$finalModel, s = best_lambda)
      
      # Convert to a clean data frame
      coef_df <- data.frame(
        variable = rownames(raw_coefs),
        Coefficient = as.numeric(raw_coefs)
      ) %>%
        filter(variable != "(Intercept)") # Remove the intercept
      
      # 2. Run the Explainer
      explainer <- DALEX::explain(fit, data = df[, final_preds], y = df$target_y, verbose = FALSE)
      
      # 3. Calculate Permutation Importance (Using Log-RMSE default)
      vip <- model_parts(explainer, 
                         B = cfg$n_permutations, 
                         type = "difference")
      
      # 4. Merge Importance with Coefficients
      vip_clean <- as.data.frame(vip) %>%
        filter(!variable %in% c("_baseline_", "_full_model_")) %>%
        group_by(variable) %>%
        summarise(LnRMSE_increase = mean(dropout_loss), .groups='drop') %>%
        left_join(coef_df, by = "variable") %>%
        arrange(desc(LnRMSE_increase)) %>%
        mutate(
          Rank = row_number(),
          Recip_Rank = 1/Rank,
          Model_ID = m_name,
          K_Folds = k,     # <--- Track K
          Dataset = dataset_name
        )
      
      df_predictor_metrics <- rbind(df_predictor_metrics, vip_clean)
    }
  }
  
  # --- PARALLELIZATION TEARDOWN -------------------------------------------
  # Stop the cluster to free resources and reset backend to sequential
  stopCluster(cl)
  registerDoSEQ()
  print("    >>> Parallel Cluster Stopped.")
  
  # =========================================================
  # 4. CLEAN UP NAMES 
  # =========================================================
  # We strip the "log_" and "logit_" prefixes so the output 
  # matches the original input variable names.
  
  df_predictor_metrics$variable <- gsub("^log_|^logit_", "", df_predictor_metrics$variable)
  
  # =========================================================
  # 5. AGGREGATE MRR (Global Sensitivity) ACROSS ALL FOLDS
  # =========================================================
  # This makes the ranking robust to the choice of K
  # it averages the ranking of the predictors across ALL models and ALL K-folds
  
  df_mrr_summary <- df_predictor_metrics %>%
    group_by(variable, Dataset) %>%
    summarise(
      MRR_Global = mean(Recip_Rank), # Average across all Models AND all K-folds
      Selection_Count = n(),
      .groups = 'drop'
    )
  
  # 6. STOP TIMER & REPORT
  end_time <- Sys.time()
  duration <- round(difftime(end_time, start_time, units = "mins"), 2)
  print(paste("    Finished at:", end_time))
  print(paste("    Total Execution Time:", duration, "minutes"))
  
  return(list(
    models = df_model_metrics, 
    predictors = df_predictor_metrics, 
    mrr = df_mrr_summary
  ))
}

#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#******** *   Function to check duplicates in  models ensemble  *****************
#*#***********************   ⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇︎    ****************************** 
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
check_duplicates <- function(model_list) {
  
  # Convert each model to a sorted string signature
  signatures <- sapply(model_list, function(x) {
    paste(sort(x), collapse = "|")
  })
  
  # Find duplicates
  dup_signatures <- signatures[duplicated(signatures)]
  
  if(length(dup_signatures) == 0) {
    cat("✓ NO DUPLICATES FOUND\n")
    cat("Total unique models:", length(model_list), "\n")
    return(invisible(NULL))
  } else {
    cat("✗ DUPLICATES DETECTED!\n")
    cat("Number of duplicate models:", length(dup_signatures), "\n\n")
    
    # Show which models are duplicates
    for(sig in unique(dup_signatures)) {
      dup_names <- names(signatures)[signatures == sig]
      cat("Duplicate set:\n")
      cat("  Models:", paste(dup_names, collapse = ", "), "\n")
      cat("  Variables:", gsub("\\|", ", ", sig), "\n\n")
    }
    
    return(dup_signatures)
  }
}

#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#*****************   Function to generate the models ensemble  *****************
#***********************   checks for duplicates  *************************
#*#***********************   ⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇︎    ****************************** 
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈

# IMPROVED VERSION: Prevents duplicates
generate_models_ensemble_no_duplicates <- function(pool, n_random_models, n_subsets=2, seed) {
  set.seed(seed)
  model_list <- list()
  
  # Track unique model signatures
  used_signatures <- character(0)
  
  # Helper function to create signature
  make_signature <- function(vars) {
    paste(sort(vars), collapse = "|")
  }
  
  # Helper function to add model (only if unique)
  add_model <- function(name, vars) {
    sig <- make_signature(vars)
    if(!(sig %in% used_signatures)) {
      model_list[[name]] <<- vars
      used_signatures <<- c(used_signatures, sig)
      global_counts[vars] <<- global_counts[vars] + 1
      return(TRUE)
    }
    return(FALSE)
  }
  
  # 1. SETUP
  all_preds <- unlist(pool, use.names = FALSE)
  pred_class_map <- data.frame(
    predictor = all_preds,
    class = rep(names(pool), lengths(pool)),
    stringsAsFactors = FALSE
  )
  
  # Global Usage Tracker
  global_counts <- setNames(rep(0, length(all_preds)), all_preds)
  
  print(">>> Initializing Experiment Suite (Minimum 2 Predictors per Model)...")
  
  # =========================================================
  # STEP 0: GENERATE REFERENCE MODELS (End-Members)
  # =========================================================
  
  class_names <- names(pool)
  
  for(cls in class_names) {
    class_vars <- pool[[cls]]
    n_vars <- length(class_vars)
    
    if(n_vars < 2) next 
    
    # A. The "Full" End-Member
    model_name_full <- paste0("Ref_Full_", cls)
    add_model(model_name_full, class_vars)
    
    # B. The "Subset" End-Members
    for(k in 1:n_subsets) {
      
      # Try up to 10 times to generate a unique subset
      attempts <- 0
      while(attempts < 10) {
        upper_limit <- max(2, floor(n_vars * 0.6))
        
        if(upper_limit == 2) {
          sub_size <- 2
        } else {
          sub_size <- sample(2:upper_limit, 1)
        }
        
        subset_vars <- sample(class_vars, sub_size)
        
        if(add_model(paste0("Ref_Sub", k, "_", cls), subset_vars)) {
          break  # Successfully added unique model
        }
        attempts <- attempts + 1
      }
    }
  }
  
  print(paste("    Created References. Generating", n_random_models, "Interaction Models..."))
  
  # =========================================================
  # STEP 1: GENERATE BALANCED RANDOM MODELS (Interactions)
  # =========================================================
  
  successful_models <- 0
  max_attempts <- n_random_models * 5  # Allow more attempts
  attempt <- 0
  
  while(successful_models < n_random_models && attempt < max_attempts) {
    attempt <- attempt + 1
    
    # A. Determine Size (Range 3 to 9)
    target_size <- sample(3:9, 1, prob = c(0.1, 0.25, 0.3, 0.2, 0.1, 0.025, 0.025))
    
    current_model <- c()
    current_classes <- c()
    
    # B. Fill Slots
    while(length(current_model) < target_size) {
      
      candidates <- setdiff(all_preds, current_model)
      
      # Class Constraints (Max 2 per class)
      if(length(current_classes) > 0) {
        cls_counts <- table(current_classes)
        full_classes <- names(cls_counts)[cls_counts >= 2]
        cand_classes <- pred_class_map$class[match(candidates, pred_class_map$predictor)]
        candidates <- candidates[!(cand_classes %in% full_classes)]
      }
      
      if(length(candidates) == 0) break
      
      # Weights
      cand_usage <- global_counts[candidates]
      weights <- 1 / (1 + cand_usage)^2 
      
      selected <- sample(candidates, 1, prob = weights)
      current_model <- c(current_model, selected)
      
      selected_cls <- pred_class_map$class[match(selected, pred_class_map$predictor)]
      current_classes <- c(current_classes, selected_cls)
    }
    
    # Ensure minimum 2 variables
    while(length(current_model) < 2) {
      candidates <- setdiff(all_preds, current_model)
      if(length(candidates) == 0) break
      forced_pick <- sample(candidates, 1)
      current_model <- c(current_model, forced_pick)
    }
    
    # Try to add model (only if unique)
    if(add_model(paste0("Rand_", successful_models + 1), current_model)) {
      successful_models <- successful_models + 1
    }
  }
  
  if(successful_models < n_random_models) {
    warning(paste("Only generated", successful_models, "unique models out of", 
                  n_random_models, "requested"))
  }
  
  # =========================================================
  # DIAGNOSTICS
  # =========================================================
  usage_stats <- as.data.frame(global_counts)
  colnames(usage_stats) <- "Times_Selected"
  
  print("--- Balance Check (Top 5 & Bottom 5) ---")
  print(head(usage_stats[order(usage_stats$Times_Selected), , drop=FALSE], 5))
  print(tail(usage_stats[order(usage_stats$Times_Selected), , drop=FALSE], 5))
  
  print(paste("\n>>> Total unique models generated:", length(model_list)))
  
  return(model_list)
}

# USAGE EXAMPLE:
Models_ensmbl <- generate_models_ensemble_no_duplicates(pool, n_random_models = 1000, 
                                                        n_subsets = 2, seed = 444)
check_duplicates(Models_ensmbl)
check_duplicates(Mdls_ensemble)


#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#*****************   Function to generate the models ensemble  *****************
#*#***********************   ⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇︎    ****************************** 
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈

print(">>> Loading Function to generate models ensemble")

generate_models_ensemble <- function(pool, n_random_models, n_subsets=2, seed) {
  set.seed(seed)
  model_list <- list()
  
  # 1. SETUP
  all_preds <- unlist(pool, use.names = FALSE)
  pred_class_map <- data.frame(
    predictor = all_preds,
    class = rep(names(pool), lengths(pool)),
    stringsAsFactors = FALSE
  )
  
  # Global Usage Tracker
  global_counts <- setNames(rep(0, length(all_preds)), all_preds)
  
  print(">>> Initializing Experiment Suite (Minimum 2 Predictors per Model)...")
  
  # =========================================================
  # STEP 0: GENERATE REFERENCE MODELS (End-Members)
  # =========================================================
  
  class_names <- names(pool)
  
  for(cls in class_names) {
    class_vars <- pool[[cls]]
    n_vars <- length(class_vars)
    
    # --- SAFETY CHECK ---
    # If a class has fewer than 2 vars total, we can't build a 2-var model.
    # (Your current pool is fine, but this prevents future crashes)
    if(n_vars < 2) next 
    
    # A. The "Full" End-Member
    model_name_full <- paste0("Ref_Full_", cls)
    model_list[[model_name_full]] <- class_vars
    global_counts[class_vars] <- global_counts[class_vars] + 1
    
    # B. The "Subset" End-Members
    for(k in 1:n_subsets) {
      
      # --- FIX FOR THE R SAMPLE() TRAP ---
      # We define the range of possible sizes explicitly
      upper_limit <- max(2, floor(n_vars * 0.6))
      
      if(upper_limit == 2) {
        sub_size <- 2 # Force exactly 2 if the calculation yields 2
      } else {
        sub_size <- sample(2:upper_limit, 1)
      }
      
      # Sample the variables
      subset_vars <- sample(class_vars, sub_size)
      
      model_list[[paste0("Ref_Sub", k, "_", cls)]] <- subset_vars
      global_counts[subset_vars] <- global_counts[subset_vars] + 1
    }
  }
  
  print(paste("    Created References. Generating", n_random_models, "Interaction Models..."))
  
  # =========================================================
  # STEP 1: GENERATE BALANCED RANDOM MODELS (Interactions)
  # =========================================================
  
  for(i in 1:n_random_models) {
    
    # A. Determine Size (Range 3 to 9) -> Safe, always > 2
    target_size <- sample(3:9, 1, prob = c(0.1, 0.25, 0.3, 0.2, 0.1, 0.025, 0.025))
    
    current_model <- c()
    current_classes <- c()
    
    # B. Fill Slots
    while(length(current_model) < target_size) {
      
      candidates <- setdiff(all_preds, current_model)
      
      # Class Constraints (Max 2 per class)
      if(length(current_classes) > 0) {
        cls_counts <- table(current_classes)
        full_classes <- names(cls_counts)[cls_counts >= 2]
        cand_classes <- pred_class_map$class[match(candidates, pred_class_map$predictor)]
        candidates <- candidates[!(cand_classes %in% full_classes)]
      }
      
      if(length(candidates) == 0) break
      
      # Weights
      cand_usage <- global_counts[candidates]
      weights <- 1 / (1 + cand_usage)^2 
      
      selected <- sample(candidates, 1, prob = weights)
      current_model <- c(current_model, selected)
      
      selected_cls <- pred_class_map$class[match(selected, pred_class_map$predictor)]
      current_classes <- c(current_classes, selected_cls)
    }
    
    # --- FINAL SAFETY CHECK ---
    # If the logic somehow produced a model with < 2 vars (very rare),
    # we force-add a random variable from any valid class to reach 2.
    while(length(current_model) < 2) {
      candidates <- setdiff(all_preds, current_model)
      if(length(candidates) == 0) break # Should never happen
      forced_pick <- sample(candidates, 1)
      current_model <- c(current_model, forced_pick)
    }
    
    global_counts[current_model] <- global_counts[current_model] + 1
    model_list[[paste0("Rand_", i)]] <- current_model
  }
  
  # =========================================================
  # DIAGNOSTICS
  # =========================================================
  usage_stats <- as.data.frame(global_counts)
  colnames(usage_stats) <- "Times_Selected"
  
  print("--- Balance Check (Top 5 & Bottom 5) ---")
  print(head(usage_stats[order(usage_stats$Times_Selected), , drop=FALSE], 5))
  print(tail(usage_stats[order(usage_stats$Times_Selected), , drop=FALSE], 5))
  
  return(model_list)
}

#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#*****************   Function to check dataset completenes  *****************
#*#***********************   ⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇︎    ****************************** 
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
print(">>> Loading Function to check that datasets are complete for models run")

check_dataset_completeness <- function(df, variable_pool, dataset_name = "Dataset") {
  
  cat("\n========================================\n")
  cat("Checking completeness for:", dataset_name, "\n")
  cat("========================================\n\n")
  
  # Flatten the list to get all required variables
  required_vars <- unlist(variable_pool, use.names = FALSE)
  
  # Check 1: Are all required variables present?
  cat("1. Checking for missing variables...\n")
  missing_vars <- required_vars[!required_vars %in% names(df)]
  
  if (length(missing_vars) > 0) {
    cat("   ERROR: Missing variables:\n")
    print(missing_vars)
    cat("\n")
  } else {
    cat("   ✓ All required variables are present!\n\n")
  }
  
  # Check 2: Check for NA values in each required variable
  cat("2. Checking for NA values...\n")
  vars_in_df <- required_vars[required_vars %in% names(df)]
  na_summary <- list()
  
  for (var in vars_in_df) {
    na_count <- sum(is.na(df[[var]]))
    if (na_count > 0) {
      na_summary[[var]] <- na_count
    }
  }
  
  if (length(na_summary) > 0) {
    cat("   WARNING: Variables with NA values:\n")
    for (var in names(na_summary)) {
      cat(sprintf("   - %s: %d NA values (%.1f%%)\n", 
                  var, na_summary[[var]], 
                  100 * na_summary[[var]] / nrow(df)))
    }
    cat("\n")
  } else {
    cat("   ✓ No NA values found in any required variable!\n\n")
  }
  
  # Summary
  cat("========================================\n")
  cat("SUMMARY:\n")
  cat("Total required variables:", length(required_vars), "\n")
  cat("Missing variables:", length(missing_vars), "\n")
  cat("Variables with NAs:", length(na_summary), "\n")
  
  if (length(missing_vars) == 0 && length(na_summary) == 0) {
    cat("\n✓✓✓ Dataset is COMPLETE and ready to use! ✓✓✓\n")
    return(TRUE)
  } else {
    cat("\n✗✗✗ Dataset has ISSUES - see details above ✗✗✗\n")
    return(FALSE)
  }
  
  cat("========================================\n\n")
}

#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#*****************   Function to organize results by category  *****************
#*#***********************   ⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇︎    ****************************** 
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
calculate_category_stats <- function(predictors_df, pred_types_df, category_mapping) {
  
  # Join predictors with types
  PredictorsData <- dplyr::left_join(predictors_df, pred_types_df, by = "variable")
  
  # Calculate category statistics
  category_stats <- PredictorsData %>%
    # 1. Sum Importance per Model (Aggregation across proxies)
    group_by(Model_ID, K_Folds, type) %>%
    summarise(
      Cat_RMSE_Gain = sum(LnRMSE_increase, na.rm = TRUE),
      Cat_Sum_MRR   = sum(Recip_Rank, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    
    # 2. Average across Models (Global Stability)
    group_by(type) %>%
    summarise(
      # The Importance Metrics
      Mean_Total_MRR  = mean(Cat_Sum_MRR),
      Mean_RMSE_Gain  = mean(Cat_RMSE_Gain),
      
      # Count Unique Models / Total Unique Models
      Frequency_Pct   = n_distinct(Model_ID) / n_distinct(PredictorsData$Model_ID) * 100
    ) %>%
    arrange(desc(Mean_Total_MRR))
  
  # Apply category mapping
  category_stats$type <- category_mapping[category_stats$type]
  category_stats$type <- factor(
    category_stats$type, 
    levels = c('Topography', 'Land Cover', 'Climate', 'Seismotectonic', 'Surface materials')
  )
  
  return(category_stats)
}


#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#*************** Function to organize results to make bivariateplot  *****************
#*#***********************   ⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇⬇︎⬇︎    ****************************** 
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
prepare_mrr_plot_data <- function(mrr_df1, 
                                  mrr_df2, 
                                  pred_types_df, 
                                  suffix_vec,
                                  predictor_mapping,
                                  category_mapping) {
  
  # Join the two MRR dataframes
  joined_mrr <- full_join(mrr_df1, mrr_df2, 
                          by = "variable", 
                          suffix = suffix_vec)
  
  # Join with predictor types
  plot_data <- dplyr::left_join(joined_mrr, pred_types_df, by = "variable")
  
  # Apply predictor mapping
  plot_data$variable <- predictor_mapping[plot_data$variable]
  
  # Apply category mapping
  plot_data$type <- category_mapping[plot_data$type]
  
  # Convert type to factor with specified levels
  plot_data$type <- factor(
    plot_data$type, 
    levels = c('Topography', 'Land Cover', 'Climate', 
               'Seismotectonic', 'Surface materials')
  )
  
  return(plot_data)
}


print("*** Functions loaded succesfully ✅ ")

