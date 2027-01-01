#' Machine Learning Modeling and Prediction Pipeline
#'
#' Trains a random forest model using the ranger engine and nested grouped
#' cross-validation. Hyperparameters are optimized using grouped
#' cross-validation on development data, while independent genotype-by-
#' environment groups are used for residual-based prediction interval
#' calibration. The function generates predictions, prediction intervals,
#' and performance metrics for training, validation, and analysis datasets.
#'
#' @param df_train The training data frame containing yield, genotype,
#'   environment, and rep columns.
#' @param df_analysis The analysis data frame containing yield, genotype,
#'   environment, and rep columns.
#' @param mtry_values A numeric vector of candidate mtry values.
#' @param node_size_values A numeric vector of candidate minimum node sizes.
#' @param sample_fraction_values A numeric vector of candidate sample
#'   fractions for random forest training.
#' @param cv_folds An integer specifying the number of grouped
#'   cross-validation folds.
#' @param num_trees An integer specifying the number of trees.
#' @param pi_coverage The nominal coverage level of prediction intervals.
#' @param calibration_fraction The proportion of genotype-by-environment
#'   groups allocated to independent calibration.
#'
#' @return A list containing the final random forest model, optimized
#'   hyperparameters, training and validation predictions, prediction
#'   intervals, calibration results, performance metrics, and diagnostic
#'   information.
#'
#' @importFrom caret groupKFold trainControl train
#' @importFrom ranger ranger
#' @importFrom dplyr select mutate across where
#' @importFrom tidyr pivot_longer
#' @importFrom ggplot2 ggplot aes geom_density scale_fill_manual labs
#'   theme_minimal
#' @importFrom knitr kable
#' @export

ml_tcp_pipe <- function(
    df_train,
    df_analysis,
    mtry_values = c(1, 2),
    node_size_values = c(3, 5, 10),
    sample_fraction_values = c(0.50, 0.632, 0.80),
    cv_folds = 10,
    num_trees = 1000,
    pi_coverage = 0.90,
    calibration_fraction = 0.20
) {
  
  set.seed(123)
  
  cat("\n====================================================\n")
  cat("NESTED GROUPED CV + INDEPENDENT CALIBRATION\n")
  cat("====================================================\n")
  
  replace_fixed <- TRUE
  
  # ----------------------------------------------------------
  # 1. INPUT VALIDATION
  # ----------------------------------------------------------
  
  required_cols <- c(
    "yield", "genotype", "environment", "rep"
  )
  
  validate_input <- function(data, label) {
    
    if (!is.data.frame(data)) {
      stop(label, " must be a data frame.")
    }
    
    missing_cols <- setdiff(required_cols, names(data))
    
    if (length(missing_cols) > 0) {
      stop(
        "Missing columns in ", label, ": ",
        paste(missing_cols, collapse = ", ")
      )
    }
    
    if (anyNA(data[, required_cols])) {
      stop("Missing values detected in ", label)
    }
    
    if (!is.numeric(data$yield) ||
        any(!is.finite(data$yield))) {
      stop(label, "$yield must be finite and numeric.")
    }
    
    if (any(as.character(data$genotype) == "") ||
        any(as.character(data$environment) == "")) {
      stop("Empty genotype or environment values.")
    }
    
    invisible(TRUE)
  }
  
  validate_input(df_train, "df_train")
  validate_input(df_analysis, "df_analysis")
  
  if (cv_folds < 2 ||
      cv_folds != as.integer(cv_folds)) {
    stop("cv_folds must be an integer >= 2.")
  }
  
  if (num_trees < 1 ||
      num_trees != as.integer(num_trees)) {
    stop("num_trees must be a positive integer.")
  }
  
  if (pi_coverage <= 0.50 ||
      pi_coverage >= 0.99) {
    stop("Invalid PI coverage.")
  }
  
  if (calibration_fraction <= 0 ||
      calibration_fraction >= 0.40) {
    stop("calibration_fraction must be between 0 and 0.40.")
  }
  
  if (length(mtry_values) == 0 ||
      any(!is.finite(mtry_values)) ||
      any(mtry_values < 1 | mtry_values > 2) ||
      any(mtry_values != as.integer(mtry_values))) {
    stop("mtry_values must contain integers between 1 and 2.")
  }
  
  if (length(node_size_values) == 0 ||
      any(!is.finite(node_size_values)) ||
      any(node_size_values < 1) ||
      any(node_size_values != as.integer(node_size_values))) {
    stop("Invalid node_size_values.")
  }
  
  if (length(sample_fraction_values) == 0 ||
      any(!is.finite(sample_fraction_values)) ||
      any(sample_fraction_values <= 0 |
          sample_fraction_values > 1)) {
    stop("Invalid sample_fraction_values.")
  }
  
  mtry_values <- unique(as.integer(mtry_values))
  
  node_size_values <- unique(
    as.integer(node_size_values)
  )
  
  sample_fraction_values <- unique(
    as.numeric(sample_fraction_values)
  )
  
  # ----------------------------------------------------------
  # 2. DATA PREPARATION
  # ----------------------------------------------------------
  
  df <- df_train
  
  df$genotype <- factor(
    as.character(df$genotype)
  )
  
  df$environment <- factor(
    as.character(df$environment)
  )
  
  genotype_levels <- levels(df$genotype)
  
  environment_levels <- levels(df$environment)
  
  analysis_data <- df_analysis
  
  analysis_data$genotype <- factor(
    as.character(analysis_data$genotype),
    levels = genotype_levels
  )
  
  analysis_data$environment <- factor(
    as.character(analysis_data$environment),
    levels = environment_levels
  )
  
  if (anyNA(analysis_data$genotype) ||
      anyNA(analysis_data$environment)) {
    stop("df_analysis contains unknown genotype/environment levels.")
  }
  
  # ----------------------------------------------------------
  # 3. GROUP AND PLOT IDENTIFIERS
  # ----------------------------------------------------------
  
  make_ge_key <- function(g, e) {
    
    paste(
      as.character(g),
      as.character(e),
      sep = "\034"
    )
    
  }
  
  make_plot_key <- function(data) {
    
    paste(
      as.character(data$genotype),
      as.character(data$environment),
      as.character(data$rep),
      sep = "\034"
    )
    
  }
  
  df$GE_group <- factor(
    make_ge_key(df$genotype, df$environment)
  )
  
  analysis_data$GE_group <- factor(
    make_ge_key(
      analysis_data$genotype,
      analysis_data$environment
    )
  )
  
  if (anyDuplicated(make_plot_key(df))) {
    stop("Duplicate GxE x replication records in df_train.")
  }
  
  if (anyDuplicated(make_plot_key(analysis_data))) {
    stop("Duplicate GxE x replication records in df_analysis.")
  }
  
  cat("\nTraining observations:", nrow(df), "\n")
  cat("Analysis observations:", nrow(analysis_data), "\n")
  cat("Genotypes:", length(genotype_levels), "\n")
  cat("Environments:", length(environment_levels), "\n")
  cat("GxE groups:", nlevels(df$GE_group), "\n")
  
  # ----------------------------------------------------------
  # 4. ANALYSIS DATA IDENTITY CHECK
  # ----------------------------------------------------------
  
  train_keys <- make_plot_key(df)
  
  analysis_keys <- make_plot_key(analysis_data)
  
  analysis_match <- match(
    analysis_keys,
    train_keys
  )
  
  analysis_is_training_copy <- (
    nrow(analysis_data) == nrow(df) &&
      !anyNA(analysis_match) &&
      setequal(analysis_keys, train_keys)
  )
  
  if (analysis_is_training_copy) {
    
    analysis_is_training_copy <- isTRUE(
      all.equal(
        as.numeric(analysis_data$yield),
        as.numeric(df$yield[analysis_match]),
        tolerance = 0
      )
    )
    
  }
  
  cat(
    "\nAnalysis file identical to training file:",
    analysis_is_training_copy,
    "\n"
  )
  
  # ----------------------------------------------------------
  # 5. FACTOR LEVEL VALIDATION
  # ----------------------------------------------------------
  
  has_all_levels <- function(data, index) {
    
    all(
      genotype_levels %in%
        unique(as.character(data$genotype[index]))
    ) &&
      all(
        environment_levels %in%
          unique(as.character(data$environment[index]))
      )
    
  }
  
  # ----------------------------------------------------------
  # 6. GROUPED CV FOLD GENERATOR
  # ----------------------------------------------------------
  
  make_group_folds <- function(
    data,
    k,
    seed,
    max_tries = 500
  ) {
    
    groups <- as.character(data$GE_group)
    
    unique_groups <- unique(groups)
    
    if (length(unique_groups) < k * 2) {
      stop("Insufficient GxE groups for grouped CV.")
    }
    
    for (attempt in seq_len(max_tries)) {
      
      set.seed(seed + attempt)
      
      train_index <- caret::groupKFold(
        group = groups,
        k = k
      )
      
      if (length(train_index) != k) {
        next
      }
      
      test_index <- lapply(
        train_index,
        function(x) {
          setdiff(seq_len(nrow(data)), x)
        }
      )
      
      if (any(lengths(train_index) == 0) ||
          any(lengths(test_index) == 0)) {
        next
      }
      
      test_groups <- unlist(
        lapply(
          test_index,
          function(x) unique(groups[x])
        ),
        use.names = FALSE
      )
      
      if (length(test_groups) != length(unique_groups) ||
          anyDuplicated(test_groups) ||
          !setequal(test_groups, unique_groups)) {
        next
      }
      
      valid_training <- vapply(
        train_index,
        function(x) has_all_levels(data, x),
        logical(1)
      )
      
      if (!all(valid_training)) {
        next
      }
      
      return(
        list(
          train = train_index,
          test = test_index
        )
      )
      
    }
    
    stop(
      "Unable to generate valid grouped folds. ",
      "Check genotype/environment representation."
    )
    
  }
  
  # ----------------------------------------------------------
  # 7. INDEPENDENT DEVELOPMENT / CALIBRATION SPLIT
  # ----------------------------------------------------------
  
  split_development_calibration <- function(
    data,
    fraction,
    seed,
    max_tries = 1000
  ) {
    
    groups <- unique(
      as.character(data$GE_group)
    )
    
    n_cal_groups <- max(
      2,
      ceiling(length(groups) * fraction)
    )
    
    if (length(groups) - n_cal_groups < cv_folds * 2) {
      stop("Insufficient development groups after calibration split.")
    }
    
    for (attempt in seq_len(max_tries)) {
      
      set.seed(seed + attempt)
      
      calibration_groups <- sample(
        groups,
        size = n_cal_groups,
        replace = FALSE
      )
      
      development_groups <- setdiff(
        groups,
        calibration_groups
      )
      
      dev_index <- which(
        as.character(data$GE_group) %in%
          development_groups
      )
      
      cal_index <- which(
        as.character(data$GE_group) %in%
          calibration_groups
      )
      
      if (length(dev_index) == 0 ||
          length(cal_index) == 0) {
        next
      }
      
      if (!has_all_levels(data, dev_index)) {
        next
      }
      
      if (length(unique(
        as.character(data$GE_group[dev_index])
      )) < cv_folds * 2) {
        next
      }
      
      if (length(intersect(
        unique(as.character(data$GE_group[dev_index])),
        unique(as.character(data$GE_group[cal_index]))
      )) > 0) {
        stop("Group leakage in development/calibration split.")
      }
      
      return(
        list(
          development = dev_index,
          calibration = cal_index,
          development_groups = development_groups,
          calibration_groups = calibration_groups
        )
      )
      
    }
    
    stop(
      "Unable to generate independent development/calibration split. ",
      "Check GxE representation."
    )
    
  }
  
  # ----------------------------------------------------------
  # 8. HYPERPARAMETER GRID
  # ----------------------------------------------------------
  
  tune_grid <- expand.grid(
    
    mtry = mtry_values,
    
    splitrule = "variance",
    
    min.node.size = node_size_values
    
  )
  
  cat("\nHyperparameter combinations:\n")
  print(tune_grid)
  
  cat("\nSample fractions:\n")
  print(sample_fraction_values)
  
  # ----------------------------------------------------------
  # 9. GROUPED HYPERPARAMETER OPTIMIZATION
  # ----------------------------------------------------------
  
  fit_grouped_model <- function(
    data,
    folds,
    seed
  ) {
    
    candidate_models <- vector(
      "list",
      length(sample_fraction_values)
    )
    
    candidate_scores <- vector(
      "list",
      length(sample_fraction_values)
    )
    
    for (i in seq_along(sample_fraction_values)) {
      
      current_sf <- sample_fraction_values[i]
      
      cat(
        "\nTesting sample.fraction = ",
        current_sf,
        "\n",
        sep = ""
      )
      
      control <- caret::trainControl(
        
        method = "cv",
        
        number = cv_folds,
        
        index = folds$train,
        
        indexOut = folds$test,
        
        search = "grid",
        
        savePredictions = "final",
        
        returnResamp = "all",
        
        allowParallel = FALSE
        
      )
      
      set.seed(seed)
      
      model <- caret::train(
        
        yield ~ genotype + environment,
        
        data = data,
        
        method = "ranger",
        
        trControl = control,
        
        tuneGrid = tune_grid,
        
        metric = "RMSE",
        
        num.trees = num_trees,
        
        replace = replace_fixed,
        
        sample.fraction = current_sf,
        
        num.threads = 1
        
      )
      
      valid_rmse <- model$results$RMSE[
        is.finite(model$results$RMSE)
      ]
      
      if (length(valid_rmse) == 0) {
        stop(
          "All RMSE values are missing for sample.fraction = ",
          current_sf
        )
      }
      
      candidate_models[[i]] <- model
      
      candidate_scores[[i]] <- data.frame(
        
        sample_fraction = current_sf,
        
        best_RMSE = min(valid_rmse),
        
        mtry = model$bestTune$mtry,
        
        min.node.size = model$bestTune$min.node.size,
        
        splitrule = as.character(
          model$bestTune$splitrule
        )
        
      )
      
    }
    
    comparison <- do.call(
      rbind,
      candidate_scores
    )
    
    winner <- which.min(
      comparison$best_RMSE
    )
    
    best_model <- candidate_models[[winner]]
    
    best_model$selected_sample_fraction <-
      comparison$sample_fraction[winner]
    
    best_model$sample_fraction_results <-
      comparison
    
    cat("\nSample fraction comparison:\n")
    print(comparison)
    
    return(best_model)
    
  }
  
  # ----------------------------------------------------------
  # 10. EMPIRICAL RESIDUAL QUANTILE CALIBRATION
  # ----------------------------------------------------------
  
  calibrate_grouped_pi <- function(
    observed,
    predicted,
    groups,
    coverage
  ) {
    
    residuals <- observed - predicted
    
    if (any(!is.finite(residuals))) {
      stop("Non-finite calibration residuals.")
    }
    
    alpha <- 1 - coverage
    
    residual_quantiles <- as.numeric(
      quantile(
        residuals,
        probs = c(
          alpha / 2,
          1 - alpha / 2
        ),
        na.rm = TRUE,
        type = 7
      )
    )
    
    names(residual_quantiles) <- c(
      "Lower",
      "Upper"
    )
    
    list(
      
      quantiles = residual_quantiles,
      
      lower = unname(residual_quantiles["Lower"]),
      
      upper = unname(residual_quantiles["Upper"]),
      
      coverage = coverage,
      
      residuals = residuals,
      
      n_calibration_groups = length(unique(groups)),
      
      n_calibration_observations = length(residuals)
      
    )
    
  }
  
  # ----------------------------------------------------------
  # 11. PREDICTION INTERVAL SETTINGS
  # ----------------------------------------------------------
  
  pi_label <- paste0(
    "PICP (",
    round(pi_coverage * 100),
    "% prediction intervals)"
  )
  
  # ==========================================================
  # 12. OUTER NESTED GROUPED CROSS-VALIDATION
  # ==========================================================
  
  cat("\nStarting outer grouped CV...\n")
  
  outer_folds <- make_group_folds(
    data = df,
    k = cv_folds,
    seed = 123
  )
  
  n <- nrow(df)
  
  outer_predictions <- rep(NA_real_, n)
  
  outer_lower <- rep(NA_real_, n)
  
  outer_upper <- rep(NA_real_, n)
  
  outer_fold_id <- rep(NA_integer_, n)
  
  outer_best_params <- vector(
    "list",
    cv_folds
  )
  
  outer_sample_fraction_results <- vector(
    "list",
    cv_folds
  )
  
  outer_calibration_quantiles <- vector(
    "list",
    cv_folds
  )
  
  outer_calibration_info <- vector(
    "list",
    cv_folds
  )
  
  outer_calibration_scores <- vector(
    "list",
    cv_folds
  )
  
  outer_split_info <- vector(
    "list",
    cv_folds
  )
  
  # ==========================================================
  # 13. OUTER FOLD LOOP
  # ==========================================================
  
  for (fold in seq_len(cv_folds)) {
    
    cat(
      "\n------------------------------------\n",
      "Outer fold:", fold,
      "\n------------------------------------\n"
    )
    
    outer_train <- df[
      outer_folds$train[[fold]],
      ,
      drop = FALSE
    ]
    
    outer_test <- df[
      outer_folds$test[[fold]],
      ,
      drop = FALSE
    ]
    
    train_groups <- unique(
      as.character(outer_train$GE_group)
    )
    
    test_groups <- unique(
      as.character(outer_test$GE_group)
    )
    
    if (length(intersect(train_groups, test_groups)) > 0) {
      stop("Outer group leakage in fold ", fold)
    }
    
    # --------------------------------------------------------
    # 13A. INDEPENDENT DEVELOPMENT / CALIBRATION SPLIT
    # --------------------------------------------------------
    
    dc_split <- split_development_calibration(
      
      data = outer_train,
      
      fraction = calibration_fraction,
      
      seed = 3000 + fold
      
    )
    
    development_data <- outer_train[
      dc_split$development,
      ,
      drop = FALSE
    ]
    
    calibration_data <- outer_train[
      dc_split$calibration,
      ,
      drop = FALSE
    ]
    
    cat(
      "\nDevelopment observations:",
      nrow(development_data),
      "\n"
    )
    
    cat(
      "Calibration observations:",
      nrow(calibration_data),
      "\n"
    )
    
    cat(
      "Outer test observations:",
      nrow(outer_test),
      "\n"
    )
    
    # --------------------------------------------------------
    # 13B. INNER GROUPED CV ON DEVELOPMENT DATA ONLY
    # --------------------------------------------------------
    
    inner_folds <- make_group_folds(
      
      data = development_data,
      
      k = cv_folds,
      
      seed = 4000 + fold
      
    )
    
    cat(
      "\nOptimizing hyperparameters using development data only...\n"
    )
    
    tuned_model <- fit_grouped_model(
      
      data = development_data,
      
      folds = inner_folds,
      
      seed = 5000 + fold
      
    )
    
    outer_best_params[[fold]] <- data.frame(
      
      tuned_model$bestTune,
      
      sample.fraction =
        tuned_model$selected_sample_fraction
      
    )
    
    outer_sample_fraction_results[[fold]] <-
      tuned_model$sample_fraction_results
    
    # --------------------------------------------------------
    # 13C. INDEPENDENT CALIBRATION
    # --------------------------------------------------------
    
    calibration_prediction <- as.numeric(
      predict(
        tuned_model,
        newdata = calibration_data
      )
    )
    
    if (any(!is.finite(calibration_prediction))) {
      stop("Non-finite calibration predictions.")
    }
    
    calibration_result <- calibrate_grouped_pi(
      
      observed = calibration_data$yield,
      
      predicted = calibration_prediction,
      
      groups = calibration_data$GE_group,
      
      coverage = pi_coverage
      
    )
    
    q_lower <- calibration_result$lower
    
    q_upper <- calibration_result$upper
    
    outer_calibration_quantiles[[fold]] <-
      calibration_result$quantiles
    
    outer_calibration_scores[[fold]] <-
      calibration_result$residuals
    
    # --------------------------------------------------------
    # 13D. OUTER TEST PREDICTION
    # --------------------------------------------------------
    
    test_prediction <- as.numeric(
      predict(
        tuned_model,
        newdata = outer_test
      )
    )
    
    if (any(!is.finite(test_prediction))) {
      stop("Non-finite outer test predictions.")
    }
    
    outer_predictions[
      outer_folds$test[[fold]]
    ] <- test_prediction
    
    outer_lower[
      outer_folds$test[[fold]]
    ] <- test_prediction + q_lower
    
    outer_upper[
      outer_folds$test[[fold]]
    ] <- test_prediction + q_upper
    
    outer_fold_id[
      outer_folds$test[[fold]]
    ] <- fold
    
    # --------------------------------------------------------
    # 13E. FOLD INFORMATION
    # --------------------------------------------------------
    
    outer_calibration_info[[fold]] <- data.frame(
      
      Outer_Fold = fold,
      
      Development_Groups =
        length(dc_split$development_groups),
      
      Calibration_Groups =
        calibration_result$n_calibration_groups,
      
      Outer_Test_Groups =
        length(test_groups),
      
      Development_Observations =
        nrow(development_data),
      
      Calibration_Observations =
        nrow(calibration_data),
      
      Outer_Test_Observations =
        nrow(outer_test),
      
      Selected_mtry =
        tuned_model$bestTune$mtry,
      
      Selected_min_node_size =
        tuned_model$bestTune$min.node.size,
      
      Selected_sample_fraction =
        tuned_model$selected_sample_fraction,
      
      Lower_Residual_Quantile = q_lower,
      
      Upper_Residual_Quantile = q_upper
      
    )
    
    outer_split_info[[fold]] <- data.frame(
      
      Outer_Fold = fold,
      
      Dataset = c(
        "Development",
        "Calibration",
        "Outer_Test"
      ),
      
      Observations = c(
        nrow(development_data),
        nrow(calibration_data),
        nrow(outer_test)
      ),
      
      GxE_Groups = c(
        length(dc_split$development_groups),
        length(dc_split$calibration_groups),
        length(test_groups)
      )
      
    )
    
    cat("\nSelected parameters:\n")
    print(outer_best_params[[fold]])
    
    cat("\nLower residual quantile:", q_lower, "\n")
    cat("Upper residual quantile:", q_upper, "\n")
    
  }
  
  # ==========================================================
  # 14. VALIDATE OUTER PREDICTIONS
  # ==========================================================
  
  if (anyNA(outer_predictions) ||
      anyNA(outer_lower) ||
      anyNA(outer_upper) ||
      anyNA(outer_fold_id)) {
    
    stop("Incomplete outer predictions.")
    
  }
  
  group_fold_check <- tapply(
    outer_fold_id,
    df$GE_group,
    function(x) length(unique(x))
  )
  
  if (any(group_fold_check != 1)) {
    stop("GxE groups were assigned to multiple outer folds.")
  }
  
  # ==========================================================
  # 15. NESTED GROUPED CV PERFORMANCE
  # ==========================================================
  
  observed <- df$yield
  
  validation_prediction <- outer_predictions
  
  validation_residual <- observed -
    validation_prediction
  
  validation_rmse <- sqrt(
    mean(validation_residual^2)
  )
  
  validation_mae <- mean(
    abs(validation_residual)
  )
  
  validation_r2 <- 1 -
    sum(validation_residual^2) /
    sum((observed - mean(observed))^2)
  
  validation_covered <- (
    observed >= outer_lower &
      observed <= outer_upper
  )
  
  validation_picp <- mean(
    validation_covered
  )
  
  validation_mpiw <- mean(
    outer_upper - outer_lower
  )
  
  validation_group_coverage <- mean(
    tapply(
      validation_covered,
      df$GE_group,
      all
    )
  )
  
  # ==========================================================
  # 16. FINAL DEVELOPMENT / CALIBRATION SPLIT
  # ==========================================================
  
  cat(
    "\nCreating independent final development/calibration sets...\n"
  )
  
  final_split <- split_development_calibration(
    
    data = df,
    
    fraction = calibration_fraction,
    
    seed = 2026
    
  )
  
  final_development <- df[
    final_split$development,
    ,
    drop = FALSE
  ]
  
  final_calibration <- df[
    final_split$calibration,
    ,
    drop = FALSE
  ]
  
  cat(
    "\nFinal development observations:",
    nrow(final_development),
    "\n"
  )
  
  cat(
    "Final calibration observations:",
    nrow(final_calibration),
    "\n"
  )
  
  # ==========================================================
  # 17. FINAL HYPERPARAMETER OPTIMIZATION
  # ==========================================================
  
  cat(
    "\nOptimizing final hyperparameters using development data...\n"
  )
  
  final_folds <- make_group_folds(
    
    data = final_development,
    
    k = cv_folds,
    
    seed = 2027
    
  )
  
  final_tuned_model <- fit_grouped_model(
    
    data = final_development,
    
    folds = final_folds,
    
    seed = 2028
    
  )
  
  best_params <- final_tuned_model$bestTune
  
  best_sample_fraction <-
    final_tuned_model$selected_sample_fraction
  
  sample_fraction_results <-
    final_tuned_model$sample_fraction_results
  
  cat("\nFinal selected hyperparameters:\n")
  print(best_params)
  
  cat(
    "\nSelected sample fraction:",
    best_sample_fraction,
    "\n"
  )
  
  # ==========================================================
  # 18. FINAL INDEPENDENT CALIBRATION
  # ==========================================================
  
  cat(
    "\nCalibrating the development-fitted model on independent GxE groups...\n"
  )
  
  final_calibration_predictions <- as.numeric(
    predict(
      final_tuned_model,
      newdata = final_calibration
    )
  )
  
  final_calibration_result <- calibrate_grouped_pi(
    
    observed = final_calibration$yield,
    
    predicted = final_calibration_predictions,
    
    groups = final_calibration$GE_group,
    
    coverage = pi_coverage
    
  )
  
  final_residual_quantiles <-
    final_calibration_result$quantiles
  
  final_calibration_quantile <-
    final_residual_quantiles
  
  cat(
    "\nFinal lower residual quantile:",
    final_residual_quantiles["Lower"],
    "\n"
  )
  
  cat(
    "Final upper residual quantile:",
    final_residual_quantiles["Upper"],
    "\n"
  )
  
  # ==========================================================
  # 19. FINAL RANDOM FOREST MODEL
  # ==========================================================
  
  cat(
    "\nFitting final RF on the complete training dataset using\n",
    "the previously selected hyperparameters...\n",
    sep = ""
  )
  
  final_model <- ranger::ranger(
    
    formula = yield ~ genotype + environment,
    
    data = df,
    
    mtry = as.integer(best_params$mtry),
    
    min.node.size = as.integer(
      best_params$min.node.size
    ),
    
    splitrule = as.character(
      best_params$splitrule
    ),
    
    num.trees = num_trees,
    
    replace = replace_fixed,
    
    sample.fraction = best_sample_fraction,
    
    num.threads = 1,
    
    seed = 123
    
  )
  
  cat(
    "\nFinal RF fitted on all training observations.\n"
  )
  
  # ==========================================================
  # 20. PREDICTIONS ON COMPLETE TRAINING DATA
  # ==========================================================
  
  fitted_predictions <- as.numeric(
    predict(
      final_model,
      data = df
    )$predictions
  )
  
  if (any(!is.finite(fitted_predictions))) {
    stop("Non-finite training predictions.")
  }
  
  training_lower <- fitted_predictions +
    final_residual_quantiles["Lower"]
  
  training_upper <- fitted_predictions +
    final_residual_quantiles["Upper"]
  
  # ==========================================================
  # 21. ANALYSIS DATA PREDICTIONS
  # ==========================================================
  
  cat("\nGenerating predictions for df_analysis...\n")
  
  analysis_predictions <- as.numeric(
    predict(
      final_model,
      data = analysis_data
    )$predictions
  )
  
  if (any(!is.finite(analysis_predictions))) {
    stop("Non-finite analysis predictions.")
  }
  
  analysis_data$predicted_yield <-
    analysis_predictions
  
  analysis_lower <- analysis_predictions +
    final_residual_quantiles["Lower"]
  
  analysis_upper <- analysis_predictions +
    final_residual_quantiles["Upper"]
  
  # ==========================================================
  # 22. PREDICTION GRID FOR PROBSTAB
  # ==========================================================
  
  prediction_grid <- expand.grid(
    
    genotype = genotype_levels,
    
    environment = environment_levels,
    
    stringsAsFactors = FALSE
    
  )
  
  prediction_grid$genotype <- factor(
    prediction_grid$genotype,
    levels = genotype_levels
  )
  
  prediction_grid$environment <- factor(
    prediction_grid$environment,
    levels = environment_levels
  )
  
  grid_predictions <- predict(
    final_model,
    data = prediction_grid
  )$predictions
  
  prediction_grid$predicted_yield <-
    as.numeric(grid_predictions)
  
  # ==========================================================
  # 23. PERFORMANCE FUNCTION
  # ==========================================================
  
  calculate_metrics <- function(
    observed,
    predicted,
    lower = NULL,
    upper = NULL
  ) {
    
    residual <- observed - predicted
    
    r2 <- 1 -
      sum(residual^2) /
      sum((observed - mean(observed))^2)
    
    picp_value <- if (!is.null(lower) && !is.null(upper)) {
      mean(observed >= lower & observed <= upper)
    } else {
      NA_real_
    }
    
    mpiw_value <- if (!is.null(lower) && !is.null(upper)) {
      mean(upper - lower)
    } else {
      NA_real_
    }
    
    data.frame(
      
      Metric = c(
        
        "RMSE (t/ha)",
        
        "MAE (t/ha)",
        
        "R-squared",
        
        pi_label,
        
        "MPIW (t/ha)",
        
        "Mean observed yield (t/ha)",
        
        "Mean predicted yield (t/ha)",
        
        "SD observed (t/ha)",
        
        "SD predicted (t/ha)",
        
        "Median observed (t/ha)",
        
        "Median predicted (t/ha)",
        
        "Q1 observed (t/ha)",
        
        "Q1 predicted (t/ha)",
        
        "Q3 observed (t/ha)",
        
        "Q3 predicted (t/ha)"
        
      ),
      
      Value = c(
        
        sqrt(mean(residual^2)),
        
        mean(abs(residual)),
        
        r2,
        
        picp_value,
        
        mpiw_value,
        
        mean(observed),
        
        mean(predicted),
        
        sd(observed),
        
        sd(predicted),
        
        median(observed),
        
        median(predicted),
        
        as.numeric(quantile(observed, 0.25)),
        
        as.numeric(quantile(predicted, 0.25)),
        
        as.numeric(quantile(observed, 0.75)),
        
        as.numeric(quantile(predicted, 0.75))
        
      )
      
    )
    
  }
  
  # ==========================================================
  # 24. TRAINING PERFORMANCE
  # ==========================================================
  
  training_metrics <- calculate_metrics(
    
    observed = df$yield,
    
    predicted = fitted_predictions,
    
    lower = training_lower,
    
    upper = training_upper
    
  )
  
  # ==========================================================
  # 25. VALIDATION PERFORMANCE
  # ==========================================================
  
  validation_metrics <- calculate_metrics(
    
    observed = observed,
    
    predicted = validation_prediction,
    
    lower = outer_lower,
    
    upper = outer_upper
    
  )
  
  # ==========================================================
  # 26. ANALYSIS PERFORMANCE
  # ==========================================================
  
  analysis_metrics <- calculate_metrics(
    
    observed = analysis_data$yield,
    
    predicted = analysis_data$predicted_yield,
    
    lower = analysis_lower,
    
    upper = analysis_upper
    
  )
  
  # ==========================================================
  # 27. PERFORMANCE COMPARISON
  # ==========================================================
  
  performance_comparison <- data.frame(
    
    Metric = training_metrics$Metric,
    
    Training_FullData_InSample = training_metrics$Value,
    
    Nested_Grouped_CV_Validation =
      validation_metrics$Value,
    
    Analysis_File = analysis_metrics$Value
    
  )
  
  performance_comparison[, -1] <- lapply(
    performance_comparison[, -1, drop = FALSE],
    round,
    digits = 4
  )
  
  # ==========================================================
  # 28. HYPERPARAMETER TABLE
  # ==========================================================
  
  hyperparameter_table <- data.frame(
    
    Hyperparameter = c(
      
      "mtry",
      
      "Node size (min.node.size)",
      
      "Split Rule",
      
      "Number of Trees",
      
      "Replace",
      
      "Sample Fraction"
      
    ),
    
    Value = c(
      
      as.character(best_params$mtry),
      
      as.character(best_params$min.node.size),
      
      as.character(best_params$splitrule),
      
      as.character(num_trees),
      
      as.character(replace_fixed),
      
      as.character(best_sample_fraction)
      
    )
    
  )
  
  # ==========================================================
  # 29. VALIDATION PREDICTIONS
  # ==========================================================
  
  validation_covered <- (
    observed >= outer_lower &
      observed <= outer_upper
  )
  
  cv_predictions <- data.frame(
    
    genotype = df$genotype,
    
    environment = df$environment,
    
    rep = df$rep,
    
    GE_group = df$GE_group,
    
    observed_yield = observed,
    
    predicted_yield = outer_predictions,
    
    lower_pi = outer_lower,
    
    upper_pi = outer_upper,
    
    outer_fold = outer_fold_id,
    
    residual = validation_residual,
    
    covered = validation_covered
    
  )
  
  # ==========================================================
  # 30. FULL-DATA FITTED PREDICTIONS AND OUTER OOF RESULTS
  # ==========================================================
  
  full_data_predictions <- data.frame(
    
    genotype = df$genotype,
    
    environment = df$environment,
    
    rep = df$rep,
    
    GE_group = df$GE_group,
    
    observed_yield = observed,
    
    fitted_yield = fitted_predictions,
    
    fitted_lower_PI = training_lower,
    
    fitted_upper_PI = training_upper,
    
    OOF_predicted_yield = outer_predictions,
    
    OOF_lower_PI = outer_lower,
    
    OOF_upper_PI = outer_upper,
    
    outer_fold = outer_fold_id,
    
    Dataset_Role = ifelse(
      seq_len(nrow(df)) %in% final_split$development,
      "Development",
      "Calibration"
    )
    
  )
  
  # ==========================================================
  # 31. ANALYSIS COMPARISON TABLE
  # ==========================================================
  
  comparison_table <- analysis_data %>%
    
    dplyr::select(
      environment,
      genotype,
      rep,
      yield,
      predicted_yield
    ) %>%
    
    dplyr::mutate(
      dplyr::across(
        dplyr::where(is.numeric),
        ~ round(., 2)
      )
    )
  
  # ==========================================================
  # 32. DENSITY PLOT
  # ==========================================================
  
  density_data <- data.frame(
    
    Observed = analysis_data$yield,
    
    Predicted = analysis_data$predicted_yield
    
  ) %>%
    
    tidyr::pivot_longer(
      cols = everything(),
      names_to = "DataType",
      values_to = "Yield"
    )
  
  p_density <- ggplot2::ggplot(
    
    density_data,
    
    ggplot2::aes(
      x = Yield,
      fill = DataType
    )
    
  ) +
    
    ggplot2::geom_density(
      alpha = 0.7
    ) +
    
    ggplot2::scale_fill_manual(
      values = c(
        "Observed" = "skyblue",
        "Predicted" = "salmon"
      )
    ) +
    
    ggplot2::labs(
      title = "Observed vs. Predicted Yields",
      x = "Yield (t/ha)",
      y = "Density",
      fill = "Data Type"
    ) +
    
    ggplot2::theme_minimal(
      base_size = 14
    )
  
  # ==========================================================
  # 33. CALIBRATION INFORMATION
  # ==========================================================
  
  outer_calibration_info <- do.call(
    rbind,
    outer_calibration_info
  )
  
  outer_split_info <- do.call(
    rbind,
    outer_split_info
  )
  
  training_reference <- data.frame(
    
    plot_key = make_plot_key(df),
    
    yield = df$yield
    
  )
  
  final_calibration_predictions_table <- data.frame(
    
    genotype = final_calibration$genotype,
    
    environment = final_calibration$environment,
    
    rep = final_calibration$rep,
    
    GE_group = final_calibration$GE_group,
    
    observed_yield = final_calibration$yield,
    
    predicted_yield = final_calibration_predictions,
    
    residual = final_calibration$yield -
      final_calibration_predictions,
    
    lower_residual_quantile =
      rep(final_residual_quantiles["Lower"],
          nrow(final_calibration)),
    
    upper_residual_quantile =
      rep(final_residual_quantiles["Upper"],
          nrow(final_calibration)),
    
    absolute_residual = abs(
      final_calibration$yield -
        final_calibration_predictions
    )
    
  )
  
  # ==========================================================
  # 34. FINAL OUTPUT
  # ==========================================================
  
  cat("\n====================================================\n")
  cat("PIPELINE COMPLETED\n")
  cat("====================================================\n")
  
  cat("\nFinal hyperparameters:\n")
  print(best_params)
  
  cat(
    "\nFinal lower residual quantile:",
    final_residual_quantiles["Lower"],
    "\n"
  )
  
  cat(
    "Final upper residual quantile:",
    final_residual_quantiles["Upper"],
    "\n"
  )
  
  # Print the complete performance comparison.
  # PICP, MPIW, and R-squared are displayed only for
  # Nested_Grouped_CV_Validation; values for the other
  # two datasets remain stored in the full results object.
  performance_comparison_display <- performance_comparison
  
  validation_only_metrics <- c(
    pi_label,
    "MPIW (t/ha)",
    "R-squared"
  )
  
  validation_only_rows <- performance_comparison_display$Metric %in%
    validation_only_metrics
  
  performance_comparison_display$Training_FullData_InSample[
    validation_only_rows
  ] <- NA_real_
  
  performance_comparison_display$Analysis_File[
    validation_only_rows
  ] <- NA_real_
  
  cat("\nPerformance comparison (PICP, MPIW, and R-squared shown for Nested Grouped CV Validation only):\n")
  print(performance_comparison_display, row.names = FALSE)
  
  # ----------------------------------------------------------
  # 35. RESULTS OBJECT
  # ----------------------------------------------------------
  
  results <- list(
    
    # Final model
    
    final_model = final_model,
    
    final_model_mean = final_model,
    
    best_params = best_params,
    
    hyperparameters = hyperparameter_table,
    
    final_tuned_model = final_tuned_model,
    
    # RF settings
    
    num_trees = num_trees,
    
    sample_fraction = best_sample_fraction,
    
    selected_sample_fraction = best_sample_fraction,
    
    sample_fraction_values = sample_fraction_values,
    
    sample_fraction_results = sample_fraction_results,
    
    replace = replace_fixed,
    
    # Performance
    
    training_performance = training_metrics,
    
    validation_performance = validation_metrics,
    
    nested_cv_metrics = validation_metrics,
    
    validation_picp = validation_picp,
    
    validation_mpiw = validation_mpiw,
    
    validation_group_coverage = validation_group_coverage,
    
    performance_comparison = performance_comparison,
    
    # PICP and MPIW for separate inspection when required.
    prediction_interval_metrics = performance_comparison[
      performance_comparison$Metric %in%
        c(pi_label, "MPIW (t/ha)"),
      ,
      drop = FALSE
    ],
    
    # R-squared values for all datasets remain available separately.
    r_squared_metrics = performance_comparison[
      performance_comparison$Metric == "R-squared",
      ,
      drop = FALSE
    ],
    
    # Nested Grouped CV Validation R-squared.
    validation_r2 = validation_metrics$Value[
      validation_metrics$Metric == "R-squared"
    ],
    
    analysis_summary_stats = analysis_metrics,
    
    analysis_metrics = analysis_metrics,
    
    # Data
    
    df_train = df,
    
    df_analysis = analysis_data,
    
    analysis_data = analysis_data,
    
    training_reference = training_reference,
    
    development_data = final_development,
    
    calibration_data = final_calibration,
    
    # Analysis predictions
    
    analysis_predictions = analysis_predictions,
    
    analysis_comparison_table = comparison_table,
    
    analysis_comparison_sample = knitr::kable(
      head(comparison_table, 15),
      format = "pipe",
      caption = "Observed vs. Predicted Yields"
    ),
    
    analysis_density_plot = p_density,
    
    analysis_is_training_copy = analysis_is_training_copy,
    
    # Prediction grids
    
    prediction_grid = prediction_grid,
    
    genotype_environment_grid = prediction_grid,
    
    # Validation
    
    cv_predictions = cv_predictions,
    
    outer_predictions = outer_predictions,
    
    outer_fold_id = outer_fold_id,
    
    outer_best_params = outer_best_params,
    
    outer_sample_fraction_results =
      outer_sample_fraction_results,
    
    # Calibration
    
    outer_calibration_info = outer_calibration_info,
    
    outer_calibration_quantiles =
      outer_calibration_quantiles,
    
    outer_calibration_scores =
      outer_calibration_scores,
    
    outer_split_info = outer_split_info,
    
    residual_quantiles = final_residual_quantiles,
    
    residuals = validation_residual,
    
    final_calibration_quantile =
      final_calibration_quantile,
    
    final_calibration_result = final_calibration_result,
    
    final_calibration_scores =
      final_calibration_result$residuals,
    
    final_calibration_predictions =
      final_calibration_predictions_table,
    
    final_calibration_n_groups =
      final_calibration_result$n_calibration_groups,
    
    final_calibration_rank = NA_integer_,
    
    calibration_fraction = calibration_fraction,
    
    pi_coverage = pi_coverage,
    
    # Prediction intervals
    
    training_lower = training_lower,
    
    training_upper = training_upper,
    
    validation_lower = outer_lower,
    
    validation_upper = outer_upper,
    
    analysis_lower = analysis_lower,
    
    analysis_upper = analysis_upper,
    
    # Full-data fitted predictions
    
    full_data_predictions = full_data_predictions,
    
    fitted_predictions = fitted_predictions,
    
    # Factor levels and predictors
    
    genotype_levels = genotype_levels,
    
    environment_levels = environment_levels,
    
    ge_group_keys = unique(
      as.character(df$GE_group)
    ),
    
    predictor_names = c(
      "genotype",
      "environment"
    )
    
  )
  
  # ----------------------------------------------------------
  # 36. AUTOMATIC ASSIGNMENT
  # ----------------------------------------------------------
  
  assign(
    "analysis_results",
    results,
    envir = .GlobalEnv
  )
  
  cat(
    "\nResults automatically saved as analysis_results.\n"
  )
  
  invisible(results)
  
}