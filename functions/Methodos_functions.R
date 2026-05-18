library(dplyr)
library(VIM)
library(mice)
library(ggplot2)
library(GGally)
library(rlang)
library(patchwork)
library(lme4)
library(splines)
library(tidyr)
library(haven)
library(haven)
library(tibble)
library(purrr)
library(htmltools)
library(table1)
library(MASS)
library(car)
library(caret)
library(ranger)
library(performance)

# -----------------------------
# Baseline Model
# -----------------------------

baseline <- function(data) {
  baseline <- lmer(estsulf ~ 1 + (1|woman_id), data = data) #random intercept
}

# -----------------------------
# Missing data 
# -----------------------------

plot_missing_pattern <- function(data) {
  aggr(
    data,
    col = c("red", "blue"),
    numbers = TRUE,
    sortVars = TRUE,
    labels = names(data),
    cex.axis = 0.7,
    gap = 3,
    ylab = c("Proportion of Missing Data", "Pattern")
  )
}

mean_impute <- function(data) {
  imp <- mice(data, m = 1, method = "mean", printFlag = FALSE)
  complete(imp, 1)
}

# MIM with mean imputation
missing_indicator_mean_impute <- function(data, var) {
  
  # Create indicator name dynamically
  miss_name <- paste0(var, "_missing")
  
  # Create missing indicator
  data[[miss_name]] <- ifelse(is.na(data[[var]]), 1, 0)
  
  # Mean impute
  data[[var]][is.na(data[[var]])] <- mean(data[[var]], na.rm = TRUE)
  
  return(data)
}

# other
missing_indicator_impute <- function(data, var) {
  
  # Create indicator name
  miss_name <- paste0(var, "_missing")
  
  # Create missing indicator
  data[[miss_name]] <- ifelse(is.na(data[[var]]), 1, 0)
  
  # Check if variable is numeric
  if (is.numeric(data[[var]])) {
    
    # Mean imputation
    data[[var]][is.na(data[[var]])] <- mean(data[[var]], na.rm = TRUE)
    
  } else {
    
    # Ensure factor (important!)
    data[[var]] <- as.factor(data[[var]])
    
    # Compute mode (most frequent category)
    mode_value <- names(sort(table(data[[var]]), decreasing = TRUE))[1]
    
    # Impute with mode
    data[[var]][is.na(data[[var]])] <- mode_value
    
    # Keep as factor
    data[[var]] <- factor(data[[var]])
  }
  
  return(data)
}

# -----------------------------
# Functional Forms of Hormones
# -----------------------------

# test all combinations at the same time 
# while adjusting for age and BMI (linear) so we account for all core variables
# return the functional form with the lowest BIC


best_hormone_models_bic <- function(df, response, hormones, adjust_vars = c("age", "bmi")) {
  library(splines)
  
  # Functional forms
  forms <- c("linear", "quadratic", "log", "spline")
  
  # Generate all combinations of functional forms for the hormones
  combos <- expand.grid(rep(list(forms), length(hormones)), stringsAsFactors = FALSE)
  colnames(combos) <- hormones
  
  best_bic <- Inf
  best_combo <- NULL
  
  print(nrow(combos))
  
  # Loop over each combination of functional forms
  for (i in 1:nrow(combos)) {
    terms <- c()
    for (hormone in hormones) {
      form <- combos[i, hormone]
      if (form == "linear") {
        terms <- c(terms, hormone)
      } else if (form == "quadratic") {
        terms <- c(terms, hormone, paste0("I(", hormone, "^2)"))
      } else if (form == "log") {
        terms <- c(terms, hormone, paste0("log(", hormone, " + 1e-6)"))
      } else if (form == "spline") {
        qs <- quantile(df[[hormone]], probs = c(0.5,0.75), na.rm = TRUE)
        terms <- c(terms, paste0("ns(", hormone, ", knots=c(", paste(qs, collapse = ","), "))"))
      }
    }
    
    # Add linear adjustment for age and bmi
    if (!is.null(adjust_vars)) {
      terms <- c(terms, adjust_vars)
    }
    
    # Fit model and compute BIC
    formula_str <- paste(response, "~", paste(terms, collapse = " + "))
    model <- lm(as.formula(formula_str), data = df)
    bic <- BIC(model)
    
    
    # chose the combination with best/lowest BIC
    if (bic < best_bic) {
      best_bic <- bic
      best_combo <- combos[i, ]
    }
  }
  
  return(list(
    best_forms = best_combo,
    best_bic = best_bic
  ))
}

# same functions as above but we adjust the knots to be placed at quantiles
best_hormone_models_bic_knots <- function(df, response, hormones, adjust_vars = c("age", "bmi")) {
  library(splines)
  
  # Functional forms
  
  forms <- c("linear", "quadratic", "log", "spline")
  
  # Generate all combinations
  
  combos <- expand.grid(rep(list(forms), length(hormones)), stringsAsFactors = FALSE)
  colnames(combos) <- hormones
  
  best_bic <- Inf
  best_combo <- NULL
  
  print(nrow(combos))
  
  for (i in 1:nrow(combos)) {
    terms <- c()
    
    
    for (hormone in hormones) {
      x <- df[[hormone]]
      form <- combos[i, hormone]
      
      if (form == "linear") {
        terms <- c(terms, hormone)
        
      } else if (form == "quadratic") {
        terms <- c(terms, hormone, paste0("I(", hormone, "^2)"))
        
      } else if (form == "log") {
        terms <- c(terms, paste0("log(", hormone, " + 1e-6)"))
        
      } else if (form == "spline") {
        x_clean <- x[!is.na(x)]
        
        # now with better knot placements
        if (length(unique(x_clean)) > 4) {
          
        
          lower <- quantile(x_clean, 0.05, na.rm = TRUE)
          upper <- quantile(x_clean, 0.95, na.rm = TRUE)
          med   <- median(x_clean, na.rm = TRUE)
          
          # Internal knots: midpoints + median
          k1 <- (lower + med) / 2
          k2 <- med
          k3 <- (med + upper) / 2
          
          knots <- unique(c(k1, k2, k3))
          
          # Ensure enough distinct knots
          if (length(knots) >= 2) {
            terms <- c(terms,
                       paste0(
                         "ns(", hormone,
                         ", knots=c(", paste(knots, collapse = ","), ")",", Boundary.knots=c(", lower, ",", upper, "))"
                       )
            )
          } else {
            # fallback
            terms <- c(terms, hormone)
          }
          
        } else {
          terms <- c(terms, hormone)
        }
      }
    }
    
    # Add adjustment variables (age and BMI)
    if (!is.null(adjust_vars)) {
      terms <- c(terms, adjust_vars)
    }
    
    # Build formula
    formula_str <- paste(response, "~", paste(terms, collapse = " + "))
    
    # Fit safely with standard check
    model <- tryCatch(
      lm(as.formula(formula_str), data = df),
      error = function(e) NULL
    )
    
    # generate BIC if everything works smoothly
    if (!is.null(model)) {
      bic <- BIC(model)
      
      # choose best BIC
      if (!is.na(bic) && bic < best_bic) {
        best_bic <- bic
        best_combo <- combos[i, ]
      }
    }
    
    
  }
  
  return(list(
    best_forms = best_combo,
    best_bic = best_bic
  ))
}


# -----------------------------
# Function for fitting lm
# -----------------------------

fit_lm_with_interactions <- function(data,
                                     outcome = "estsulf",
                                     main_effects,
                                     interactions = NULL) {
  
  all_terms <- main_effects
  
  if (!is.null(interactions)) {
    all_terms <- c(all_terms, interactions)
  }
  
  formula_string <- paste(outcome, "~", paste(all_terms, collapse = " + "))
  formula_obj <- as.formula(formula_string)
  
  lm(formula_obj, data = data)
}

# -----------------------------
# Backward Elimination with BIC
# -----------------------------

step_BIC_model <- function(full_model, upper_scope, lower_scope, data) {
  
  stepAIC(
    full_model,
    direction = "backward",
    scope = list(
      upper = as.formula(paste("~", paste(upper_scope, collapse = " + "))),
      lower = as.formula(paste("~", paste(lower_scope, collapse = " + ")))
    ),
    k = log(nrow(data)),
    trace = FALSE
  )
}

# -----------------------------
# RMSE and MAE
# -----------------------------
RMSE <- function(residuals) {
  RMSE <- sqrt(mean(residuals^2))
}

MAE <- function(residuals) {
  MAE <- mean(abs(residuals))
}


MedianAE <- function(residuals) {
  MedianAE <- median(abs(residuals))
}



# -----------------------------
# RF regression
# -----------------------------

run_rf_model <- function(data,
                         outcome = "estsulf",
                         predictors = c("estrone", "estradiol","shbg", "testos", "age", "bmi",
                                        "menarche_age", "parity", "smoke"),
                         id_var = "woman_id",
                         n_folds = 10,
                         n_trees = 500,
                         seed = 123) {
  
  # ------------------------------------------------------------
  # PURPOSE:
  # Fits a Random Forest regression model using ranger
  # with grouped cross-validation (subject-level folds)
  # and hyperparameter tuning.
  #
  # Designed to mirror the linear regression comparison
  # using the same core predictors.
  # ------------------------------------------------------------
  
  
  # Set seed for reproducibility
  set.seed(seed)
  
  # ------------------------------------------------------------
  # 1. CREATE GROUPED CROSS-VALIDATION FOLDS
  # ------------------------------------------------------------
  # We group at subject level (woman_id) to avoid:
  # - One row from a subject in training
  # - Another row from same subject in testing
  # This prevents information leakage due to repeated measures.
  
  folds <- groupKFold(data[[id_var]], k = n_folds)
  
  train_control <- trainControl(
    method = "cv",      # k-fold cross-validation
    index = folds       # use subject-level grouped folds
  )
  
  # ------------------------------------------------------------
  # 2. DEFINE HYPERPARAMETER GRID
  # ------------------------------------------------------------
  # mtry:
  #   Number of predictors randomly selected at each split.
  #   Lower mtry = more randomness = lower tree correlation.
  #
  # splitrule = "variance":
  #   For regression, choose splits that minimize within-node
  #   variance (equivalent to minimizing MSE).
  #
  # min.node.size:
  #   Minimum number of observations in a terminal node.
  #   Smaller values = deeper trees (lower bias, higher variance).
  
  tune_grid <- expand.grid(
    mtry = 1:length(predictors),
    splitrule = "variance",
    min.node.size = c(3, 5, 10)
  )
  
  # ------------------------------------------------------------
  # 3. CREATE FORMULA 
  # ------------------------------------------------------------
  formula_rf <- as.formula(
    paste(outcome, "~", paste(predictors, collapse = " + "))
  )
  
  # ------------------------------------------------------------
  # 4. FIT RANDOM FOREST MODEL
  # ------------------------------------------------------------
  # num.trees:
  #   Number of trees in the forest.
  #   Larger number = more stable predictions.
  #
  # importance = "permutation":
  #   Measures decrease in predictive accuracy when a variable
  #   is randomly permuted
  
  rf_model <- train(
    formula_rf,
    data = data,
    method = "ranger",
    trControl = train_control,
    tuneGrid = tune_grid,
    num.trees = n_trees,
    importance = "permutation"
  )
  
  # ------------------------------------------------------------
  # 5. RETURN EVERYTHING IMPORTANT
  # ------------------------------------------------------------
  
  
  return(list(
    model = rf_model, # model object
    results = rf_model$results, # performance for different hyperparameters
    best_tune = rf_model$bestTune, # best hyperparameters
    variable_importance = varImp(rf_model) # permutation variable importance
  ))
}