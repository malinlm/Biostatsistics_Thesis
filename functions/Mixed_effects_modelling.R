# functions/Mixed_effecs_modelling.R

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
# Functional form lm
# -----------------------------

test_functional_form <- function(data, var, adjust = NULL, df_spline = 3) {
  
  # Construct base adjustment string
  adjust_part <- if (!is.null(adjust)) {
    paste("+", paste(adjust, collapse = " + "))
  } else {
    ""
  }
  
  # Build formulas
  f_linear <- as.formula(
    paste("estsulf ~", var, adjust_part)
  )
  
  f_quadratic <- as.formula(
    paste("estsulf ~", var, "+ I(", var, "^2)", adjust_part)
  )
  
  f_spline <- as.formula(
    paste("estsulf ~ ns(", var, ", df =", df_spline, ")", adjust_part)
  )
  
  # Fit models
  m_linear    <- lm(f_linear, data = data)
  m_quadratic <- lm(f_quadratic, data = data)
  m_spline    <- lm(f_spline, data = data)
  print(summary(m_linear))
  print(summary(m_quadratic))
  print(summary(m_spline))
  
  # Compare BIC
  bic_values <- BIC(m_linear, m_quadratic, m_spline)
  aic_values <- AIC(m_linear, m_quadratic, m_spline)
  
  list(
    linear = m_linear,
    quadratic = m_quadratic,
    spline = m_spline,
    BIC = bic_values,
    AIC = aic_values
  )
}

# -----------------------------
# Estrone Model
# -----------------------------
estrone <- function(data) {
  core <- lmer(estsulf ~ 1 +  estrone  + (1|woman_id), data = data, REML = FALSE) #random intercept + ns(estrone, df = 3) 
}

# -----------------------------
# Core Model
# -----------------------------

core_lmer <- function(data) {
  core <- lmer(estsulf ~ 1 + estrone + testosterone + shbg + (1|woman_id), data = data, REML = FALSE) #random intercept + ns(estrone, df = 3) 
}

core_lm <- function(data) {
  core <- lm(estsulf ~ estrone + testosterone + shbg + age + bmi, data = data)
}

core_lm_post <- function(data) {
  core <- lm(estsulf ~ ns(estrone,df =3) + testosterone + shbg + age + bmi, data = data)
}

# -----------------------------
# Full Model
# -----------------------------

full_lm <- function(data) { lm(
  estsulf ~ estrone + testosterone +
    age + bmi +
    shbg_missing + shbg +
    estrone:shbg + testosterone:shbg +
    age:bmi,
  data = data
)
}

full_lm_post <- function(data) { lm(
  estsulf ~ ns(estrone,df=3) + testosterone +
    age + bmi +
    shbg + shbg_missing +
    ns(estrone,df=3):shbg + testosterone:shbg +
    age:bmi,
  data = data
)
}

# -----------------------------
# Backwards Selection
# -----------------------------

# BIC : selects the model that is most probable given the data

step_BIC_lm <- function(full_model,data) {
  step_model <- stepAIC(full_model, direction = "backward", 
                        scope = list(upper = ~ estrone + testosterone + age + bmi + shbg_missing + shbg + estrone:shbg + testosterone:shbg + age:bmi, lower = ~ estrone + testosterone + shbg + age +bmi), #
                        k = log(nrow(data)), trace = FALSE) 
}

step_BIC_lm_post <- function(full_model,data) {
  step_model <- stepAIC(full_model, direction = "backward", 
                        scope = list(upper = ~ ns(estrone,df=3) + testosterone + age + bmi + shbg_missing + shbg + ns(estrone,df=3):shbg + testosterone:shbg + age:bmi, lower = ~ ns(estrone,df=3) + testosterone + shbg + age +bmi), #
                        k = log(nrow(data)), trace = FALSE) 
}

# -----------------------------
# Performance evaluation
# -----------------------------

RMSE <- function(residuals) {
  RMSE <- sqrt(mean(residuals^2))
}

train_control <- trainControl(method = "cv", number = 10)

# 1- split data into 10 parts
# 2 - fit model on 9 parts
# 3 - predict on 10th (not seen)
# 4 - repeat for all folds
# 5 - average prediction error
cv_RMSE_lm <- function(data){
  cv_model <- train(
  estsulf ~ estrone + testosterone + age + bmi + shbg,
  data = data,
  method = "lm",
  trControl = train_control)
  return(cv_model$results)
}

# -----------------------------
# Random Forest Regression
# -----------------------------


run_rf_model <- function(data,
                         outcome = "estsulf",
                         predictors = c("estrone", "testosterone", "age", "bmi", "shbg"),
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
  
  # Load required packages (assumes installed)
  require(caret)
  require(ranger)
  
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
  #   Lower mtry → more randomness → lower tree correlation.
  #
  # splitrule = "variance":
  #   For regression, choose splits that minimize within-node
  #   variance (equivalent to minimizing MSE).
  #
  # min.node.size:
  #   Minimum number of observations in a terminal node.
  #   Smaller values → deeper trees (lower bias, higher variance).
  
  tune_grid <- expand.grid(
    mtry = 1:length(predictors),
    splitrule = "variance",
    min.node.size = c(3, 5, 10)
  )
  
  # ------------------------------------------------------------
  # 3. CREATE FORMULA DYNAMICALLY
  # ------------------------------------------------------------
  formula_rf <- as.formula(
    paste(outcome, "~", paste(predictors, collapse = " + "))
  )
  
  # ------------------------------------------------------------
  # 4. FIT RANDOM FOREST MODEL
  # ------------------------------------------------------------
  # num.trees:
  #   Number of trees in the forest.
  #   Larger number → more stable predictions.
  #
  # importance = "permutation":
  #   Measures decrease in predictive accuracy when a variable
  #   is randomly permuted. Preferred over impurity importance.
  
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
  # results     → performance for all hyperparameter combinations
  # bestTune    → optimal hyperparameters
  # varImp      → permutation variable importance
  # model       → full trained model object
  
  return(list(
    model = rf_model,
    results = rf_model$results,
    best_tune = rf_model$bestTune,
    variable_importance = varImp(rf_model)
  ))
}
