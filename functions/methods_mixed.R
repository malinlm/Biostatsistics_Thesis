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

### functions similar to original methods functions 
### just with random intercept component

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
# Baseline Model (Null Model)
# -----------------------------

baseline <- function(data,
                     outcome = "estsulf",
                     group = "woman_id") {
  
  formula_obj <- as.formula(
    paste(outcome, "~ 1 + (1 |", group, ")")
  )
  
  lmer(
    formula_obj,
    data = data,
    REML = FALSE
  )
}

# -----------------------------
# Functional Forms of Hormones
# (Random Intercept Model)
# -----------------------------

best_hormone_models_bic_knots <- function(
    df,
    response,
    hormones,
    adjust_vars = c("age", "bmi"),
    group = "woman_id"
) {
  
  library(splines)
  
  forms <- c("linear", "quadratic", "log", "spline")
  
  combos <- expand.grid(
    rep(list(forms), length(hormones)),
    stringsAsFactors = FALSE
  )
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
        terms <- c(terms,
                   hormone,
                   paste0("I(", hormone, "^2)"))
        
      } else if (form == "log") {
        terms <- c(terms,
                   paste0("log(", hormone, " + 1e-6)"))
        
      } else if (form == "spline") {
        
        x_clean <- x[!is.na(x)]
        
        if (length(unique(x_clean)) > 4) {
          
          lower <- quantile(x_clean, 0.05, na.rm = TRUE)
          upper <- quantile(x_clean, 0.95, na.rm = TRUE)
          med   <- median(x_clean, na.rm = TRUE)
          
          k1 <- (lower + med) / 2
          k2 <- med
          k3 <- (med + upper) / 2
          
          knots <- unique(c(k1, k2, k3))
          
          if (length(knots) >= 2) {
            terms <- c(
              terms,
              paste0(
                "ns(",
                hormone,
                ", knots = c(",
                paste(knots, collapse = ","),
                "), Boundary.knots = c(",
                lower, ",", upper, "))"
              )
            )
          } else {
            terms <- c(terms, hormone)
          }
          
        } else {
          terms <- c(terms, hormone)
        }
      }
    }
    
    # Add adjustment variables
    if (!is.null(adjust_vars)) {
      terms <- c(terms, adjust_vars)
    }
    
    # Build mixed model formula
    fixed_part <- paste(terms, collapse = " + ")
    formula_str <- paste(
      response,
      "~",
      fixed_part,
      "+ (1 |", group, ")"
    )
    
    # Fit model safely
    model <- tryCatch(
      lmer(
        as.formula(formula_str),
        data = df,
        REML = FALSE
      ),
      error = function(e) NULL
    )
    
    if (!is.null(model)) {
      bic <- BIC(model)
      
      if (!is.na(bic) && bic < best_bic) {
        best_bic <- bic
        best_combo <- combos[i, ]
      }
    }
  }
  
  list(
    best_forms = best_combo,
    best_bic = best_bic
  )
}

# -----------------------------
# Fit Mixed Model with Interactions
# -----------------------------

fit_lmer_with_interactions <- function(
    data,
    outcome = "estsulf",
    main_effects,
    interactions = NULL,
    group = "woman_id"
) {
  
  all_terms <- main_effects
  
  if (!is.null(interactions)) {
    all_terms <- c(all_terms, interactions)
  }
  
  fixed_formula <- paste(all_terms, collapse = " + ")
  
  formula_string <- paste(
    outcome,
    "~",
    fixed_formula,
    "+ (1 |", group, ")"
  )
  
  formula_obj <- as.formula(formula_string)
  
  lmer(
    formula_obj,
    data = data,
    REML = FALSE
  )
}

# -----------------------------
# Backward Elimination with BIC
# -----------------------------

step_BIC_mixed_model <- function(
    full_model,
    upper_scope,
    lower_scope,
    data
) {
  
  stepAIC(
    full_model,
    direction = "backward",
    scope = list(
      upper = as.formula(
        paste("~", paste(upper_scope, collapse = " + "))
      ),
      lower = as.formula(
        paste("~", paste(lower_scope, collapse = " + "))
      )
    ),
    k = log(nrow(data)),   # BIC penalty
    trace = FALSE
  )
}

# -----------------------------
# ICC
# -----------------------------

compute_icc <- function(model) {
  performance::icc(model)
}

# -----------------------------
# Compare Mixed vs Linear Model
# -----------------------------

compare_random_intercept <- function(
    data,
    outcome = "estsulf",
    group = "woman_id"
) {
  
  mixed_formula <- as.formula(
    paste(outcome, "~ 1 + (1 |", group, ")")
  )
  
  lm_formula <- as.formula(
    paste(outcome, "~ 1")
  )
  
  mixed_model <- lmer(
    mixed_formula,
    data = data,
    REML = FALSE
  )
  
  lm_model <- lm(
    lm_formula,
    data = data
  )
  
  list(
    mixed_model = mixed_model,
    lm_model = lm_model,
    BIC = BIC(mixed_model, lm_model),
    ICC = performance::icc(mixed_model)
  )
}

# BE with BIC has to be implemented manually
# check if necessary to include random intercept

step_BIC_mixed_model <- function(full_model, lower_scope) {
  
  current_model <- full_model
  current_bic   <- BIC(current_model)
  data_used     <- model.frame(current_model)
  
  repeat {
    
    # Current fixed-effect terms only
    current_terms <- attr(terms(current_model), "term.labels")
    
    # Terms eligible for removal
    removable_terms <- setdiff(current_terms, lower_scope)
    
    # Stop when only lower_scope terms remain
    if (length(removable_terms) == 0) {
      cat("Reached lower_scope. Stopping.\n")
      break
    }
    
    candidate_models <- list()
    candidate_bics   <- c()
    
    for (term in removable_terms) {
      
      # Remove one term from the current formula
      new_formula <- update.formula(
        formula(current_model),
        paste(". ~ . -", term)
      )
      
      # Refit from scratch using lmer()
      new_model <- tryCatch(
        lmer(
          formula = new_formula,
          data = data_used,
          REML = FALSE
        ),
        error = function(e) NULL
      )
      
      if (!is.null(new_model)) {
        candidate_models[[term]] <- new_model
        candidate_bics[term]     <- BIC(new_model)
      }
    }
    
    # Stop if no valid candidate models
    if (length(candidate_bics) == 0) {
      cat("No valid candidate models. Stopping.\n")
      break
    }
    
    # Which variable elimination results in lowest BIC
    best_term <- names(which.min(candidate_bics))
    best_bic  <- min(candidate_bics)
    
    # Stop if no improvement in BIC
    if (best_bic >= current_bic) {
      cat("No further BIC improvement. Stopping.\n")
      break
    }
    
    # Accept best model
    current_model <- candidate_models[[best_term]]
    current_bic   <- best_bic
    
    cat(
      "Removed:", best_term,
      "| New BIC:", round(current_bic, 2), "\n"
    )
  }
  
  return(current_model)
}
