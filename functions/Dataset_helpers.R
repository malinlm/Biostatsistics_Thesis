library(haven)
library(purrr)
library(tibble)
library(dplyr)
library(rlang)
library(haven)
library(table1)


# -----------------------------
# Reading variables and metadata
# -----------------------------


read_datasets <- function(files) {
  map(files, read_dta, .name_repair = "unique")
}

variable_table <- function(data_list) {
  map_dfr(
    data_list,
    ~ tibble(
      variable = names(.x),
      label = map_chr(.x, ~ attr(.x, "label") %||% NA_character_)
    ),
    .id = "dataset"
  )
}

# -----------------------------
# Complete and Incomplete
# -----------------------------


complete_any <- function(data, vars) {
  complete.cases(data[vars])
}

complete_either <- function(data, vars1, vars2) {
  complete.cases(data[vars1]) | complete.cases(data[vars2])
}

# -----------------------------
# Recode labels
# -----------------------------

recode_common <- function(data) {
  data %>%
    mutate(
      post_menopausal = factor(
        post_menopausal,
        levels = c(0, 1),
        labels = c("Pre-menopausal", "Post-menopausal")
      ),
      smoke = factor(
        smoke,
        levels = c(0, 1, 2),
        labels = c("Never smoker", "Former smoker", "Current smoker")
      )
    )
}

recode_arm <- function(data) {
  data %>%
    mutate(
      arm = factor(
        arm,
        levels = 1:6,
        labels = c("placebo", "1 mg", "2.5 mg", "5 mg", "10 mg", "20 mg")
      )
    )
}

# -----------------------------
# Table1
# -----------------------------

library(table1)

make_table1 <- function(formula, data) {
  table1(formula, data = data)
}

# -----------------------------
# Long Format
# -----------------------------


to_long_hormones <- function(data, id_var) {
  data %>%
    mutate(woman_id = {{ id_var }}) %>%
    pivot_longer(
      cols = matches("baseline|m6"),
      names_to = c(".value", "time"),
      names_pattern = "(.*)_(baseline|m6)"
    )
}

# -----------------------------
# Case-info
# -----------------------------

# Create Complete / Incomplete factor
make_completeness <- function(complete_logical,
                              labels = c("Incomplete", "Complete")) {
  factor(
    ifelse(complete_logical, labels[2], labels[1]),
    levels = labels
  )
}

# Create combined grouping variable (e.g. Complete | Post-menopausal)
make_caseinfo_group <- function(data, completeness_var, strata_var) {
  data %>%
    mutate(
      group = interaction(
        {{ completeness_var }},
        {{ strata_var }},
        sep = " | "
      )
    )
}

# Soft-coded Table 1 constructor
table1_caseinfo <- function(vars, group_var, data) {
  fml <- as.formula(
    paste("~", paste(vars, collapse = " + "), "|", group_var)
  )
  table1(fml, data = data)
}