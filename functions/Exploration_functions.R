# R/karisma_functions.R

library(dplyr)
library(VIM)
library(mice)
library(ggplot2)
library(GGally)
library(rlang)
library(patchwork)

# -----------------------------
# Data preparation
# -----------------------------

filter_menopause <- function(data, status) {
  data %>%
    filter(post_menopausal == status) %>%
    select(-post_menopausal)
}

remove_variables <- function(data, vars) {
  data %>% select(-all_of(vars))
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

# -----------------------------
# Visualization
# -----------------------------

plot_hormone_vs_e1s <- function(data, hormone_var, x_label) {
  ggplot(data, aes(x = {{ hormone_var }}, y = estsulf)) +
    geom_point(alpha = 0.6) +
    labs(
      x = x_label,
      y = "Estrone sulfate (E1S)",
      title = paste(x_label, "vs Estrone Sulfate")
    ) +
    theme_minimal()
}

hormone_panel <- function(data) {
  p1 <- plot_hormone_vs_e1s(data, estrone, "Estrone")
  p2 <- plot_hormone_vs_e1s(data, testosterone, "Testosterone")
  p3 <- plot_hormone_vs_e1s(data, shbg, "SHBG")
  
  p1 + p2 + p3
}

pairplot_save <- function(data, filename, width = 16, height = 16) {
  ggpairs(data)
  ggsave(filename, width = width, height = height, dpi = 300)
}
