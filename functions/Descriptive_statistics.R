library(tidyverse)
library(GGally)
library(patchwork)

load_data <- function(karisma_path, karma_path) {
  
  karisma <- read_csv(karisma_path) %>%
    rename(bmi = bmi_baseline) %>%
    mutate(study = "KARISMA")
  
  karma <- read_csv(karma_path) %>%
    mutate(study = "KARMA")
  
  bind_rows(karisma, karma)
}

#--------------------------------------------------
# 4 Hormone boxplots
#--------------------------------------------------

hormone_boxplots <- function(data, hormone){
  
  ggplot(data, aes(x = study, y = .data[[hormone]], fill = study)) +
    geom_boxplot(outlier.alpha = 0.3) +
    facet_wrap(~post_menopausal) +
    theme_minimal() +
    labs(
      title = paste("Distribution of", hormone),
      y = hormone,
      x = "Study"
    )
}


#--------------------------------------------------
# 5 Density plots (better for hormone distributions)
#--------------------------------------------------

hormone_density <- function(data, hormone){
  
  ggplot(data, aes(x = .data[[hormone]], fill = study)) +
    geom_density(alpha = 0.4) +
    facet_wrap(~post_menopausal) +
    theme_minimal() +
    labs(
      title = paste("Density of", hormone)
    )
}


#--------------------------------------------------
# 6 Correlation plots (ggpairs)
#--------------------------------------------------

hormone_pairs <- function(data, vars){
  
  data %>%
    select(all_of(vars)) %>%
    ggpairs(
      lower = list(continuous = wrap("points", alpha = 0.4)),
      upper = list(continuous = wrap("cor", size = 4)),
      diag = list(continuous = "densityDiag")
    )
}

hormone_pairs_new <- function(data, vars){
  
  library(GGally)
  library(ggplot2)
  
  karisma_plot <- data %>%
    filter(study == "KARISMA") %>%
    select(all_of(vars)) %>%
    ggpairs(
      lower = list(continuous = wrap("points", alpha = 0.4, size = 0.8)),
      upper = list(continuous = wrap("cor", size = 5)),
      diag  = list(continuous = "densityDiag")
    ) +
    theme_bw(base_size = 16) +
    ggtitle("KARISMA")
  
  karma_plot <- data %>%
    filter(study == "KARMA") %>%
    select(all_of(vars)) %>%
    ggpairs(
      lower = list(continuous = wrap("points", alpha = 0.4, size = 0.8)),
      upper = list(continuous = wrap("cor", size = 5)),
      diag  = list(continuous = "densityDiag")
    ) +
    theme_bw(base_size = 16) +
    ggtitle("KARMA")
  
  list(
    karisma_pairs = karisma_plot,
    karma_pairs = karma_plot
  )
}


#--------------------------------------------------
# 7 Scatter plots vs outcome
#--------------------------------------------------

scatter_vs_outcome <- function(data, predictor, outcome){
  
  ggplot(data, aes(x = .data[[predictor]], y = .data[[outcome]])) +
    geom_point(alpha = 0.5) +
    geom_smooth(method = "gam", se = FALSE) +
    facet_grid(post_menopausal ~ study) +
    theme_minimal() +
    labs(
      x = predictor,
      y = outcome
    )
}


#--------------------------------------------------
# 8 Missing data summary
#--------------------------------------------------

missing_summary <- function(data){
  
  data %>%
    summarise(across(
      everything(),
      ~sum(is.na(.))
    )) %>%
    pivot_longer(everything(),
                 names_to = "variable",
                 values_to = "missing_n")
}

plot_missing_pattern <- function(data, by_study = FALSE) {
  
  library(VIM)
  library(dplyr)
  
  if(by_study){
    
    studies <- unique(data$study)
    
    for(s in studies){
      
      df <- data %>%
        filter(study == s) %>%
        select(-study)
      
      print(
        aggr(
          df,
          col = c("steelblue", "tomato"),
          numbers = TRUE,
          sortVars = TRUE,
          labels = names(df),
          cex.axis = 0.8,
          gap = 3,
          ylab = c("Missing data proportion", "Missing pattern"),
          main = paste("Missing Data Pattern -", s)
        )
      )
      
    }
    
  } else {
    
    aggr(
      data,
      col = c("steelblue", "tomato"),
      numbers = TRUE,
      sortVars = TRUE,
      labels = names(data),
      cex.axis = 0.8,
      gap = 3,
      ylab = c("Missing data proportion", "Missing pattern"),
      main = "Missing Data Pattern"
    )
    
  }
  
}

explore_predictors <- function(data){
  
  library(ggplot2)
  library(patchwork)
  library(GGally)
  
  # Density plot
  p_density <- ggplot(data, aes(estsulf, fill = study)) +
    geom_density(alpha = 0.4) +
    facet_wrap(~post_menopausal) +
    theme_minimal() +
    labs(title = "E1S distribution")
  
  # Scatter plots
  p1 <- scatter_vs_outcome(data, "estrone", "estsulf")
  p2 <- scatter_vs_outcome(data, "testosterone", "estsulf")
  p3 <- scatter_vs_outcome(data, "shbg", "estsulf")
  
  scatter_panel <- p1 | p2 | p3
  
  # Correlation heatmap
  cor_plot <- data %>%
    select(estsulf, estrone, testosterone, shbg, age, bmi) %>%
    ggpairs(
      upper = list(continuous = wrap("cor", size = 4)),
      lower = list(continuous = "blank"),
      diag = list(continuous = "densityDiag")
    ) +
    theme_bw(base_size = 14)
  
  final_plot <- p_density / scatter_panel
  
  final_plot
}