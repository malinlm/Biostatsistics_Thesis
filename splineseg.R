curve(dnorm(x, 0, 1/19), from=-4, to=4)
curve(dnorm(x, 0, 1), from=-4, to=4, add = TRUE)

# Load packages
library(ggplot2)
library(splines)

set.seed(123)


# 1. Create example nonlinear data


n <- 200

x <- 10 * rbeta(n, 2, 5) 

# True nonlinear relationship
y <- 2 + 0.8*x + 2*sin(x/1.5) + rnorm(n, sd = 1)

data <- data.frame(x, y)


# 2. Define knots


x_clean <- data$x

lower <- quantile(x_clean, 0.05, na.rm = TRUE)
upper <- quantile(x_clean, 0.95, na.rm = TRUE)
med   <- median(x_clean, na.rm = TRUE)

# Internal knots
k1 <- (lower + med) / 2
k2 <- med
k3 <- (med + upper) / 2

knots <- unique(c(k1, k2, k3))
boundary_knots <- c(lower, upper)


# 3. Fit models


# Linear regression
model_linear <- lm(y ~ x, data = data)

# Natural cubic spline with knots defined above
model_spline <- lm(
  y ~ ns(x,
         knots = knots,
         Boundary.knots = boundary_knots),
  data = data
)

# 3. Prediction 


x_grid <- seq(min(x), max(x), length.out = 300)

pred_linear <- predict(model_linear,
                       newdata = data.frame(x = x_grid))

pred_spline <- predict(model_spline,
                       newdata = data.frame(x = x_grid))

plot_data <- data.frame(
  x = x_grid,
  linear = pred_linear,
  spline = pred_spline
)

# Plot for comparison purposes

ggplot(data, aes(x, y)) +
  
  geom_point(alpha = 0.5) +
  
  geom_vline(xintercept = boundary_knots, linetype = "dotted") +
  
  geom_line(data = plot_data,
            aes(x, linear, colour = "Linear model"),
            size = 1.2) +
  
  geom_line(data = plot_data,
            aes(x, spline, colour = "Natural spline (df=4)"),
            size = 1.2) +
  
  geom_vline(xintercept = knots,
             linetype = "dashed",
             colour = "red") +
  
  labs(
    x = "Predictor (X)",
    y = "Outcome (Y)",
    colour = "Model",
    title = "Linear vs Natural Cubic Spline Fit",
    subtitle = "Red dashed lines show internal spline knots, black are boundaries"
  ) +
  
  theme_minimal()
