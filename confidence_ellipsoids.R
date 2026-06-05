# Packages
library(ggplot2)
library(splines)
library(MASS)
library(gridExtra)

set.seed(123)

# Simulate data
n <- 200
x <- runif(n, 0, 10)
y <- 2 + 0.5*x - 0.3*x^2 + rnorm(n, sd = 2)

data <- data.frame(x, y)

# Fit spline model, want two betas
model <- lm(y ~ ns(x, df = 2), data = data)
summary(model)

basis <- ns(data$x, df = 2)

knots <- attr(basis, "knots")


# Prediction grid
x_grid <- seq(min(x), max(x), length.out = 200)
pred <- predict(model, newdata = data.frame(x = x_grid))

plot_data <- data.frame(x = x_grid, y = pred)

p1 <- ggplot(data, aes(x, y)) +
  geom_point(alpha = 0.5) +
  geom_line(data = plot_data, aes(x, y), linewidth = 1.2) +
  geom_vline(xintercept = knots,
             linetype = "dashed",
             colour = "red") +
  labs(
    title = "Spline Fit",
    x = "X",
    y = "Y"
  ) +
  theme_minimal()


# Extract spline coefficients (exclude intercept)
beta_hat <- coef(model)[-1]
# corresponding cov matrix
vcov_mat <- vcov(model)[-1, -1]

# Take first two spline coefficients
beta_sub <- beta_hat[1:2]
vcov_sub <- vcov_mat[1:2, 1:2]

# Simulate ellipse points from normal with mu that is betas and sigma from cov matrix
ellipse_points <- as.data.frame(
  mvrnorm(n = 1000, mu = beta_sub, Sigma = vcov_sub)
)

colnames(ellipse_points) <- c("beta1", "beta2")

p2 <- ggplot(ellipse_points, aes(beta1, beta2)) +
  geom_point(alpha = 0.1) +
  stat_ellipse(level = 0.95, linewidth = 1.2) +
  labs(
    title = "Confidence Ellipse",
    x = expression(hat(beta)[1]),
    y = expression(hat(beta)[2])
  ) +
  theme_minimal()


grid.arrange(p1, p2, ncol = 2)


