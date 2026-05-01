library(tidyquant)
library(lubridate)
library(dplyr)
library(ggplot2)

# 1. PARAMETERS (from your report)
S0 <- 23500      # Current stock price
K <- 25000       # Strike price
H <- 27000       # Barrier level
T <- 5/12        # Time to expiry (5 months)
sigma <- 0.2157  # Annual volatility
r <- 0.0437      # Risk-free rate (4.37%)

# 2. FUNCTION FOR UP-AND-IN CALL OPTION
price_up_and_in <- function(N_steps) {
  delta_t <- T / N_steps
  u <- exp(sigma * sqrt(delta_t))
  d <- exp(-sigma * sqrt(delta_t))
  p <- (exp(r * delta_t) - d) / (u - d)
  q <- 1 - p
  
  # Build stock tree
  tree <- matrix(0, nrow = N_steps + 1, ncol = N_steps + 1)
  for (i in 1:(N_steps + 1)) {
    for (j in 1:i) {
      tree[i, j] <- S0 * u^(j-1) * d^((i-1) - (j-1))
    }
  }
  
  V_dead <- matrix(0, nrow = N_steps + 1, ncol = N_steps + 1)
  V_live <- matrix(0, nrow = N_steps + 1, ncol = N_steps + 1)
  
  # Terminal payoffs
  for (j in 1:(N_steps + 1)) {
    S <- tree[N_steps + 1, j]
    if (S >= H) {
      V_dead[N_steps + 1, j] <- max(S - K, 0)
    }
    V_live[N_steps + 1, j] <- max(S - K, 0)
  }
  
  # Backward induction
  for (i in N_steps:1) {
    for (j in 1:i) {
      S <- tree[i, j]
      discount <- exp(-r * delta_t)
      
      V_live[i, j] <- discount * (p * V_live[i+1, j+1] + q * V_live[i+1, j])
      
      if (S < H) {
        V_dead[i, j] <- discount * (p * V_dead[i+1, j+1] + q * V_dead[i+1, j])
      } else {
        V_dead[i, j] <- discount * (p * V_live[i+1, j+1] + q * V_live[i+1, j])
      }
    }
  }
  
  return(V_dead[1, 1])
}

# 3. FUNCTION FOR VANILLA CALL OPTION
price_vanilla_call <- function(N_steps) {
  delta_t <- T / N_steps
  u <- exp(sigma * sqrt(delta_t))
  d <- exp(-sigma * sqrt(delta_t))
  p <- (exp(r * delta_t) - d) / (u - d)
  q <- 1 - p
  
  # Build stock tree
  tree <- matrix(0, nrow = N_steps + 1, ncol = N_steps + 1)
  for (i in 1:(N_steps + 1)) {
    for (j in 1:i) {
      tree[i, j] <- S0 * u^(j-1) * d^((i-1) - (j-1))
    }
  }
  
  V <- matrix(0, nrow = N_steps + 1, ncol = N_steps + 1)
  
  # Terminal payoffs
  for (j in 1:(N_steps + 1)) {
    V[N_steps + 1, j] <- max(tree[N_steps + 1, j] - K, 0)
  }
  
  # Backward induction
  for (i in N_steps:1) {
    for (j in 1:i) {
      V[i, j] <- exp(-r * delta_t) * (p * V[i+1, j+1] + q * V[i+1, j])
    }
  }
  
  return(V[1, 1])
}

# 4. CONVERGENCE ANALYSIS (N = 5 to 5000)
cat("Running convergence analysis (this may take a moment)...\n")

N_values <- seq(5, 1000, by = 1)
up_in_prices <- sapply(N_values, price_up_and_in)
vanilla_prices <- sapply(N_values, price_vanilla_call)

# 5. CONVERGENCE PLOT
convergence_data <- data.frame(
  Steps = rep(N_values, 2),
  OptionPrice = c(up_in_prices, vanilla_prices),
  OptionType = c(rep("Up-and-In Call", length(N_values)), 
                 rep("Vanilla Call", length(N_values)))
)

convergence_plot <- ggplot(convergence_data, aes(x = Steps, y = OptionPrice, color = OptionType)) +
  geom_line(size = 1) +
  labs(title = "Convergence of Option Prices as Number of Steps Increases",
       subtitle = paste("S0 =", S0, "| K =", K, "| H =", H, "| σ =", sigma, "| r =", r, "| T =", T, "years"),
       x = "Number of Binomial Steps (N)",
       y = "Option Price (VND)") +
  theme_minimal() +
  theme(legend.position = "bottom")

print(convergence_plot)

# 6. PRINT FINAL VALUES
cat("\n=== Convergence Results ===\n")
cat(sprintf("Up-and-In Call price at N=5000: %.2f VND\n", tail(up_in_prices, 1)))
cat(sprintf("Vanilla Call price at N=5000: %.2f VND\n", tail(vanilla_prices, 1)))
cat(sprintf("Difference: %.2f VND\n", tail(vanilla_prices, 1) - tail(up_in_prices, 1)))

# Save plot
ggsave("convergence_plot.png", convergence_plot, width = 10, height = 6, dpi = 300)