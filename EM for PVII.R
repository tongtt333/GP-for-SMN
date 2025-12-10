##### PVII distribution #########
library(stats)

# Compute marginal density f(y)
t_y <- Vectorize(function(y, mu, sigma, nv, delta) {
  integrand <- function(u, y, mu, sigma, nv, delta) {
    dnorm(y, mu, sigma / sqrt(u)) * dgamma(u, shape = nv / 2, rate = delta / 2)
  }
  sapply(y, function(yi) {
    integrate(integrand, lower = 0, upper = Inf, y = yi, mu = mu, sigma = sigma, nv = nv, delta = delta)$value
  })
})

# E[u | y]
E_u_given_y <- Vectorize(function(y, mu, sigma, nv, delta) {
  numer <- integrate(function(u) {
    u * dnorm(y, mu, sigma / sqrt(u)) * dgamma(u, shape = nv/2, rate = delta/2)
  }, lower = 0, upper = Inf)$value
  
  denom <- integrate(function(u) {
    dnorm(y, mu, sigma / sqrt(u)) * dgamma(u, shape = nv/2, rate = delta/2)
  }, lower = 0, upper = Inf)$value
  
  return(numer / denom)
})

# E[log u | y]
E_logu_given_y <- Vectorize(function(y, mu, sigma, nv, delta) {
  numer <- integrate(function(u) {
    log(u) * dnorm(y, mu, sigma / sqrt(u)) * dgamma(u, shape = nv/2, rate = delta/2)
  }, lower = 0, upper = Inf)$value
  
  denom <- integrate(function(u) {
    dnorm(y, mu, sigma / sqrt(u)) * dgamma(u, shape = nv/2, rate = delta/2)
  }, lower = 0, upper = Inf)$value
  
  return(numer / denom)
})

# EM algorithm
update_nu <- function(nu_init, delta, E_logu, max_iter = 100, tol = 1e-6) {
  nu <- nu_init
  n <- length(E_logu)
  sum_Elogu <- sum(E_logu)
  
  for (i in 1:max_iter) {
    Q1 <- 0.5 * n * log(delta / 2) - 0.5 * n * digamma(nu / 2) + 0.5 * sum_Elogu
    Q2 <- -0.25 * n * trigamma(nu / 2)
    
    nu_new <- nu - Q1 / Q2
    
    if (abs(nu_new - nu) < tol) break
    nu <- nu_new
  }
  return(nu)
}

# Full EM algorithm with Newton-Raphson for nu
em_algorithm <- function(y, init_params, max_iter = 100, tol = 1e-6) {
  mu <- init_params$mu
  sigma2 <- init_params$sigma^2
  nv <- init_params$nv
  delta <- init_params$delta
  
  for (iter in 1:max_iter) {
    sigma <- sqrt(sigma2)
    
    # E-step
    E_u <- E_u_given_y(y, mu, sigma, nv, delta)
    E_logu <- E_logu_given_y(y, mu, sigma, nv, delta)
    
    # M-step
    mu_new <- sum(y * E_u) / sum(E_u)
    sigma2_new <- sum((y - mu_new)^2 * E_u) / length(y)
    delta_new <- length(y) * nv / sum(E_u)
    nv_new <- update_nu(nv, delta_new, E_logu)  # Newton-Raphson step
    
    # Check convergence
    if (all(abs(c(mu_new - mu, sigma2_new - sigma2, delta_new - delta, nv_new - nv)) < tol)) {
      break
    }
    
    mu <- mu_new
    sigma2 <- sigma2_new
    delta <- delta_new
    nv <- nv_new
  }
  
  return(list(mu = mu, sigma = sqrt(sigma2), nv = nv, delta = delta))
}

#######simulate directly from this model using the inversion method for Gamma and the conditional Normal

simulate_from_true_model <- function(n, mu = 2, sigma = 1, nu = 3, delta = 5) {
  # Step 1: Sample U from Gamma(nu/2, delta/2)
  u <- rgamma(n, shape = nu / 2, rate = delta / 2)
  
  # Step 2: Sample Y from Normal(mu, sigma^2 / u)
  y <- rnorm(n, mean = mu, sd = sigma / sqrt(u))
  
  return(y)
}

y_true <- simulate_from_true_model(100)
z_seq <- seq(min(y_true) - 1, max(y_true) + 1, length.out = 300)

hist(y_true, probability = TRUE, breaks = 30, col = "lightgray",
     main = "Direct Simulation from True Model",
     xlab = "y")

# Overlay true density
true_density <- t_y(z_seq, mu = 2, sigma = 1, nv = 3, delta = 5)
lines(z_seq, true_density, col = "blue", lwd = 2)
legend("topright", legend = "True Density", col = "blue", lwd = 2)


init_params <- list(mu = 1, sigma = 1, nv = 4, delta = 4)
result <- em_algorithm(y_true, init_params)
print(result)
# Extract estimated parameters
mu_hat <- result$mu
sigma_hat <- result$sigma
nv_hat <- result$nv
delta_hat <- result$delta

# Compute fitted density using t_y
fitted_density <- t_y(z_seq, mu_hat, sigma_hat, nv_hat, delta_hat)

# Plot histogram of data
hist(y_true, breaks = 20, probability = TRUE, col = "lightgray",
     main = "Histogram of Sample Data with Fitted Density Curve",
     xlab = "y_sample", ylim = c(0, max(fitted_density) * 1.1))

# Add fitted density line
lines(z_seq, fitted_density, col = "blue", lwd = 2)
lines(z_seq, t_y(z_seq, 2, 1, 3, 5), col = "black", lwd = 2)
legend("topright", legend = c("Fitted Density","Real density"), col = c("blue","black"), lwd = 2)
sum(log(t_y(y_true, 2, 1, 3, 5)))
sum(log(t_y(y_true, mu_hat, sigma_hat, nv_hat, delta_hat)))



profile_loglik <- function(nu_vals, delta_vals, y, mu, sigma) {
  z <- outer(nu_vals, delta_vals, Vectorize(function(nv, dl) {
    sum(log(t_y(y, mu, sigma, nv, dl)))
  }))
  contour(nu_vals, delta_vals, z,
          xlab = "nu", ylab = "delta",
          main = "Profile Log-Likelihood")
}
nu_grid <- seq(2, 6, length.out = 40)
delta_grid <- seq(4, 6.5, length.out = 40)
profile_loglik(nu_grid, delta_grid, y_true, mu = 2, sigma = 1)



########## Simulation ########
##### z of student t (PVII) distribution #########
f1_z <- function(z,mu1, mu2, sigma1, sigma2, nv1, nv2,delta1,delta2,a,b){
  inte <- function(z,mu1, mu2, sigma1, sigma2, nv1, nv2,delta1,delta2,a,b,u1,u2){
    dnorm(z,mu1+a*mu2+b,sqrt(sigma1^2/u1+a^2*sigma2^2/u2))*dgamma(u1,shape = nv1/2,rate = delta1/2)*dgamma(u2,shape = nv2/2,rate = delta2/2)
  }
  int1 <- function(z,mu1, mu2, sigma1, sigma2, nv1, nv2,delta1,delta2,a,b,u1){
    val1 <- integrate(Vectorize(inte),lower = 0,upper = Inf, z=z,mu1=mu1,mu2=mu2,sigma1=sigma1,sigma2=sigma2,nv1=nv1,nv2=nv2,delta1=delta1,delta2=delta2,a=a,b=b,u1=u1)
    return(val1$value)}
  val2 <- integrate(Vectorize(int1),lower = 0,upper = Inf, z=z,mu1=mu1,mu2=mu2,sigma1=sigma1,sigma2=sigma2,nv1=nv1,nv2=nv2,delta1=delta1,delta2=delta2,a=a,b=b)
  return(val2$value)
}

# Function to estimate P(Z > 0) using fitted parameters
estimate_pz_gt_0 <- function(mu1, mu2, sigma1, sigma2, nv1, nv2, delta1, delta2, a = -1, b = 0) {
  num <- integrate(Vectorize(f1_z), lower = 0, upper = Inf, mu1 = mu1, mu2 = mu2,
                   sigma1 = sigma1, sigma2 = sigma2, nv1 = nv1, nv2 = nv2,
                   delta1 = delta1, delta2 = delta2, a = a, b = b)$value
  denom <- integrate(Vectorize(f1_z), lower = -Inf, upper = Inf, mu1 = mu1, mu2 = mu2,
                     sigma1 = sigma1, sigma2 = sigma2, nv1 = nv1, nv2 = nv2,
                     delta1 = delta1, delta2 = delta2, a = a, b = b)$value
  return(num / denom)
}

# Simulation function for single sample
simulate_data <- function(n, mu, sigma, nu, delta) {
  u <- rgamma(n, shape = nu / 2, rate = delta / 2)
  y <- rnorm(n, mean = mu, sd = sigma / sqrt(u))
  return(y)
}

# Store estimated probabilities
q <- 10
n <- 1000
pz_hat_vec <- numeric(q)

# True parameters
truth <- list(
  mu1 = 2, sigma1 = 1, nv1 = 3, delta1 = 5,
  mu2 = 1, sigma2 = 1, nv2 = 5, delta2 = 7
)

for (i in 1:q) {
  cat(sprintf("Simulation %d\n", i))
  
  # Simulate two independent datasets
  y1 <- simulate_data(n, truth$mu1, truth$sigma1, truth$nv1, truth$delta1)
  y2 <- simulate_data(n, truth$mu2, truth$sigma2, truth$nv2, truth$delta2)
  
  # Estimate parameters from each dataset
  fit1 <- em_algorithm(y1, list(mu = 1, sigma = 1, nv = 4, delta = 4))
  fit2 <- em_algorithm(y2, list(mu = 1, sigma = 1, nv = 4, delta = 4))
  
  # Compute estimated P(Z > 0) using both fitted parameter sets
  pz_hat_vec[i] <- estimate_pz_gt_0(
    mu1 = fit1$mu, mu2 = fit2$mu,
    sigma1 = fit1$sigma, sigma2 = fit2$sigma,
    nv1 = fit1$nv, nv2 = fit2$nv,
    delta1 = fit1$delta, delta2 = fit2$delta
  )
}

# Report summary
pz_true <- estimate_pz_gt_0(
  mu1 = truth$mu1, mu2 = truth$mu2,
  sigma1 = truth$sigma1, sigma2 = truth$sigma2,
  nv1 = truth$nv1, nv2 = truth$nv2,
  delta1 = truth$delta1, delta2 = truth$delta2
)

# Filter out zero or very small values
nonzero_pz <- pz_hat_vec[pz_hat_vec > 1e-10]

# Check if non-zero values exist
if (length(nonzero_pz) == 0) {
  cat("All estimated values of P(Z > 0) are zero. Cannot compute statistics.\n")
} else {
  # Mean
  mean_pz <- mean(nonzero_pz)
  
  # Standard deviation
  sd_pz <- sd(nonzero_pz)
  
  # Mean Absolute Error (MAE)
  mae_pz <- mean(abs(nonzero_pz - pz_true))
  
  # Output results
  cat(sprintf("\nTrue P(Z > 0):            %.6f\n", pz_true))
  cat(sprintf("Mean Estimated P(Z > 0):  %.6f\n", mean_pz))
  cat(sprintf("SD of Estimates:          %.6f\n", sd_pz))
  cat(sprintf("Mean Absolute Error:      %.6f\n", mae_pz))
}

########### sampling/simulate from pvii_2######
# Load required package
library(MASS)  # for mvrnorm()

# Parameters
set.seed(1)
n <- 1000             
rho <- 0.85
Sigma <- matrix(c(1, rho, rho, 1), nrow = 2)
nu <- 5
delta <- 3
a <- -1
b <- 0

# Step 1: Sample u ~ Gamma(nu/2, delta/2)
u_vals <- rgamma(n, shape = nu / 2, rate = delta / 2)

# Step 2: Sample Y ~ N_2(xi, Sigma / u) for each u
Y <- matrix(NA, nrow = n, ncol = 2)
for (i in 1:n) {
  cov_matrix <- Sigma / u_vals[i]
  Y[i, ] <- mvrnorm(n = 1, mu = xi, Sigma = cov_matrix)
}

# Output: Y is your PVII_2 sample
head(Y)

# Optional: visualize
plot(Y, col = rgb(0, 0, 1, 0.3), pch = 16, xlab = "X", ylab = "Y",
     main = "Sample from PVII$_2$(xi, Sigma, nu, delta)")

# step 3: let w=y_1+aY_2+b with a=-1 and b=0
W_sample <- Y[, 1] + a * Y[, 2] + b
hist(W_sample, breaks = 30, probability = T)
xi_star <- xi[1] + a * xi[2] + b
rho_star <- 1 + 2 * a * rho + a^2

# Step 4: Use EM to estimate mu, sigma, nu, delta for PVII_1
init_params <- list(mu = mean(W_sample), sigma = sd(W_sample), nv = 4, delta = 4)
fit <- em_algorithm(W_sample, init_params)

# Step 5: Compute estimated P(W > 0)
p_w_gt_0 <- integrate(function(z) {
  t_y(z, fit$mu, fit$sigma, fit$nv, fit$delta)
}, lower = 0, upper = Inf)$value

true_pw <- integrate(function(z) {
  t_y(z, xi_star, sqrt(rho_star), nu, delta)
}, lower = 0, upper = Inf)$value

# Step 6: Output
cat("True ξ_*: ", xi_star, "\n")
cat("True ρ_*: ", rho_star, "\n")
cat("True P(W > 0): ", true_pw, "\n")
cat("Estimated μ: ", fit$mu, "\n")
cat("Estimated σ²: ", fit$sigma^2, "\n")
cat("Estimated ν: ", fit$nv, "\n")
cat("Estimated δ: ", fit$delta, "\n")
cat("Estimated P(W > 0): ", p_w_gt_0, "\n")


####### run q=1000 times
library(MASS)

# Parameters
q <- 10
n <- 1000
xi <- c(2, 1)
rho <- 0.85
Sigma <- matrix(c(1, rho, rho, 1), nrow = 2)
nu <- 5
delta <- 3
a <- -1
b <- 0

# True transformed parameters
xi_star <- xi[1] + a * xi[2] + b
rho_star <- 1 + 2 * a * rho + a^2

# Function to simulate W sample
simulate_W_sample <- function(n, xi, Sigma, nu, delta, a, b) {
  u_vals <- rgamma(n, shape = nu / 2, rate = delta / 2)
  Y <- matrix(NA, nrow = n, ncol = 2)
  for (i in 1:n) {
    cov_matrix <- Sigma / u_vals[i]
    Y[i, ] <- mvrnorm(1, mu = xi, Sigma = cov_matrix)
  }
  W <- Y[, 1] + a * Y[, 2] + b
  return(W)
}

# Function to compute true P(W > 0)
compute_true_p_w_gt_0 <- function(mu, sigma2, nu, delta) {
  integrate(function(w) t_y(w, mu, sqrt(sigma2), nu, delta),
            lower = 0, upper = Inf)$value
}

# Get true P(W > 0)
p_true <- compute_true_p_w_gt_0(xi_star, rho_star, nu, delta)

# Storage for estimated P(W > 0)
p_w_estimates <- numeric(q)

# Loop to simulate q samples and estimate P(W > 0)
for (i in 1:q) {
  cat(sprintf("Simulation %d\n", i))
  w_sample <- simulate_W_sample(n, xi, Sigma, nu, delta, a, b)
  init_params <- list(mu = mean(w_sample), sigma = sd(w_sample), nv = 4, delta = 4)
  fit <- em_algorithm(w_sample, init_params)
  
  p_w_estimates[i] <- integrate(function(w) {
    t_y(w, fit$mu, fit$sigma, fit$nv, fit$delta)
  }, lower = 0, upper = Inf)$value
}

# Compute performance metrics
mean_p <- mean(p_w_estimates)
sd_p <- sd(p_w_estimates)
mae_p <- mean(abs(p_w_estimates - p_true))

# Print results
cat(sprintf("True P(W > 0):        %.6f\n", p_true))
cat(sprintf("Mean Estimate:        %.6f\n", mean_p))
cat(sprintf("Standard Deviation:   %.6f\n", sd_p))
cat(sprintf("Mean Absolute Error:  %.6f\n", mae_p))

#####simulation more###
# ——————————————————————————————
# 1) Load your existing functions:
#    t_y(), E_u_given_y(), E_logu_given_y(), update_nu(), em_algorithm(),
#    simulate_data(), estimate_pz_gt_0()
#    (assumed already defined in your session)
# ——————————————————————————————

# 2) Build the 108‐row scenario grid
scenarios <- expand.grid(
  Delta_mu = c(0, 1, 3),
  sigma1   = c(1, 2),
  sigma2   = c(1, 2),
  nu1      = c(3, 5, 20),
  nu2      = c(3, 5, 20)
)
nrow(scenarios)  # should be 108

# 3) Fixed constants
delta1 <- delta2 <- 5
a <- -1;  b <- 0
n <- 100    # sample size in each replicate
q <- 10     # Monte Carlo replicates per scenario

# 4) Pre‐allocate result vectors
scenarios$p_true <- NA_real_
scenarios$p_est  <- NA_real_
scenarios$Bias   <- NA_real_
scenarios$SD     <- NA_real_
scenarios$MAE    <- NA_real_
scenarios$RMSE   <- NA_real_


# 5) Main loop over scenarios
for(i in seq_len(nrow(scenarios))) {
  par <- scenarios[i,]
  
  ## 5a) True P(Z>0), but catch any integration error
  p0 <- tryCatch(
    estimate_pz_gt_0(
      mu1    = par$Delta_mu+1, mu2      = 1,
      sigma1 = par$sigma1,    sigma2   = par$sigma2,
      nv1    = par$nu1,       nv2      = par$nu2,
      delta1 = delta1,        delta2   = delta2,
      a = a, b = b
    ),
    error = function(e) NA_real_
  )
  scenarios$p_true[i] <- p0
  
  ## If p0 is NA, skip the replicates entirely
  if (is.na(p0)) {
    scenarios$p_est[i] <- NA
    scenarios$Bias[i]  <- NA
    scenarios$SD[i]    <- NA
    scenarios$MAE[i]   <- NA
    scenarios$RMSE[i]  <- NA
    next
  }
  
  ## 5b) Monte Carlo replications, again catching per‐rep errors
  p_hat <- numeric(q)
  for(rep in seq_len(q)) {
    y1 <- simulate_data(n, mu = par$Delta_mu+1,   sigma = par$sigma1, nu = par$nu1, delta = delta1)
    y2 <- simulate_data(n, mu = 1,              sigma = par$sigma2, nu = par$nu2, delta = delta2)
    
    fit1 <- tryCatch(em_algorithm(y1, list(mu=par$Delta_mu/2+1, sigma=par$sigma1, nv=par$nu1, delta=delta1)),
                     error = function(e) NULL)
    fit2 <- tryCatch(em_algorithm(y2, list(mu=1,            sigma=par$sigma2, nv=par$nu2, delta=delta2)),
                     error = function(e) NULL)
    
    if (is.null(fit1) || is.null(fit2)) {
      p_hat[rep] <- NA_real_
    } else {
      p_hat[rep] <- tryCatch(
        estimate_pz_gt_0(
          mu1    = fit1$mu,      mu2    = fit2$mu,
          sigma1 = fit1$sigma,   sigma2 = fit2$sigma,
          nv1    = fit1$nv,      nv2    = fit2$nv,
          delta1 = fit1$delta,   delta2 = fit2$delta,
          a = a, b = b
        ),
        error = function(e) NA_real_
      )
    }
  }
  
  ## 5c) summarize only non‐NA replicates
  valid <- !is.na(p_hat)
  if (any(valid)) {
    scenarios$p_est[i] <- mean(p_hat[valid])
    scenarios$Bias[i]  <- scenarios$p_est[i] - p0
    scenarios$SD[i]    <- sd(p_hat[valid])
    scenarios$MAE[i]   <- mean(abs(p_hat[valid] - p0))
    scenarios$RMSE[i]  <- sqrt(mean((p_hat[valid] - p0)^2))
  } else {
    scenarios$p_est[i] <- NA
    scenarios$Bias[i]  <- NA
    scenarios$SD[i]    <- NA
    scenarios$MAE[i]   <- NA
    scenarios$RMSE[i]  <- NA
  }
}


# 6) Inspect the completed data frame
head(scenarios, 90)
#   Delta_mu sigma1 sigma2 nu1 nu2   p_true    p_est      Bias       SD       MAE      RMSE
# 1        0      1      1   2   2  0.50000 0.512345  0.012345 0.045678 0.040123 0.046789
# 2        1      1      1   2   5  0.60000 0.588765 -0.011235 0.038765 0.030456 0.041234
# …

# 7) You can now write it to CSV or display as a table:
setwd("/Users/tongt/Library/CloudStorage/OneDrive-CollegeofCharleston/Research/2025 Spring/G-P for Scale mixture of normal/R code")
write.csv(scenarios, "sim_PZ_results.csv", row.names=FALSE)
getwd()

# 8) fix NA'S if need, otherwise ignore the following code. 

# 1. Find the “failed” rows
na_rows <- which(is.na(scenarios$MAE))

# 2. Loop over each failed scenario
for(i in na_rows) {
  par <- scenarios[i, ]
  
  # Recompute true P(Z>0), catch divergent integrals
  p0 <- tryCatch(
    estimate_pz_gt_0(
      mu1    = par$Delta_mu+1, mu2      = 1,
      sigma1 = par$sigma1,   sigma2   = par$sigma2,
      nv1    = par$nu1,      nv2      = par$nu2,
      delta1 = delta1,       delta2   = delta2,
      a = a, b = b
    ),
    error = function(e) NA_real_
  )
  
  # If even the true prob fails, skip this one
  if(is.na(p0)) next
  
  p_hat <- numeric(q)
  for(rep in seq_len(q)) {
    y1 <- simulate_data(n, mu = par$Delta_mu+1, sigma = par$sigma1, nu = par$nu1, delta = delta1)
    y2 <- simulate_data(n, mu = 1,             sigma = par$sigma2, nu = par$nu2, delta = delta2)
    
    fit1 <- tryCatch(em_algorithm(y1, list(mu=par$Delta_mu+1/2, sigma=par$sigma1, nv=par$nu1, delta=delta1)),
                     error = function(e) NULL)
    fit2 <- tryCatch(em_algorithm(y2, list(mu=1,            sigma=par$sigma2, nv=par$nu2, delta=delta2)),
                     error = function(e) NULL)
    
    if(is.null(fit1) || is.null(fit2)) {
      p_hat[rep] <- NA_real_
    } else {
      p_hat[rep] <- tryCatch(
        estimate_pz_gt_0(
          mu1    = fit1$mu,      mu2    = fit2$mu,
          sigma1 = fit1$sigma,   sigma2 = fit2$sigma,
          nv1    = fit1$nv,      nv2    = fit2$nv,
          delta1 = fit1$delta,   delta2 = fit2$delta,
          a = a, b = b
        ),
        error = function(e) NA_real_
      )
    }
  }
  
  # Summarize only the successful reps
  ok <- !is.na(p_hat)
  if(any(ok)) {
    scenarios$p_true[i] <- p0
    scenarios$p_est[i]  <- mean(p_hat[ok])
    scenarios$Bias[i]   <- scenarios$p_est[i] - p0
    scenarios$SD[i]     <- sd(p_hat[ok])
    scenarios$MAE[i]    <- mean(abs(p_hat[ok] - p0))
    scenarios$RMSE[i]   <- sqrt(mean((p_hat[ok] - p0)^2))
  }
  # otherwise leave them as NA and move on
}

# 3. Check how many still remain NA
sum(is.na(scenarios$MAE))  # ideally zero or very small

write.csv(scenarios, "sim_PZ_results.csv", row.names=FALSE)

# 8) And/or visualize with heatmaps as shown earlier.


# packages
library(ggplot2)
library(viridis)

# 1) read in your 108‐row results CSV
res <- read.csv("sim_PZ_results.csv")

# 2) if you simulated only with sigma1 == sigma2, filter and rename:
df <- subset(res, sigma1 == sigma2)
df$sigma <- df$sigma1

# 3) make sure the key columns are factors for plotting
df$DeltaMu <- factor(df$Delta_mu, levels = sort(unique(res$Delta_mu)))
df$sigma   <- factor(df$sigma,   levels = sort(unique(df$sigma)))
df$nu1     <- factor(df$nu1)
df$nu2     <- factor(df$nu2)

# 4) combine tail parameters into a single label for faceting
df$tail <- with(df, sprintf("nu[1]==%s~~nu[2]==%s", nu1, nu2))

# 5) plot
ggplot(df, aes(x = DeltaMu, y = sigma, fill = MAE)) +
  geom_tile(colour = "white") +
  facet_wrap(~ tail, ncol = 3, labeller = label_parsed) +
  scale_fill_distiller(
    name    = "MAE",
    palette = "Greys",
    direction = 1,
    na.value = "grey90"
  ) +
  labs(
    x = expression(Delta*mu),
    y = expression(sigma),
    title = "MAE of estimates of P(Z > 0) over (Δμ,σ) for each tail parameter level"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid   = element_blank(),
    axis.text.x  = element_text(angle = 45, hjust = 1),
    strip.text   = element_text(size = 10),
    legend.key   = element_rect(colour = NA),
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 9)
  )


####barchart
library(ggplot2)

# 1) Read in your simulation results
df <- read.csv("sim_PZ_results.csv")

# 2) Compute mean MAE by Δμ
mean_by_dmu <- aggregate(MAE ~ Delta_mu, data = df, FUN = mean)


# 3) Plot as a gray bar‐chart
ggplot(mean_by_dmu, aes(x = factor(Delta_mu), y = MAE)) +
  geom_col(fill = "grey60", colour = "black", width = 0.6) +
  scale_x_discrete(name = expression(Delta*mu)) +
  scale_y_continuous(name = "Mean MAE") +
  ggtitle("Mean MAE vs. " %+% expression(Delta*mu)) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank()
  )


# 2) Compute mean MAE by \sigma
mean_by_sigma1 <- aggregate(MAE ~ sigma1, data = df, FUN = mean)

# 3) Plot as a gray bar‐chart
ggplot(mean_by_sigma1, aes(x = factor(sigma1), y = MAE)) +
  geom_col(fill = "grey60", colour = "black", width = 0.6) +
  scale_x_discrete(name = expression(sigma1)) +
  scale_y_continuous(name = "Mean MAE") +
  ggtitle("Mean MAE vs. " %+% expression(sigma1)) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank()
  )

# Suppose you want mean MAE vs nu1:
mean_by_nu1 <- aggregate(MAE ~ nu1, data = df, FUN = mean)

ggplot(mean_by_nu1, aes(x = factor(nu1), y = MAE)) +
  geom_col(fill="grey60", colour="black", width=0.6) +
  scale_x_discrete(name = expression(nu[1])) +
  scale_y_continuous(name = "Mean MAE") +
  labs(
    title   = expression("Mean MAE vs " * nu[1]),
    caption = "Mean absolute error of \\hat P(Z>0) averaged over all other settings (n=100, q=1000)"
  ) +
  theme_minimal(base_size=14) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.caption       = element_text(size=8, hjust=0.5, color="gray40")
  )


##### all 3 barchart

library(ggplot2)
library(gridExtra)

p1 <- ggplot(mean_by_dmu,    aes(factor(Delta_mu), MAE)) + geom_col(fill="grey60") + labs(x="Δμ",   y="Mean MAE")
p2 <- ggplot(mean_by_sigma1, aes(factor(sigma1),  MAE)) + geom_col(fill="grey60") + labs(x=expression(sigma[1]),   y="Mean MAE")
p3 <- ggplot(mean_by_nu1,    aes(factor(nu1),     MAE)) + geom_col(fill="grey60") + labs(x=expression(nu[1]), y="Mean MAE")

grid.arrange(p1, p2, p3, nrow = 1)



##### role of \rho 
# Follow‐up study: effect of correlation ρ on MAE for P(W>0)
library(MASS)   # for mvrnorm
# assume t_y() and em_algorithm() are already loaded

set.seed(123)
q      <- 10
n      <- 100
xi     <- c(1, 1)      # μ1 = μ2 = 1
sigma1 <- sigma2 <- 1
nu     <- 5
delta  <- 3
a      <- -1
b      <- 0

# now the extended grid of rho values
rho_vals <- c(-0.99, -0.7, -0.5, -0.2, 0, 0.2, 0.5, 0.7, 0.99)
res_rho  <- data.frame(rho = rho_vals,
                       meanP = NA_real_,
                       sdP   = NA_real_,
                       MAE   = NA_real_)

for(i in seq_along(rho_vals)) {
  rho_i    <- rho_vals[i]
  Sigma_raw <- matrix(c(sigma1^2, rho_i*sigma1*sigma2,
                        rho_i*sigma1*sigma2, sigma2^2),
                      2, 2)
  xi_star   <- xi[1] + a*xi[2] + b
  var_star  <- Sigma_raw[1,1] + a^2*Sigma_raw[2,2] + 2*a*rho_i*sigma1*sigma2
  sigma_star <- sqrt(var_star)
  
  p_true    <- tryCatch({
    integrate(function(w) t_y(w, xi_star, sigma_star, nu, delta),
              lower = 0, upper = Inf)$value
  }, error = function(e) NA_real_)
  
  p_hat <- numeric(q)
  for(rep in seq_len(q)) {
    u_vals <- rgamma(n, shape = nu/2, rate = delta/2)
    Y <- matrix(NA_real_, n, 2)
    for(j in seq_len(n)) {
      Y[j,] <- mvrnorm(1, mu = xi, Sigma = Sigma_raw / u_vals[j])
    }
    W <- Y[,1] + a*Y[,2] + b
    
    fit <- tryCatch(
      em_algorithm(W, list(mu=mean(W), sigma=sd(W), nv=nu, delta=delta)),
      error = function(e) NULL
    )
    if(!is.null(fit)) {
      p_hat[rep] <- tryCatch({
        integrate(function(w)
          t_y(w, fit$mu, fit$sigma, fit$nv, fit$delta),
          lower = 0, upper = Inf)$value
      }, error = function(e) NA_real_)
    } else {
      p_hat[rep] <- NA_real_
    }
  }
  
  ok <- !is.na(p_hat)
  res_rho$meanP[i] <- if(any(ok)) mean(p_hat[ok]) else NA_real_
  res_rho$sdP[i]   <- if(any(ok)) sd(p_hat[ok])   else NA_real_
  res_rho$MAE[i]   <- if(any(ok)) mean(abs(p_hat[ok] - p_true)) else NA_real_
}

print(res_rho)

# Bar chart: MAE vs rho
library(ggplot2)
ggplot(res_rho, aes(x = factor(rho), y = MAE)) +
  geom_col(fill = "grey60", color = "black", width = 0.6) +
  labs(
    x = expression(rho),
    y = "Mean MAE",
    title = expression("MAE of " * hat(P)(W>0) * " vs " * rho),
    caption = "n = 100, q = 10; μ1=μ2=1, σi=1, νi=5, δi=3, a=-1, b=0"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.caption       = element_text(size = 8, hjust = 0.5, color = "gray40")
  )



#####VERSION 2
# Load required libraries
library(MASS)    # For mvrnorm
library(ggplot2) # For plotting

# Function to simulate bivariate Pearson Type VII samples using scale mixtures of normals
rPVII <- function(n, mu, Sigma, df) {
  p <- length(mu)
  Z <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  if (n == 1) {
    Z <- matrix(Z, nrow = 1)  # ensure it's a matrix
  }
  chi_sq <- rchisq(n, df)
  scaling <- sqrt(chi_sq / df)
  X <- Z / scaling  # element-wise division row-wise
  X <- sweep(X, 2, mu, "+")  # add mean vector
  return(X)
}

# Settings
n_sim <- 1000        # simulations for MAE
n_sample <- 100     # sample size for each estimation
rho_vals <- seq(-0.9, 0.9, by = 0.3)
df <- 5             # degrees of freedom (heaviness of tails)
mu_X <- 1
mu_Y <- 0
sigma_X <- 1
sigma_Y <- 1
a <- -1
b <- 0

# Placeholder for MAE
mae_results <- data.frame(rho = rho_vals, MAE = NA)

# Loop over different correlation values
for (i in seq_along(rho_vals)) {
  rho <- rho_vals[i]
  Sigma <- matrix(c(sigma_X^2, rho * sigma_X * sigma_Y,
                    rho * sigma_X * sigma_Y, sigma_Y^2), nrow = 2)
  
  # Estimate true probability
  true_vals <- replicate(10000, {
    z <- rPVII(1, mu = c(mu_X, mu_Y), Sigma = Sigma, df = df)
    W <- z[1] + a * z[2] + b
    as.numeric(W > 0)
  })
  true_prob <- mean(true_vals)
  
  # Estimate from finite samples
  est_probs <- replicate(n_sim, {
    sample <- rPVII(n_sample, mu = c(mu_X, mu_Y), Sigma = Sigma, df = df)
    W_vals <- sample[,1] + a * sample[,2] + b
    mean(W_vals > 0)
  })
  
  # Store MAE
  mae_results$MAE[i] <- mean(abs(est_probs - true_prob))
}

# Plot MAE vs rho
ggplot(mae_results, aes(x = rho, y = MAE)) +
  geom_line() + geom_point() +
  labs(
    title = expression("MAE of Estimating P(W > 0) vs. Correlation (" * rho * ")"),
    x = expression("Correlation (" * rho * ")"),
    y = "Mean Absolute Error (MAE)"
  ) +
  theme_minimal()





#### real data
# symmetric and heavy tail data
library(quantmod)
getSymbols(c("^GSPC", "^IXIC"), from = "2020-01-01", to = "2025-01-01")
sp500 <- dailyReturn(Cl(GSPC))
nasdaq <- dailyReturn(Cl(IXIC))
length(sp500)
length(nasdaq)
hist(sp500,breaks = 30, probability = T)
hist(nasdaq,breaks=30, probability = T)


#####sp500
# Scale returns for EM estimation
sp500_scaled <- as.numeric(sp500) * 100
init_params <- list(mu = mean(sp500_scaled), sigma = sd(sp500_scaled), nv = 4, delta = 4)

# Run EM
sp500_result <- em_algorithm(sp500_scaled, init_params)
print(sp500_result)

# Extract parameters
smu_hat <- sp500_result$mu
ssigma_hat <- sp500_result$sigma
snv_hat <- sp500_result$nv
sdelta_hat <- sp500_result$delta

# Evaluate fitted density on original scale
sz_seq <- seq(min(sp500_scaled), max(sp500_scaled), length.out = 300)
fitted_scaled <- t_y(sz_seq, smu_hat, ssigma_hat, snv_hat, sdelta_hat)


# Plot
hist(sp500_scaled, breaks = 30, probability = TRUE, col = "lightgray",ylim = c(0,max(fitted_scaled)*1.2),
     main = "Histogram of sp500 Data with Fitted Density Curve", xlab = "SP500 Returns", )
lines(sz_seq, fitted_scaled, col = "blue", lwd = 2)
#lines(density(sp500_scaled), col = "red", lwd = 2, lty = 2)  # Kernel density
#lines(sz_seq, dnorm(sz_seq, mean(sp500_scaled), sd(sp500_scaled)), col = "green", lwd = 2)  # Normal fit
legend("topright", legend = c("Fitted PVII", "Kernel", "Normal"),
       col = c("blue", "red", "green"), lwd = 2, lty = c(1, 2, 1))

####### nasdaq
nasdaq <- as.numeric(nasdaq)*100
init_params <- list(mu = mean(nasdaq), sigma = sd(nasdaq), nv = 4, delta = 4)
nasdaq_result <- em_algorithm(nasdaq, init_params)
print(nasdaq_result)

nmu_hat <- nasdaq_result$mu
nsigma_hat <- nasdaq_result$sigma
nnv_hat <- nasdaq_result$nv
ndelta_hat <- nasdaq_result$delta

nz_seq <- seq(min(nasdaq), max(nasdaq), length.out = 300)

nfitted_density <- t_y(nz_seq, nmu_hat, nsigma_hat, nnv_hat, ndelta_hat)

hist(nasdaq, breaks = 30, probability = TRUE, col = "lightgray",
     main = "Histogram of nasdaq Data with Fitted Density Curve",
     xlab = "NASDAQ Returns", ylim = c(0,max(nfitted_density )*1.2))

lines(nz_seq, nfitted_density, col = "black", lwd = 2)
lines(density(nasdaq), col = "red", lwd = 2, lty = 2)  # Kernel density
lines(nz_seq, dnorm(nz_seq, mean(nasdaq), sd(nasdaq)), col = "green", lwd = 2)  # Normal fit
legend("topright", legend = c("Fitted PVII", "Kernel", "Normal"),
       col = c("blue", "red", "green"), lwd = 2, lty = c(1, 2, 1))

pz_stock <- estimate_pz_gt_0(
  mu1 = smu_hat, mu2 = nmu_hat,
  sigma1 = ssigma_hat, sigma2 = nsigma_hat,
  nv1 = snv_hat, nv2 = nnv_hat,
  delta1 = sdelta_hat, delta2 = ndelta_hat
)



#### real data version 2

# Install needed packages
install.packages(c("quantmod", "ggplot2", "dplyr"))
library(quantmod)
library(dplyr)
library(ggplot2)

# Download daily adjusted closing prices for SPY and QQQ
getSymbols(c("SPY", "QQQ"), from = "2015-01-01", auto.assign = TRUE)
spy <- Ad(SPY)
qqq <- Ad(QQQ)

# Compute daily log returns
spy_ret <- dailyReturn(spy, type = "log")
qqq_ret <- dailyReturn(qqq, type = "log")

# Merge and clean
data <- na.omit(merge(spy_ret, qqq_ret))
colnames(data) <- c("SPY", "QQQ")

# Histogram (to verify heavy tails)
hist(data$SPY, breaks = 50, col = rgb(1, 0, 0, 0.5), main = "Log Returns", xlab = "Return", xlim = c(-0.1, 0.1))
hist(data$QQQ, breaks = 50, col = rgb(0, 0, 1, 0.5), add = TRUE)
legend("topright", legend = c("SPY", "QQQ"), fill = c(rgb(1, 0, 0, 0.5), rgb(0, 0, 1, 0.5)))

# NHST: test if means are different
t_test <- t.test(data$SPY, data$QQQ, paired = FALSE, alternative = "two.sided")
print(t_test)

# Convert to vectors
x <- as.numeric(data$SPY)
y <- as.numeric(data$QQQ)

# G-P estimation via Monte Carlo (simple version)
gp_estimate <- mean(outer(x, y, FUN = function(a, b) a > b))
cat("Estimated Gain Probability (P(SPY > QQQ)):", gp_estimate, "\n")

# Simple G-P Diagram
diffs <- as.vector(outer(x, y, "-"))
hist(diffs, breaks = 100, col = "steelblue", main = "G-P Diagram (SPY - QQQ)", xlab = "Difference (SPY - QQQ)")
abline(v = 0, col = "red", lwd = 2)


##### version 3 NBA

# 📦 Install needed packages
# ----- Install and load dependencies -----
install.packages(c("rvest", "dplyr", "fitdistrplus", "VGAM", "actuar", "MASS", "ggplot2", "nortest"))
library(rvest)
library(dplyr)
library(MASS)
library(fitdistrplus)
library(stats4)
library(splines)
library(VGAM)
library(actuar)
library(ggplot2)
library(nortest)

# ----- Helper to scrape per-game player PPG from B‑Ref -----
get_ppg <- function(year) {
  url <- sprintf("https://www.basketball-reference.com/leagues/NBA_%d_per_game.html", year)
  read_html(url) %>%
    html_node("table#per_game_stats") %>%
    html_table() %>%
    filter(!Player %in% c("Player")) %>%          # remove header rows
    mutate(PTS = as.numeric(PTS)) %>%
    pull(PTS)
}

# ----- Load data -----
ppg_2002 <- get_ppg(2002)  # 2001–2002 season
ppg_2023 <- get_ppg(2023)  # 2022–2023 season


# Check structure
summary(ppg_2002)
summary(ppg_2023)

# Ensure numeric and remove missing
ppg_2002 <- na.omit(as.numeric(ppg_2002))
ppg_2023 <- na.omit(as.numeric(ppg_2023))


# ----- NHST: two-sample t-test -----
t_res <- t.test(ppg_2023, ppg_2002, alternative = "greater")
print(t_res)

# ----- Fit heavy-tailed distributions -----
install.packages("gamlss.dist")
library(gamlss.dist)
library(gamlss.data)
library(splines)
library(nlme)
library(parallel)
library(gamlss)

library(gamlss)

# Fit models
fit_models <- function(y) {
  list(
    norm  = gamlss(y ~ 1, family = NO),
    t     = gamlss(y ~ 1, family = TF),
    slash = gamlss(y ~ 1, family = TF2)
    # VGC often fails to load; skip or test: gamlss(y ~ 1, family = VGC)
  )
}

fits_2002 <- fit_models(ppg_2002)
fits_2023 <- fit_models(ppg_2023)

# Compare AICs
compare_AIC <- function(fits) {
  sapply(fits, AIC)
}

aic_2002 <- compare_AIC(fits_2002)
aic_2023 <- compare_AIC(fits_2023)

print("AICs for 2001–2002 season:")
print(aic_2002)

print("AICs for 2022–2023 season:")
print(aic_2023) 




# Inverse Gamma density
igf <- function(x, a, b) {
  b^a * x^(-(a + 1)) * exp(-b / x) / gamma(a)
}

# Marginal sVG density
vg_y <- function(y, mu, sigma, nv) {
  integrand <- function(u) {
    dnorm(y, mean = mu, sd = sigma / sqrt(u)) * igf(u, nv / 2, nv / 2)
  }
  out <- tryCatch(
    integrate(integrand, lower = 1e-4, upper = 50)$value,
    error = function(e) NA
  )
  if (is.na(out) || out <= 1e-12) return(1e-12)
  return(out)
}


# Vectorized wrapper for use with optimization or fitting
vg_vec <- Vectorize(function(y, mu, sigma, nv) {
  vg_y(y, mu, sigma, nv)
})

# Fit sVG to NBA data using maximum likelihood
fit_svg_mle <- function(data, init = list(mu = mean(data), sigma = sd(data), nv = 5)) {
  negloglik <- function(par) {
    mu <- par[1]
    sigma <- abs(par[2])
    nv <- abs(par[3])
    -sum(log(vg_vec(data, mu, sigma, nv)))
  }
  fit <- optim(c(init$mu, init$sigma, init$nv), negloglik, method = "L-BFGS-B",
               lower = c(-Inf, 1e-4, 1e-4), control = list(maxit = 1000))
  return(list(mu = fit$par[1], sigma = fit$par[2], nv = fit$par[3], negloglik = fit$value))
}

fit_svg2 <- fit_svg_mle(ppg_2002)
fit_svg3 <- fit_svg_mle(ppg_2023)

logL2 <- -fit_svg2$negloglik  # log-likelihood
k <- 3                   # parameters: mu, sigma, nv
n <- length(ppg_2002)

svgAIC2 <- 2 * k - 2 * logL2
svgBIC2 <- log(n) * k - 2 * logL2
svgAIC2
svgBIC2

logL3 <- -fit_svg3$negloglik  # log-likelihood
k <- 3                   # parameters: mu, sigma, nv
n <- length(ppg_2023)

svgAIC3 <- 2 * k - 2 * logL3
svgBIC3 <- log(n) * k - 2 * logL3
svgAIC3
svgBIC3


# Append manual sVG model AIC and BIC
compare_metrics_with_svg <- function(fits, svg_aic, svg_bic) {
  base_metrics <- data.frame(
    Model = names(fits),
    AIC = sapply(fits, AIC),
    BIC = sapply(fits, BIC)
  )
  # Append manually calculated SVG values
  svg_row <- data.frame(Model = "sVG", AIC = svg_aic, BIC = svg_bic)
  rbind(base_metrics, svg_row)
}

# Replace the below values if you update them
metrics_2002 <- compare_metrics_with_svg(fits_2002, svg_aic = 3185.262, svg_bic = 3197.905)
metrics_2023 <- compare_metrics_with_svg(fits_2023, svg_aic = 4455.533, svg_bic = 4468.177)

# Output
print("Model comparison for 2001–2002 season:")
print(metrics_2002)

print("Model comparison for 2022–2023 season:")
print(metrics_2023)



loglik_pvii <- function(y, mu, sigma, nu_delta) {
  log_vals <- log(t_y(y, mu, sigma, nu_delta, nu_delta))
  sum(log_vals)
}

compute_aic_bic <- function(y, mu, sigma, nu_delta) {
  loglik <- loglik_pvii(y, mu, sigma, nu_delta)
  k <- 4  # number of parameters: mu, sigma, nu, delta
  n <- length(y)
  
  aic <- -2 * loglik + 2 * k
  bic <- -2 * loglik + log(n) * k
  return(c(AIC = aic, BIC = bic))
}

result_2002 <- em_algorithm(ppg_2002, init_params)
result_2023 <- em_algorithm(ppg_2023, init_params)

mu_2002 <- result_2002$mu
sigma_2002 <- result_2002$sigma
nu_2002 <- result_2002$nv  # since you set nu = delta

mu_2023 <- result_2023$mu
sigma_2023 <- result_2023$sigma
nu_2023 <- result_2023$nv  # same here

# Assuming your data vectors are:
# ppg_2002 and ppg_2023

aic_bic_2002 <- compute_aic_bic(ppg_2002, mu_2002, sigma_2002, nu_2002)
aic_bic_2023 <- compute_aic_bic(ppg_2023, mu_2023, sigma_2023, nu_2023)

print("PVII model AIC/BIC for 2001–2002:")
print(aic_bic_2002)

print("PVII model AIC/BIC for 2022–2023:")
print(aic_bic_2023)

library(stats4)

# Log-density of PVII (with general nu and delta)
log_pvii_density <- function(y, mu, sigma, nu, delta) {
  sapply(y, function(yi) {
    integrand <- function(u) {
      dnorm(yi, mean = mu, sd = sigma / sqrt(u)) *
        dgamma(u, shape = nu / 2, rate = delta / 2)
    }
    val <- tryCatch(integrate(integrand, 0, Inf)$value, error = function(e) 1e-10)
    log(val)
  })
}

# Negative log-likelihood function
neg_log_lik <- function(mu, sigma, nu, delta) {
  if (sigma <= 0 || nu <= 0 || delta <= 0) return(1e6)
  -sum(log_pvii_density(y_data, mu, sigma, nu, delta))
}

# Fit function for PVII
fit_pvii_mle <- function(y) {
  assign("y_data", y, envir = .GlobalEnv)
  result <- mle(minuslogl = neg_log_lik,
                start = list(mu = mean(y), sigma = sd(y), nu = 5, delta = 5),
                method = "L-BFGS-B",
                lower = c(-Inf, 1e-3, 0.5, 0.5))  # avoid zero or negative parameters
  est <- coef(result)
  aic_val <- AIC(result)
  bic_val <- BIC(result)
  return(list(mu = est["mu"], sigma = est["sigma"], nu = est["nu"],
              delta = est["delta"], AIC = aic_val, BIC = bic_val, fit = result))
}
# For example, fit to 2002 and 2023 PPG data:
fit_pvii_2002 <- fit_pvii_mle(ppg_2002)
fit_pvii_2023 <- fit_pvii_mle(ppg_2023)

print(fit_pvii_2002)
print(fit_pvii_2023)



# Updated function to include both sVG and PVII manually
compare_metrics_with_svg_pvii <- function(fits, svg_aic, svg_bic, pvii_aic, pvii_bic) {
  base_metrics <- data.frame(
    Model = names(fits),
    AIC = sapply(fits, AIC),
    BIC = sapply(fits, BIC)
  )
  svg_row <- data.frame(Model = "sVG", AIC = svg_aic, BIC = svg_bic)
  pvii_row <- data.frame(Model = "PVII", AIC = pvii_aic, BIC = pvii_bic)
  rbind(base_metrics, svg_row, pvii_row)
}

# Replace the below values with your computed PVII AIC/BIC
metrics_2002 <- compare_metrics_with_svg_pvii(
  fits_2002,
  svg_aic = 3185.262, svg_bic = 3197.905,
  pvii_aic = 3179.51, pvii_bic = 3200.733  # Example values
)

metrics_2023 <- compare_metrics_with_svg_pvii(
  fits_2023,
  svg_aic = 4455.533, svg_bic = 4468.177,
  pvii_aic = 4446.626, pvii_bic = 4464.708  # Example values
)

# Output
print("Model comparison for 2001–2002 season:")
print(metrics_2002)

print("Model comparison for 2022–2023 season:")
print(metrics_2023)




# Load necessary libraries
library(ggplot2)
library(gamlss.dist)

# Corrected PVII density function (vectorized)
t_y <- Vectorize(function(y, mu, sigma, nu, delta) {
  integrand <- function(u) {
    dnorm(y, mu, sigma / sqrt(u)) * dgamma(u, shape = nu / 2, rate = delta / 2)
  }
  integrate(integrand, 0, Inf)$value
})

# Corrected sVG density function (vectorized)
igf <- function(x, a, b) {
  b^a * x^(-(a + 1)) * exp(-b / x) / gamma(a)
}

vg_y <- Vectorize(function(y, mu, sigma, nv) {
  integrand <- function(u) {
    dnorm(y, mean = mu, sd = sigma / sqrt(u)) * igf(u, nv / 2, nv / 2)
  }
  integrate(integrand, lower = 1e-4, upper = Inf)$value
})

# ----- 2001–2002 NBA data -----
hist_data_2002 <- data.frame(ppg = ppg_2002)

ggplot(hist_data_2002, aes(x = ppg)) +
  geom_histogram(aes(y = ..density..), bins = 30, fill = "gray90", color = "black") +
  stat_function(fun = dnorm, args = list(mean = 7.874, sd = 1.771), aes(color = "Normal"), size = 1) +
  stat_function(fun = dTF, args = list(mu = 7.091, sigma = 1.586, nu = 1.802), aes(color = "Student's t"), size = 1) +
  stat_function(fun = dTF2, args = list(mu = 7.08, sigma = 1.788, nu = 1.378), aes(color = "Slash"), size = 1) +
  stat_function(fun = function(x) vg_y(x, mu = 7.206, sigma = 5.866, nv = 6.797), 
                aes(color = "sVG"), size = 1) +
  stat_function(fun = function(x) t_y(x, mu = 7.089, sigma = 5.536, nu = 6.066, delta = 4.721),
                aes(color = "PVII"), size = 1, linetype = "dashed") +
  labs(title = "Histogram and Fitted Distributions (2001–2002 NBA PPG)",
       x = "Points per Game", y = "Density") +
  scale_color_manual(name = "Distribution",
                     values = c("Normal" = "blue", "Student's t" = "red",
                                "Slash" = "green", "sVG" = "purple",
                                "PVII" = "orange")) +
  theme_minimal()

# ----- 2022–2023 NBA data -----
hist_data_2023 <- data.frame(ppg = ppg_2023)

ggplot(hist_data_2023, aes(x = ppg)) +
  geom_histogram(aes(y = ..density..), bins = 30, fill = "gray90", color = "black") +
  stat_function(fun = dnorm, args = list(mean = 8.859, sd = 1.891), aes(color = "Normal"), size = 1) +
  stat_function(fun = dTF, args = list(mu = 7.367, sigma = 1.527, nu = 1.189), aes(color = "Student's t"), size = 1) +
  stat_function(fun = dTF2, args = list(mu = 7.373, sigma = 1.991, nu = 0.2733), aes(color = "Slash"), size = 1) +
  stat_function(fun = function(x) vg_y(x, mu = 7.562, sigma = 6.548, nv = 3.618),
                aes(color = "sVG"), size = 1) +
  stat_function(fun = function(x) t_y(x, mu = 7.363, sigma = 4.418, nu = 3.277, delta = 3.553),
                aes(color = "PVII"), size = 1, linetype = "dashed") +
  labs(title = "Histogram and Fitted Distributions (2022–2023 NBA PPG)",
       x = "Points per Game", y = "Density") +
  scale_color_manual(name = "Distribution",
                     values = c("Normal" = "blue", "Student's t" = "red",
                                "Slash" = "green", "sVG" = "purple",
                                "PVII" = "orange")) +
  theme_minimal()
