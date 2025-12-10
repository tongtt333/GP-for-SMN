#### real data
# symmetric and heavy tail data
library(quantmod)
getSymbols(c("^GSPC", "ASHR"), from = "2023-01-01", to = "2025-01-01")
sp500 <- dailyReturn(Cl(GSPC))
ashr <- dailyReturn(Cl(ASHR))
length(sp500)
length(ashr)
hist(sp500,breaks = 30, probability = T)
hist(ashr,breaks=30, probability = T)

cor(sp500,ashr)
library("e1071")
kurtosis(sp500)
kurtosis(ashr)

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
ashr<- as.numeric(ashr)*100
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
cor(sp500_scaled, ashr, method = "pearson")
## normal 

# Log-likelihood function for Normal
loglik_norm <- function(params, data) {
  mu <- params[1]
  sigma <- params[2]
  
  if (sigma <= 0) return(Inf)  # ensure positive sigma
  
  -sum(dnorm(data, mean = mu, sd = sigma, log = TRUE))  # negative log-likelihood
}

# Initial parameter guesses
init_params1 <- c(mean(sp500_scaled), sd(sp500_scaled))

init_params2 <- c(mean(ashr), sd(ashr))
# MLE via optim
fit1 <- optim(par = init_params1, fn = loglik_norm, data = sp500_scaled, method = "L-BFGS-B",
             lower = c(-Inf, 1e-6))
fit2 <- optim(par = init_params2, fn = loglik_norm, data = ashr, method = "L-BFGS-B",
              lower = c(-Inf, 1e-6))


# Extract MLE estimates
mu_hat1 <- fit1$par[1]
sigma_hat1 <- fit1$par[2]
loglik_max1 <- -fit1$value
n1 <- length(sp500_scaled)

mu_hat2 <- fit2$par[1]
sigma_hat2 <- fit2$par[2]
loglik_max2 <- -fit2$value
n2 <- length(ashr)

# AIC and BIC
aic1 <- -2 * loglik_max1 + 2 * 2  # 2 parameters: mu and sigma
bic1 <- -2 * loglik_max1 + log(n1) * 2

aic2 <- -2 * loglik_max2 + 2 * 2  # 2 parameters: mu and sigma
bic2 <- -2 * loglik_max2 + log(n2) * 2

# Output results
cat("Estimated mu1:", mu_hat1, "\n")
cat("Estimated sigma1:", sigma_hat1, "\n")
cat("Log-likelihood1:", loglik_max1, "\n")
cat("AIC1:", aic1, "\n")
cat("BIC1:", bic1, "\n")

cat("Estimated mu2:", mu_hat2, "\n")
cat("Estimated sigma2:", sigma_hat2, "\n")
cat("Log-likelihood2:", loglik_max2, "\n")
cat("AIC2:", aic2, "\n")
cat("BIC2:", bic2, "\n")

###### t distribution
# Log-likelihood function for Student's t-distribution
loglik_t <- function(params, data) {
  mu <- params[1]
  sigma <- params[2]
  df <- params[3]
  
  # Check parameter bounds
  if (sigma <= 0 || df <= 1) return(Inf)
  
  -sum(dt((data - mu) / sigma, df = df, log = TRUE) - log(sigma))  # scaled t
}

# Initial parameter guesses: mu, sigma, df
init_paramst1 <- c(mean(sp500_scaled), sd(sp500_scaled), 3)
init_paramst2 <- c(mean(ashr), sd(ashr), 3)

# MLE via optim
fit_t1 <- optim(par = init_paramst1, fn = loglik_t, data = sp500_scaled, method = "L-BFGS-B",
               lower = c(-Inf, 1e-6, 1.01), upper = c(Inf, Inf, 100))
fit_t2 <- optim(par = init_paramst2, fn = loglik_t, data = ashr, method = "L-BFGS-B",
                lower = c(-Inf, 1e-6, 1.01), upper = c(Inf, Inf, 100))

# Extract MLE estimates
mu_t1 <- fit_t1$par[1]
sigma_t1 <- fit_t1$par[2]
df_t1 <- fit_t1$par[3]
loglik_t_max1 <- -fit_t1$value

mu_t2 <- fit_t2$par[1]
sigma_t2 <- fit_t2$par[2]
df_t2 <- fit_t2$par[3]
loglik_t_max2 <- -fit_t2$value


# AIC and BIC
aic_t1 <- -2 * loglik_t_max1 + 2 * 3  # 3 parameters
bic_t1 <- -2 * loglik_t_max1 + log(n1) * 3

aic_t2 <- -2 * loglik_t_max2 + 2 * 3  # 3 parameters
bic_t2 <- -2 * loglik_t_max2 + log(n2) * 3

# Output results
cat("Estimated mu1:", mu_t1, "\n")
cat("Estimated sigma1:", sigma_t1, "\n")
cat("Estimated df (nu1):", df_t1, "\n")
cat("Log-likelihood1:", loglik_t_max1, "\n")
cat("AIC1:", aic_t1, "\n")
cat("BIC1:", bic_t1, "\n")

cat("Estimated mu2:", mu_t2, "\n")
cat("Estimated sigma2:", sigma_t2, "\n")
cat("Estimated df (nu2):", df_t2, "\n")
cat("Log-likelihood2:", loglik_t_max2, "\n")
cat("AIC2:", aic_t2, "\n")
cat("BIC2:", bic_t2, "\n")
## =========================
## Cauchy MLE for SP500 + ASHR
## =========================

# Log-likelihood function for Cauchy
loglik_cauchy <- function(params, data) {
  mu    <- params[1]       # location
  gamma <- params[2]       # scale (> 0)
  
  if (gamma <= 0) return(Inf)  # enforce positive scale
  
  -sum(dcauchy(data, location = mu, scale = gamma, log = TRUE))  # negative loglik
}

# Robust initial guesses (median & MAD are more stable for Cauchy)
init_cauchy_sp500 <- c(median(sp500_scaled), mad(sp500_scaled))
init_cauchy_ashr  <- c(median(ashr),         mad(ashr))

# MLE via optim (Cauchy for SP500)
fit_cauchy_sp500 <- optim(
  par   = init_cauchy_sp500,
  fn    = loglik_cauchy,
  data  = sp500_scaled,
  method = "L-BFGS-B",
  lower  = c(-Inf, 1e-6)     # enforce positive scale
)

# MLE via optim (Cauchy for ASHR)
fit_cauchy_ashr <- optim(
  par   = init_cauchy_ashr,
  fn    = loglik_cauchy,
  data  = ashr,
  method = "L-BFGS-B",
  lower  = c(-Inf, 1e-6)
)

# Extract MLEs
mu_cauchy_sp500    <- fit_cauchy_sp500$par[1]
gamma_cauchy_sp500 <- fit_cauchy_sp500$par[2]
loglik_cauchy_sp500 <- -fit_cauchy_sp500$value
n_sp500 <- length(sp500_scaled)

mu_cauchy_ashr    <- fit_cauchy_ashr$par[1]
gamma_cauchy_ashr <- fit_cauchy_ashr$par[2]
loglik_cauchy_ashr <- -fit_cauchy_ashr$value
n_ashr <- length(ashr)

# AIC and BIC (2 parameters: mu, gamma)
aic_cauchy_sp500 <- -2 * loglik_cauchy_sp500 + 2 * 2
bic_cauchy_sp500 <- -2 * loglik_cauchy_sp500 + log(n_sp500) * 2

aic_cauchy_ashr <- -2 * loglik_cauchy_ashr + 2 * 2
bic_cauchy_ashr <- -2 * loglik_cauchy_ashr + log(n_ashr) * 2

# Print results
cat("=== Cauchy fit: SP500 ===\n")
cat("mu       :", mu_cauchy_sp500,    "\n")
cat("gamma    :", gamma_cauchy_sp500, "\n")
cat("loglik   :", loglik_cauchy_sp500, "\n")
cat("AIC      :", aic_cauchy_sp500,   "\n")
cat("BIC      :", bic_cauchy_sp500,   "\n\n")

cat("=== Cauchy fit: ASHR ===\n")
cat("mu       :", mu_cauchy_ashr,    "\n")
cat("gamma    :", gamma_cauchy_ashr, "\n")
cat("loglik   :", loglik_cauchy_ashr, "\n")
cat("AIC      :", aic_cauchy_ashr,   "\n")
cat("BIC      :", bic_cauchy_ashr,   "\n\n")

##slash
# Slash marginal density
s_y <- Vectorize(function(y, mu, sigma, nv) {
  nt <- function(u, y, mu, sigma, nv) {
    dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
  }
  integrate(nt, lower = 0, upper = 1, y = y, mu = mu, sigma = sigma, nv = nv)$value
})
# Slash log-likelihood function
loglik_slash <- function(par, y) {
  mu <- par[1]
  sigma <- par[2]
  nu <- par[3]
  
  if (sigma <= 0 || nu <= 0) return(Inf)  # enforce valid parameters
  
  # Define the marginal slash density
  logf <- sapply(y, function(yi) {
    tryCatch({
      integrand <- function(u) {
        dnorm(yi, mean = mu, sd = sigma / sqrt(u)) * nu * u^(nu - 1)
      }
      val <- integrate(integrand, lower = 1e-4, upper = 1)$value
      log(val)
    }, error = function(e) -Inf)
  })
  
  return(-sum(logf))
}

# Initial parameter guess
init_pars1 <- c(mu = mean(sp500_scaled), sigma = sd(sp500_scaled), nu = 3)
init_pars2 <- c(mu = mean(ashr), sigma = sd(ashr), nu = 4)

# Fit using optim
fit_s1 <- optim(par = init_pars1, fn = loglik_slash, y = sp500_scaled, method = "L-BFGS-B",
             lower = c(-Inf, 1e-4, 1e-4))
fit_s2 <- optim(par = init_pars2, fn = loglik_slash, y = ashr, method = "L-BFGS-B",
                lower = c(-Inf, 1e-4, 1e-4))

# Estimated parameters
params <- fit_s1$par
names(params) <- c("mu", "sigma", "nu")
print(params)

# Compute AIC and BIC
logLik_vals1 <- -fit_s1$value
aics1 <- 2 * length(params) - 2 * logLik_vals1
bics1 <- log(n1) * length(params) - 2 * logLik_vals1
cat("AICs1:", aics1, "\n")
cat("BICs1:", bics1, "\n")

logLik_vals2 <- -fit_s2$value
aics2 <- 2 * length(params) - 2 * logLik_vals2
bics2 <- log(n2) * length(params) - 2 * logLik_vals2
cat("AICs2:", aics2, "\n")
cat("BICs2:", bics2, "\n")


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

fit_svg2 <- fit_svg_mle(sp500_scaled)
fit_svg3 <- fit_svg_mle(ashr)

logL2 <- -fit_svg2$negloglik  # log-likelihood
k <- 3                   # parameters: mu, sigma, nv
n <- length(sp500_scaled)

svgAIC2 <- 2 * k - 2 * logL2
svgBIC2 <- log(n) * k - 2 * logL2
svgAIC2
svgBIC2

logL3 <- -fit_svg3$negloglik  # log-likelihood
k <- 3                   # parameters: mu, sigma, nv
n <- length(ashr)

svgAIC3 <- 2 * k - 2 * logL3
svgBIC3 <- log(n) * k - 2 * logL3
svgAIC3
svgBIC3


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
fit_pvii_2002 <- fit_pvii_mle(sp500_scaled)
fit_pvii_2023 <- fit_pvii_mle(ashr)

print(fit_pvii_2002)
print(fit_pvii_2023)

fit_pvii_2002_BIC <- fit_pvii_2002$AIC-8+log(length(sp500_scaled))*4
fit_pvii_2023_BIC <- fit_pvii_2023$AIC-8+log(length(ashr))*4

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

vg_y <- Vectorize(function(y, mu, sigma, nu) {
  integrand <- function(u) {
    dnorm(y, mean = mu, sd = sigma / sqrt(u)) * igf(u, nu / 2, nu / 2)
  }
  integrate(integrand, lower = 1e-4, upper = Inf)$value
})

library(ggplot2)
library(patchwork)

## Insert your Cauchy parameter estimates here:
mu_cauchy_sp500    <- 0.095   # example values – replace with yours
gamma_cauchy_sp500 <- 0.436

mu_cauchy_ashr     <- -0.086
gamma_cauchy_ashr  <- 1.040


# ----- 2023–2025 SP500 data -----
hist_data_2002 <- data.frame(ppg = sp500_scaled)

p_sp500 <- ggplot(hist_data_2002, aes(x = ppg)) +
  geom_histogram(aes(y = ..density..), bins = 30, fill = "gray90", color = "black") +
  
  # Normal
  stat_function(fun = dnorm,
                args = list(mean = 0.089, sd = 0.809),
                aes(color = "Normal"), size = 1) +
  
  # Student's t
  stat_function(fun = dTF,
                args = list(mu = 0.102, sigma = 0.717, nu = 9.146),
                aes(color = "Student's t"), size = 1) +
  
  # Slash
  stat_function(fun = function(x) s_y(x, mu = 0.100, sigma = 0.639, nv = 2.600),
                aes(color = "Slash"), size = 1) +
  
  # sVG
  stat_function(fun = function(x) vg_vec(x, mu = 0.099, sigma = 0.814, nv = 5.012),
                aes(color = "sVG"), size = 1) +
  
  # PVII
  stat_function(fun = function(x) t_y(x, mu = 0.102, sigma = 1.054, nu = 9.146, delta = 4.236),
                aes(color = "PVII"), size = 1, linetype = "dashed") +
  
  # ===== NEW: Cauchy =====
stat_function(fun = dcauchy,
              args = list(location = mu_cauchy_sp500,
                          scale = gamma_cauchy_sp500),
              aes(color = "Cauchy"), size = 1, linetype = "dotdash") +
  
  labs(title = "Histogram and Fitted Distributions (SP500)",
       x = "Scaled SP500 Daily Return", y = "Density") +
  scale_color_manual(name = "Distribution",
                     values = c("Normal" = "blue",
                                "Student's t" = "red",
                                "Slash" = "green",
                                "sVG" = "purple",
                                "PVII" = "orange",
                                "Cauchy" = "brown")) +
  theme_minimal()


# ----- 2023–2025 ASHR data -----
hist_data_2023 <- data.frame(ppg = ashr)

p_ashr <- ggplot(hist_data_2023, aes(x = ppg)) +
  geom_histogram(aes(y = ..density..), bins = 30, fill = "gray90", color = "black") +
  
  # Normal
  stat_function(fun = dnorm,
                args = list(mean = 0.0003, sd = 1.649),
                aes(color = "Normal"), size = 1) +
  
  # Student's t
  stat_function(fun = dTF,
                args = list(mu = -0.098, sigma = 0.890, nu = 2.692),
                aes(color = "Student's t"), size = 1) +
  
  # Slash
  stat_function(fun = function(x) s_y(x, mu = -0.086, sigma = 0.703, nv = 1.068),
                aes(color = "Slash"), size = 1) +
  
  # sVG
  stat_function(fun = function(x) vg_vec(x, mu = -0.057, sigma = 1.384, nv = 3.894),
                aes(color = "sVG"), size = 1) +
  
  # PVII
  stat_function(fun = function(x) t_y(x, mu = -0.098, sigma = 0.644, nu = 2.692, delta = 5.142),
                aes(color = "PVII"), size = 1, linetype = "dashed") +
  
  # ===== NEW: Cauchy =====
stat_function(fun = dcauchy,
              args = list(location = mu_cauchy_ashr,
                          scale = gamma_cauchy_ashr),
              aes(color = "Cauchy"), size = 1, linetype = "dotdash") +
  
  labs(title = "Histogram and Fitted Distributions (ASHR)",
       x = "Scaled ASHR Daily Return", y = "Density") +
  scale_color_manual(name = "Distribution",
                     values = c("Normal" = "blue",
                                "Student's t" = "red",
                                "Slash" = "green",
                                "sVG" = "purple",
                                "PVII" = "orange",
                                "Cauchy" = "brown")) +
  theme_minimal()


# ----- Combine on same row -----
p_sp500 + p_ashr + plot_layout(nrow = 1)

### === Gain probability P(Z>0) for all fitted distributions ===
estimate_pz_gt_0 <- function(mu1, mu2, sigma1, sigma2,
                             nv1, nv2, delta1, delta2,
                             nsim = 200000) {
  
  # Sample mixing variables U1 ~ Gamma(nu1/2, delta1/2)
  U1 <- rgamma(nsim, shape = nv1/2, rate = delta1/2)
  U2 <- rgamma(nsim, shape = nv2/2, rate = delta2/2)
  
  # Conditional X | U ~ Normal(mu, sigma^2 / U)
  X <- rnorm(nsim, mean = mu1, sd = sigma1 / sqrt(U1))
  Y <- rnorm(nsim, mean = mu2, sd = sigma2 / sqrt(U2))
  
  mean(X > Y)
}

### ---- 1. Normal ----
PZ_normal <- 1 - pnorm(0,
                       mean = 0.089 - 0.0003,
                       sd = sqrt(0.809^2 + 1.649^2))

### ---- 2. Cauchy ----
muZ_cauchy    <- 0.095 - (-0.086)
gammaZ_cauchy <- 0.436 + 1.040
PZ_cauchy <- 1 - pcauchy(0, location = muZ_cauchy, scale = gammaZ_cauchy)

### ---- 3. Student's t ----
PZ_t <- estimate_pz_gt_0(
  mu1 = 0.102, mu2 = -0.098,
  sigma1 = 0.717, sigma2 = 0.890,
  nv1 = 9.146, nv2 = 2.692,
  delta1 = 9.146, delta2 = 2.692  # t special case: delta = nu
)

### ---- 4. Slash ----
rslash <- function(n, mu, sigma, nu) {
  # U ~ Beta(nu/2, 1)
  U <- rbeta(n, shape1 = nu/2, shape2 = 1)
  # Slash = Normal(mu, sigma^2 / U)
  rnorm(n, mean = mu, sd = sigma / sqrt(U))
}
MC <- 2e5
X_slash <- rslash(MC, mu = 0.100, sigma = 0.639, nu = 2.600)
Y_slash <- rslash(MC, mu = -0.086, sigma = 0.703, nu = 1.068)
PZ_slash <- mean(X_slash - Y_slash > 0)

### ---- 5. sVG ----
rsvg <- function(n, mu, sigma, nu) {
  # W ~ Gamma(nu/2, nu/2)
  W <- rgamma(n, shape = nu/2, rate = nu/2)
  
  # X | W ~ Normal(mu, sigma^2 * W)
  rnorm(n, mean = mu, sd = sigma * sqrt(W))
}

X_svg <- rsvg(MC, mu = 0.099, sigma = 0.814, nu = 5.012)
Y_svg <- rsvg(MC, mu = -0.057, sigma = 1.384, nu = 3.894)
PZ_svg <- mean(X_svg - Y_svg > 0)

### ---- 6. PVII ----
PZ_pvii <- estimate_pz_gt_0(
  mu1 = 0.102, mu2 = -0.098,
  sigma1 = 1.054, sigma2 = 0.644,
  nv1 = 9.146, nv2 = 2.692,
  delta1 = 4.236, delta2 = 5.142
)

### ---- Output ----
cat("P(Z>0) Normal:      ", PZ_normal, "\n")
cat("P(Z>0) Cauchy:      ", PZ_cauchy, "\n")
cat("P(Z>0) Student t:   ", PZ_t, "\n")
cat("P(Z>0) Slash:       ", PZ_slash, "\n")
cat("P(Z>0) sVG:         ", PZ_svg, "\n")
cat("P(Z>0) PVII:        ", PZ_pvii, "\n")





library(ggplot2)
library(dplyr)

### -------------------------------------------------------
### 1. Input your two return vectors X and Y
### -------------------------------------------------------
X <- sp500_scaled   # SP500
Y <- ashr           # ASHR

### -------------------------------------------------------
### 2. Compute Z = X - Y
### -------------------------------------------------------
Z <- X - Y

### -------------------------------------------------------
### 3. Create histogram bins for Z
### -------------------------------------------------------
bin_width <- 0.25

Z_bins <- cut(
  Z,
  breaks = seq(floor(min(Z)), ceiling(max(Z)), by = bin_width),
  include.lowest = TRUE
)

df <- data.frame(bin = Z_bins, Z = Z) %>%
  group_by(bin) %>%
  summarise(prob = n() / length(Z))

### -------------------------------------------------------
### 4. Assign Outcome category
### -------------------------------------------------------
df$Outcome <- ifelse(
  grepl("-", as.character(df$bin)) & !grepl("0,", as.character(df$bin)),
  "ASHR better",
  ifelse(grepl("0,", as.character(df$bin)),
         "Equal",
         "SP500 better")
)

### -------------------------------------------------------
### 5. Plot with SMALLER probability labels + smaller x-axis labels
### -------------------------------------------------------
gp_plot <- ggplot(df, aes(x = bin, y = prob, fill = Outcome)) +
  geom_col(color = "black", width = 0.55) +        # slim bars
  geom_text(
    aes(label = sprintf("%.3f", prob),
    y = prob + max(prob)*0.15),
    vjust = 0.4,
    hjust = 0.8,
    size = 2,             # << smaller probability labels
    angle = 90
  ) +
  scale_fill_manual(
    name = "Outcome",
    values = c(
      "ASHR better" = "firebrick4",
      "Equal"       = "gray40",
      "SP500 better" = "steelblue"
    )
  ) +
  labs(
    title = "G-P Diagram: SP500 vs ASHR (2023–2025)",
    x = "Z = X − Y",
    y = "Probability"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, size = 8),  # smaller x labels
    axis.text.y = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

gp_plot

