# Inverse Gamma density
igf <- function(x, a, b) {
  b^a * x^(-(a + 1)) * exp(-b / x) / gamma(a)
}

# Marginal sVG density
vg_y <- function(y, mu, sigma, nv) {
  integrand <- function(u) {
    dnorm(y, mean = mu, sd = sigma / sqrt(u)) * igf(u, nv / 2, nv / 2)
  }
  tryCatch(
    integrate(integrand, lower = 1e-4, upper = 50)$value,
    error = function(e) NA
  )
}

# EM algorithm for symmetric Variance Gamma (sVG)
em_algorithm_svg <- function(y, tol = 1e-6, max_iter = 1000) {
  mu <- mean(y)
  sigma <- sd(y)
  nv <- 4  # initial nu
  
  loglik <- function(mu, sigma, nv) {
    sum(log(sapply(y, function(yi) vg_y(yi, mu, sigma, nv)) + 1e-8))
  }
  
  loglik_old <- loglik(mu, sigma, nv)
  diff <- tol + 1
  iter <- 0
  
  while (diff > tol && iter < max_iter) {
    iter <- iter + 1
    
    # E-step: compute E[1/U | y], E[log(U) | y], and E[U | y]
    E_invU <- numeric(length(y))
    E_logU <- numeric(length(y))
    E_U <- numeric(length(y))
    
    for (i in seq_along(y)) {
      yi <- y[i]
      norm_const <- vg_y(yi, mu, sigma, nv)
      
      if (is.na(norm_const) || norm_const < 1e-12) {
        E_invU[i] <- NA
        E_logU[i] <- NA
        E_U[i] <- NA
        next
      }
      
      integrand1 <- function(u) {
        dnorm(yi, mu, sigma / sqrt(u)) * igf(u, nv / 2, nv / 2) / u
      }
      
      integrand2 <- function(u) {
        dnorm(yi, mu, sigma / sqrt(u)) * igf(u, nv / 2, nv / 2) * log(u)
      }
      
      integrand3 <- function(u) {
        dnorm(yi, mu, sigma / sqrt(u)) * igf(u, nv / 2, nv / 2) * u
      }
      
      E_invU[i] <- tryCatch(
        integrate(integrand1, lower = 1e-4, upper = 50)$value / norm_const,
        error = function(e) NA
      )
      
      E_logU[i] <- tryCatch(
        integrate(integrand2, lower = 1e-4, upper = 50)$value / norm_const,
        error = function(e) NA
      )
      
      E_U[i] <- tryCatch(
        integrate(integrand3, lower = 1e-4, upper = 50)$value / norm_const,
        error = function(e) NA
      )
    }
    
    # Drop NA if any
    valid <- complete.cases(E_invU, E_logU, E_U)
    y <- y[valid]
    E_invU <- E_invU[valid]
    E_logU <- E_logU[valid]
    E_U <- E_U[valid]
    
    # M-step
    mu_new <- sum(y * E_invU) / sum(E_invU)
    sigma_new <- sqrt(sum((y - mu_new)^2 * E_invU) / length(y))
    
    # Improved nv update using numerical moment matching
    a_new <- function(nv) mean(E_U) - nv / (nv - 2)
    nv_new <- optimize(function(nv) a_new(nv)^2, lower = 2.1, upper = 100)$minimum
    
    # Check convergence
    loglik_new <- loglik(mu_new, sigma_new, nv_new)
    diff <- abs(loglik_new - loglik_old)
    loglik_old <- loglik_new
    
    mu <- mu_new
    sigma <- sigma_new
    nv <- nv_new
  }
  
  return(list(mu = mu, sigma = sigma, nv = nv, iterations = iter))
}

# Sample generation from sVG model
generate_svg_samples <- function(n, mu, sigma, nv) {
  u <- 1 / rgamma(n, shape = nv / 2, rate = nv / 2)  # inverse gamma samples
  y <- rnorm(n, mean = mu, sd = sigma / sqrt(u))
  return(y)
}

# Example usage
y_sample <- generate_svg_samples(100, mu = 0, sigma = 1, nv = 3)
result_svg <- em_algorithm_svg(y_sample)
print(result_svg)

# Plot
# Histogram
hist(y_sample, probability = TRUE, breaks = 15, col = "lightgray",
     main = "sVG Fit", xlab = "y", border = "white")

# Create x sequence
x_vals <- seq(min(y_sample), max(y_sample), length.out = 300)

# Compute densities
fitted_vals <- sapply(x_vals, function(x) vg_y(x, mu = result_svg$mu, sigma = result_svg$sigma, nv = result_svg$nv))
true_vals   <- sapply(x_vals, function(x) vg_y(x, mu = 0, sigma = 1, nv = 3))

# Add fitted and true density curves
lines(x_vals, fitted_vals, col = "blue", lwd = 2)
lines(x_vals, true_vals, col = "red", lwd = 2, lty = 2)

# Legend
legend("topright", legend = c("Fitted sVG", "True sVG"),
       col = c("blue", "red"), lwd = 2, lty = c(1, 2), bty = "n")



# Z density from two independent VG
f3_z <- function(z,mu1, mu2, sigma1, sigma2, nv1, nv2,a,b){
  inte <- function(z,mu1, mu2, sigma1, sigma2, nv1, nv2,a,b,u1,u2){
    dnorm(z,mu1+a*mu2+b,sqrt(sigma1^2/u1+a^2*sigma2^2/u2))*igf(u1,nv1/2,nv1/2)*igf(u2,nv2/2,nv2/2)
  }
  int1 <- function(z,mu1, mu2, sigma1, sigma2, nv1, nv2,a,b,u1){
    val1 <- integrate(Vectorize(inte),lower = 0,upper = Inf, z=z,mu1=mu1,mu2=mu2,sigma1=sigma1,sigma2=sigma2,nv1=nv1,nv2=nv2,a=a,b=b,u1=u1)
    return(val1$value)}
  val2 <- integrate(Vectorize(int1),lower = 0,upper = Inf, z=z,mu1=mu1,mu2=mu2,sigma1=sigma1,sigma2=sigma2,nv1=nv1,nv2=nv2,a=a,b=b)
  return(val2$value)
}

f3_z(1,0,0,1,1,3,3,1,0)

estimate_pz_gt_0_vg <- function(mu1, mu2, sigma1, sigma2, nv1, nv2, a = -1, b = 0) {
  num <- integrate(Vectorize(function(z) f3_z(z, mu1, mu2, sigma1, sigma2, nv1, nv2, a, b)), 0, Inf)$value
  denom <- integrate(Vectorize(function(z) f3_z(z, mu1, mu2, sigma1, sigma2, nv1, nv2, a, b)), -Inf, Inf)$value
  return(num / denom)
}

# W density for bivariate VG
vg_W <- function(w, xi1, xi2, rho, nv, a, b) {
  integrand <- function(u) {
    dnorm(w, xi1 + a * xi2 + b, sqrt((1 + 2 * a * rho + a^2) / u)) * igf(u, nv / 2, nv / 2)
  }
  integrate(Vectorize(integrand), 0, Inf)$value
}

estimate_pw_gt_0_vg <- function(xi1, xi2, rho, nv, a = -1, b = 0) {
  integrate(function(w) vg_W(w, xi1, xi2, rho, nv, a, b), 0, Inf)$value
}




# Simulate W from bivariate VG
simulate_W_vg <- function(n, xi, Sigma, nu, a, b) {
  u_vals <- 1 / rgamma(n, shape = nu / 2, rate = nu / 2)
  library(MASS)
  Y <- t(sapply(u_vals, function(u) mvrnorm(1, mu = xi, Sigma = Sigma / u)))
  W <- Y[, 1] + a * Y[, 2] + b
  return(W)
}


library(extraDistr)

# Assume previous definitions for:
# - simulate_vg()
# - em_algorithm_vg()
# - estimate_pz_gt_0_vg()
# - estimate_pw_gt_0_vg()

# Parameters
set.seed(1)
n_vec <- c(50, 100, 500, 1000)
q <- 1000
true_params <- list(mu1 = 2, mu2 = 1, sigma1 = 1, sigma2 = 1, nv1 = 3, nv2 = 5)
xi <- c(2, 1)
rho <- 0.85
a <- -1
b <- 0
rho_star <- 1 + 2 * a * rho + a^2
xi_star <- xi[1] + a * xi[2] + b

# True values
true_pz <- estimate_pz_gt_0_vg(mu1 = true_params$mu1, mu2 = true_params$mu2,
                               sigma1 = true_params$sigma1, sigma2 = true_params$sigma2,
                               nv1 = true_params$nv1, nv2 = true_params$nv2)

true_pw <- integrate(Vectorize(function(w) {
  vg_W(w, xi1 = xi[1], xi2 = xi[2], rho = rho, nv = true_params$nv1, a = a, b = b)
}), lower = 0, upper = Inf)$value

# Storage
pz_result <- data.frame()
pw_result <- data.frame()

for (n in n_vec) {
  cat("Running simulations for n =", n, "\n")
  
  pz_estimates <- numeric(q)
  pw_estimates <- numeric(q)
  
  for (i in 1:q) {
    ## Z: Independent case
    y1 <- simulate_vg(n, true_params$mu1, true_params$sigma1, true_params$nv1)
    y2 <- simulate_vg(n, true_params$mu2, true_params$sigma2, true_params$nv2)
    
    fit1 <- em_algorithm_vg(y1, list(mu = 0, sigma = 1, nv = 4))
    fit2 <- em_algorithm_vg(y2, list(mu = 0, sigma = 1, nv = 4))
    
    pz_estimates[i] <- estimate_pz_gt_0_vg(
      mu1 = fit1$mu, mu2 = fit2$mu,
      sigma1 = fit1$sigma, sigma2 = fit2$sigma,
      nv1 = fit1$nv, nv2 = fit2$nv
    )
    
    ## W: Bivariate case
    u <- extraDistr::rinvchisq(n, v=true_params$nv1) * true_params$nv1
    Y <- matrix(NA, n, 2)
    Sigma <- matrix(c(1, rho, rho, 1), 2)
    for (j in 1:n) {
      Y[j, ] <- MASS::mvrnorm(1, mu = xi, Sigma = Sigma / u[j])
    }
    w <- Y[, 1] + a * Y[, 2] + b
    
    fit_w <- em_algorithm_vg(w, list(mu = 0, sigma = 1, nv = 4))
    pw_estimates[i] <- integrate(Vectorize(function(w) {
      vg_y(w, fit_w$mu, fit_w$sigma, fit_w$nv)
    }), lower = 0, upper = Inf)$value
  }
  
  # P(Z > 0) summary
  pz_result <- rbind(pz_result, data.frame(
    n = n,
    True = true_pz,
    Mean = mean(pz_estimates),
    SD = sd(pz_estimates),
    MAE = mean(abs(pz_estimates - true_pz))
  ))
  
  # P(W > 0) summary
  pw_result <- rbind(pw_result, data.frame(
    n = n,
    True = true_pw,
    Mean = mean(pw_estimates),
    SD = sd(pw_estimates),
    MAE = mean(abs(pw_estimates - true_pw))
  ))
}

# Display Results
print("P(Z > 0) results:")
print(pz_result)
print("P(W > 0) results:")
print(pw_result)
