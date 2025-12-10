# Slash marginal density
s_y <- Vectorize(function(y, mu, sigma, nv) {
  nt <- function(u, y, mu, sigma, nv) {
    dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
  }
  integrate(nt, lower = 0, upper = 1, y = y, mu = mu, sigma = sigma, nv = nv)$value
})

# E[u | y]
E_u_given_y_slash <- Vectorize(function(y, mu, sigma, nv) {
  numer <- integrate(function(u) {
    u * dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
  }, lower = 0, upper = 1)$value
  
  denom <- integrate(function(u) {
    dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
  }, lower = 0, upper = 1)$value
  
  return(numer / denom)
})

# E[log u | y]
E_logu_given_y_slash <- Vectorize(function(y, mu, sigma, nv) {
  numer <- integrate(function(u) {
    log(u) * dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
  }, lower = 0, upper = 1)$value
  
  denom <- integrate(function(u) {
    dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
  }, lower = 0, upper = 1)$value
  
  return(numer / denom)
})

# Newton-Raphson update for nv
update_nu_slash <- function(nu_init, E_logu, max_iter = 100, tol = 1e-6, verbose = FALSE) {
  nu <- nu_init
  n <- length(E_logu)
  sum_Elogu <- sum(E_logu)
  
  for (i in 1:max_iter) {
    if (!is.finite(nu) || nu <= 0) {
      warning(sprintf("Invalid nu value (%f) detected at iteration %d. Aborting update.", nu, i))
      break
    }
    
    # Compute Q1 and Q2 safely
    Q1 <- tryCatch({
      -n * digamma(nu) + sum_Elogu
    }, error = function(e) NA)
    
    Q2 <- tryCatch({
      -n * trigamma(nu)
    }, error = function(e) NA)
    
    # Check if Q1 or Q2 failed
    if (!is.finite(Q1) || !is.finite(Q2) || Q2 == 0) {
      warning(sprintf("Non-finite Q1 or Q2 encountered at iteration %d. Stopping update.", i))
      break
    }
    
    # Newton-Raphson update step
    nu_new <- nu - Q1 / Q2
    
    # Avoid non-positive values
    if (!is.finite(nu_new) || nu_new <= 0) {
      warning(sprintf("nu_new became invalid (%f) at iteration %d. Resetting to minimum value.", nu_new, i))
      nu_new <- max(nu, 1e-3)
    }
    
    if (verbose) {
      cat(sprintf("Iter %d: nu = %.6f, Q1 = %.6f, Q2 = %.6f, nu_new = %.6f\n", i, nu, Q1, Q2, nu_new))
    }
    
    # Convergence check
    if (abs(nu_new - nu) < tol) break
    
    nu <- nu_new
  }
  
  return(nu)
}

# EM algorithm for Slash distribution
em_slash <- function(y, init_params, max_iter = 100, tol = 1e-6) {
  mu <- init_params$mu
  sigma2 <- init_params$sigma^2
  nv <- init_params$nv
  
  for (iter in 1:max_iter) {
    sigma <- sqrt(sigma2)
    
    E_u <- E_u_given_y_slash(y, mu, sigma, nv)
    E_logu <- E_logu_given_y_slash(y, mu, sigma, nv)
    
    mu_new <- sum(y * E_u) / sum(E_u)
    sigma2_new <- sum((y - mu_new)^2 * E_u) / length(y)
    nv_new <- update_nv_slash(nv, E_logu)
    
    if (all(abs(c(mu_new - mu, sigma2_new - sigma2, nv_new - nv)) < tol)) break
    
    mu <- mu_new
    sigma2 <- sigma2_new
    nv <- nv_new
  }
  
  return(list(mu = mu, sigma = sqrt(sigma2), nv = nv))
}

# Example usage
set.seed(123)
# Simulate from slash: U ~ Beta(nv, 1), Y ~ N(mu, sigma^2 / U)
simulate_slash <- function(n, mu, sigma, nv) {
  u <- rbeta(n, nv, 1)
  y <- rnorm(n, mu, sigma / sqrt(u))
  return(y)
}

y_slash <- simulate_slash(100, mu = 2, sigma = 1, nv = 3)

# Fit model
init_params <- list(mu = 1, sigma = 1, nv = 2)
fit <- em_slash(y_slash, init_params)
print(fit)

mu_hat <- fit$mu
sigma_hat <- fit$sigma
nv_hat <- fit$nv

z_seq <- seq(min(y_slash) - 1, max(y_slash) + 1, length.out = 300)
true_density <- s_y(z_seq, mu = 2, sigma = 1, nv = 3)
fitted_density <- s_y(z_seq, mu_hat, sigma_hat, nv_hat)
hist(y_slash, breaks = 20, probability = TRUE, col = "lightgray",
     main = "Slash Distribution: True vs Fitted",
     xlab = "y", ylim = c(0, max(true_density, fitted_density) * 1.1))

lines(z_seq, true_density, col = "black", lwd = 2, lty = 2)
lines(z_seq, fitted_density, col = "blue", lwd = 2)
legend("topright",
       legend = c("True Density", "Fitted Density"),
       col = c("black", "blue"),
       lwd = 2,
       lty = c(2, 1))

########## Simulation for Slash Distribution ##########

# Define slash Z density
f2_z <- function(z, mu1, mu2, sigma1, sigma2, nv1, nv2, a, b) {
  inte <- function(z, mu1, mu2, sigma1, sigma2, nv1, nv2, a, b, u1, u2) {
    dnorm(z, mu1 + a * mu2 + b, sqrt(sigma1^2 / u1 + a^2 * sigma2^2 / u2)) *
      dbeta(u1, nv1, 1) * dbeta(u2, nv2, 1)
  }
  int1 <- function(z, mu1, mu2, sigma1, sigma2, nv1, nv2, a, b, u1) {
    integrate(Vectorize(inte), lower = 0, upper = 1, z = z, mu1 = mu1, mu2 = mu2,
              sigma1 = sigma1, sigma2 = sigma2, nv1 = nv1, nv2 = nv2,
              a = a, b = b, u1 = u1)$value
  }
  integrate(Vectorize(int1), lower = 0, upper = 1, z = z, mu1 = mu1, mu2 = mu2,
            sigma1 = sigma1, sigma2 = sigma2, nv1 = nv1, nv2 = nv2,
            a = a, b = b)$value
}

# Estimate P(Z > 0) from fitted parameters
estimate_pz_gt_0_slash <- function(mu1, mu2, sigma1, sigma2, nv1, nv2, a = -1, b = 0) {
  num <- integrate(Vectorize(f2_z), lower = 0, upper = Inf, mu1 = mu1, mu2 = mu2,
                   sigma1 = sigma1, sigma2 = sigma2, nv1 = nv1, nv2 = nv2,
                   a = a, b = b)$value
  denom <- integrate(Vectorize(f2_z), lower = -Inf, upper = Inf, mu1 = mu1, mu2 = mu2,
                     sigma1 = sigma1, sigma2 = sigma2, nv1 = nv1, nv2 = nv2,
                     a = a, b = b)$value
  return(num / denom)
}

# Simulate from slash distribution
simulate_slash <- function(n, mu, sigma, nu) {
  u <- rbeta(n, nu, 1)
  y <- rnorm(n, mu, sigma / sqrt(u))
  return(y)
}

# EM algorithm for slash model
em_algorithm_slash <- function(y, init_params, max_iter = 100, tol = 1e-6, verbose = FALSE) {
  # Vectorized helper functions
  s_y <- Vectorize(function(y, mu, sigma, nv) {
    nt <- function(u) {
      dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
    }
    integrate(nt, lower = 0, upper = 1)$value
  })
  
  E_u_given_y_slash <- Vectorize(function(y, mu, sigma, nv) {
    num <- integrate(function(u) {
      u * dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
    }, lower = 0, upper = 1)$value
    
    denom <- integrate(function(u) {
      dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
    }, lower = 0, upper = 1)$value
    
    return(num / denom)
  })
  
  E_logu_given_y_slash <- Vectorize(function(y, mu, sigma, nv) {
    num <- integrate(function(u) {
      log(u) * dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
    }, lower = 0, upper = 1)$value
    
    denom <- integrate(function(u) {
      dnorm(y, mu, sigma / sqrt(u)) * dbeta(u, nv, 1)
    }, lower = 0, upper = 1)$value
    
    return(num / denom)
  })
  
  update_nu_slash <- function(nu_init, E_logu, max_iter = 100, tol = 1e-6) {
    nu <- nu_init
    n <- length(E_logu)
    sum_Elogu <- sum(E_logu)
    
    for (i in 1:max_iter) {
      if (!is.finite(nu) || nu <= 0) {
        warning(sprintf("Invalid nu value (%f) at iteration %d", nu, i))
        break
      }
      
      Q1 <- tryCatch({ -n * digamma(nu) + sum_Elogu }, error = function(e) NA)
      Q2 <- tryCatch({ -n * trigamma(nu) }, error = function(e) NA)
      
      if (!is.finite(Q1) || !is.finite(Q2) || Q2 == 0) {
        warning(sprintf("Non-finite Q1 or Q2 at iteration %d", i))
        break
      }
      
      nu_new <- nu - Q1 / Q2
      
      if (!is.finite(nu_new) || nu_new <= 0) {
        warning(sprintf("nu_new = %f became invalid at iteration %d", nu_new, i))
        nu_new <- max(nu, 1e-3)
      }
      
      if (abs(nu_new - nu) < tol) break
      
      nu <- nu_new
    }
    
    return(nu)
  }
  
  # Initialize parameters
  mu <- init_params$mu
  sigma2 <- init_params$sigma^2
  nv <- init_params$nv
  
  for (iter in 1:max_iter) {
    sigma <- sqrt(sigma2)
    
    # E-step
    E_u <- E_u_given_y_slash(y, mu, sigma, nv)
    E_logu <- E_logu_given_y_slash(y, mu, sigma, nv)
    
    # M-step
    mu_new <- sum(y * E_u) / sum(E_u)
    sigma2_new <- sum((y - mu_new)^2 * E_u) / length(y)
    nv_new <- update_nu_slash(nv, E_logu)
    
    # Verbose print
    if (verbose) {
      cat(sprintf("Iter %d: mu = %.6f, sigma2 = %.6f, nv = %.6f\n", iter, mu_new, sigma2_new, nv_new))
    }
    
    # Convergence check
    if (all(abs(c(mu_new - mu, sigma2_new - sigma2, nv_new - nv)) < tol)) break
    
    mu <- mu_new
    sigma2 <- sigma2_new
    nv <- nv_new
  }
  
  return(list(mu = mu, sigma = sqrt(sigma2), nv = nv))
}

# Run 10 simulations
q <- 10
n <- 100
pz_hat_vec <- numeric(q)

truth <- list(
  mu1 = 2, sigma1 = 1, nv1 = 3,
  mu2 = 1, sigma2 = 1, nv2 = 5
)

for (i in 1:q) {
  cat(sprintf("Simulation %d\n", i))
  
  y1 <- simulate_slash(n, truth$mu1, truth$sigma1, truth$nv1)
  y2 <- simulate_slash(n, truth$mu2, truth$sigma2, truth$nv2)
  
  fit1 <- em_algorithm_slash(y1, list(mu = 0, sigma = 1, nv = 3))
  fit2 <- em_algorithm_slash(y2, list(mu = 0, sigma = 1, nv = 4))
  
  pz_hat_vec[i] <- estimate_pz_gt_0_slash(
    mu1 = fit1$mu, mu2 = fit2$mu,
    sigma1 = fit1$sigma, sigma2 = fit2$sigma,
    nv1 = fit1$nv, nv2 = fit2$nv
  )
}

pz_true <- estimate_pz_gt_0_slash(
  mu1 = truth$mu1, mu2 = truth$mu2,
  sigma1 = truth$sigma1, sigma2 = truth$sigma2,
  nv1 = truth$nv1, nv2 = truth$nv2
)

nonzero_pz <- pz_hat_vec[pz_hat_vec > 1e-10]
if (length(nonzero_pz) > 0) {
  mean_pz <- mean(nonzero_pz)
  sd_pz <- sd(nonzero_pz)
  mae_pz <- mean(abs(nonzero_pz - pz_true))
  
  cat(sprintf("True P(Z > 0):        %.6f\n", pz_true))
  cat(sprintf("Mean Estimate:        %.6f\n", mean_pz))
  cat(sprintf("Standard Deviation:   %.6f\n", sd_pz))
  cat(sprintf("Mean Absolute Error:  %.6f\n", mae_pz))
} else {
  cat("All P(Z > 0) estimates were too small to evaluate.\n")
}

#### matched
library(MASS)

# True parameters
xi <- c(2, 1)
rho <- 0.85
Sigma <- matrix(c(1, rho, rho, 1), nrow = 2)
nu <- 5
a <- -1
b <- 0
xi_star <- xi[1] + a * xi[2] + b
rho_star <- 1 + 2 * a * rho + a^2

# Compute true P(W > 0)
true_pw <- integrate(function(z) {
  s_y(z, xi_star, sqrt(rho_star), nu)
}, lower = 0, upper = Inf)$value

# Simulation settings
sample_sizes <- c(50, 100, 500, 1000)
q <- 100
results <- matrix(NA, nrow = length(sample_sizes), ncol = 4)

# Simulation loop
for (j in 1:length(sample_sizes)) {
  n <- sample_sizes[j]
  p_hat <- numeric(q)
  
  for (i in 1:q) {
    u_vals <- rbeta(n, shape1 = nu, shape2 = 1)
    Y <- matrix(NA, nrow = n, ncol = 2)
    for (k in 1:n) {
      cov_matrix <- Sigma / u_vals[k]
      Y[k, ] <- mvrnorm(1, mu = xi, Sigma = cov_matrix)
    }
    W <- Y[, 1] + a * Y[, 2] + b
    fit <- em_algorithm_slash(W, list(mu = mean(W), sigma = sd(W), nv = 4))
    p_hat[i] <- integrate(function(w) s_y(w, fit$mu, fit$sigma, fit$nv),
                          lower = 0, upper = Inf)$value
  }
  
  nonzero <- p_hat[p_hat > 1e-10]
  results[j, 1] <- true_pw
  results[j, 2] <- mean(nonzero)
  results[j, 3] <- sd(nonzero)
  results[j, 4] <- mean(abs(nonzero - true_pw))
}

colnames(results) <- c("True", "Mean", "SD", "MAE")
rownames(results) <- sample_sizes
print(round(results, 6))





