## ============================================================
## Simulation: Estimating P(X > Y) across symmetric SMN families
## Methods:
##   (1) Nonparametric A12 (Vargha-Delaney)
##   (2) "Ordinal regression" concordance via ranks (Hmisc::rcorr.cens)
##   (3) Parametric SMN (PVII) – user-supplied EM fitter (placeholder provided)
## Distributions: Normal, Student's t3, Slash, Pearson Type VII (PVII)
## ============================================================

## ---- Packages ----
need_pkg <- function(p) { if (!requireNamespace(p, quietly = TRUE)) install.packages(p) }
need_pkg("Hmisc")     # for rcorr.cens (concordance/AUC)
need_pkg("MASS")      # for fitdistr (Normal), rt
need_pkg("stats")     # base
need_pkg("utils")

library(Hmisc)
library(MASS)

set.seed(123)

## ---- Helpers: Probability of superiority (truth) ----
## Compute true P(X>Y) by high-precision Monte Carlo (large N)
true_p_xy_mc <- function(rX, rY, B = 2e5) {
  X <- rX(B)
  Y <- rY(B)
  mean(X > Y)
}

## ---- Nonparametric A12 estimator ----
est_a12 <- function(X, Y) {
  m <- length(X); n <- length(Y)
  # unbiased A12 (handles ties)
  # A12 = #(Xi>Yj)/(mn) + 0.5*#(Xi=Yj)/(mn)
  comp <- outer(X, Y, FUN = "-")
  (sum(comp > 0) + 0.5 * sum(comp == 0)) / (m * n)
}

## ---- "Ordinal regression" concordance proxy ----
## We treat the pooled outcome as continuous, predictor = group label.
## rcorr.cens gives concordance C = P(predicted order matches outcome order),
## which for two groups acts like AUC / P(X>Y) on probability scale.
## (This is a practical semiparametric proxy often used with PO models.)
est_ordinal_concordance <- function(X, Y) {
  z <- c(X, Y)
  grp <- c(rep(1, length(X)), rep(0, length(Y)))   # 1 = X-group, 0 = Y-group
  # We want probability a value from group 1 exceeds a value from group 0.
  # rcorr.cens expects "outcome" then "score"; we pass z as outcome, grp as score.
  # It returns C (Harrell's C). For continuous z, C ~ P( (z_i > z_j) when grp_i > grp_j ), aligning with P(X>Y).
  out <- rcorr.cens(z, grp)  # Hmisc
  as.numeric(out["C Index"])
}

## ---- SMN/Parametric estimator ----
## User-supplied PVII EM fitter expected to return a list with draw and/or parameters.
## Placeholder: if no EM provided, we do a simple "best-of" normal vs t3 fit,
## then estimate P(X>Y) by parametric bootstrap under the chosen model.

## Samplers for distributions
r_norm  <- function(n, mu=0, sd=1) rnorm(n, mu, sd)
r_t3    <- function(n, mu=0, s=1) mu + s * rt(n, df = 3)
r_slash <- function(n, mu=0, s=1) {
  # Slash: Z = N(0,1) / U, U ~ Uniform(0,1), then scale/shift
  U <- runif(n, min = .0001, max = 1)    # avoid division by 0
  mu + s * (rnorm(n) / U)
}
## PVII sampler via Gamma mixing: U ~ Gamma(nu/2, delta/2), X|U ~ N(mu, sigma^2 * U)
r_pvii <- function(n, mu=0, sigma=1, nu=5, delta=3) {
  U <- rgamma(n, shape = nu/2, rate = delta/2)  # mean = nu/delta
  rnorm(n, mean = mu, sd = sigma * sqrt(U))
}

## PARAM-BOOT estimate of P(X>Y) under a fitted model
parametric_pxy <- function(fitX, fitY, B = 1e5) {
  # fitX, fitY should be functions that generate from fitted marginals
  Xs <- fitX(B)
  Ys <- fitY(B)
  mean(Xs > Ys)
}

## ---- Placeholder for your PVII EM fitter ----
## Replace this with your Section 4.1 EM routine.
## Expected to return a function rfit(n) that draws from the fitted PVII marginal.
fit_pvii_em <- function(x) {
  # PLACEHOLDER: crude moment-ish matching for demonstration (NOT for publication).
  # You will replace this with your actual EM fitter and return a sampler.
  mu_hat <- mean(x); sd_hat <- sd(x)
  # Use a mild heavy tail default if kurtosis suggests so; else approximate normal.
  k <- mean(((x - mu_hat)/sd_hat)^4)  # sample kurtosis (not excess)
  if (is.na(k)) k <- 3
  if (k > 5) {
    nu_hat <- 5; delta_hat <- 3
  } else {
    nu_hat <- 20; delta_hat <- 10
  }
  rfit <- function(n) r_pvii(n, mu = mu_hat, sigma = sd_hat, nu = nu_hat, delta = delta_hat)
  list(rfit = rfit, mu = mu_hat, sigma = sd_hat, nu = nu_hat, delta = delta_hat)
}

## ---- SMN estimator wrapper ----
## Strategy:
##  - Try user PVII EM (replace placeholder with your fitter)
##  - If you prefer, keep an option to force Normal or t3 for sanity checks
est_smn <- function(X, Y, use = c("PVII")) {
  use <- match.arg(use)
  if (use == "PVII") {
    fitX <- fit_pvii_em(X)  # TODO: replace with YOUR EM fitter
    fitY <- fit_pvii_em(Y)
    return(parametric_pxy(fitX$rfit, fitY$rfit, B = 5e4))
  }
}

## ---- Simulation drivers for each distribution ----
## Each returns a list with: rX, rY, description, truth
make_scenario <- function(name, shift = 0) {
  # shift moves X relative to Y to get non-trivial P(X>Y)
  if (name == "Normal") {
    rX <- function(n) r_norm(n, mu = shift, sd = 1)
    rY <- function(n) r_norm(n, mu = 0, sd = 1)
  } else if (name == "t3") {
    rX <- function(n) r_t3(n, mu = shift, s = 1)
    rY <- function(n) r_t3(n, mu = 0, s = 1)
  } else if (name == "Slash") {
    rX <- function(n) r_slash(n, mu = shift, s = 1)
    rY <- function(n) r_slash(n, mu = 0, s = 1)
  } else if (name == "PVII") {
    # A representative PVII with moderately heavy tails
    rX <- function(n) r_pvii(n, mu = shift, sigma = 1, nu = 5, delta = 3)
    rY <- function(n) r_pvii(n, mu = 0,     sigma = 1, nu = 5, delta = 3)
  } else {
    stop("Unknown scenario name.")
  }
  truth <- true_p_xy_mc(rX, rY, B = 2e5)
  list(name = name, rX = rX, rY = rY, truth = truth)
}

## ---- One-replication runner ----
one_rep <- function(rX, rY, n, truth) {
  X <- rX(n); Y <- rY(n)
  
  a12 <- est_a12(X, Y)
  ord <- tryCatch(est_ordinal_concordance(X, Y), error = function(e) NA_real_)
  smn <- tryCatch(est_smn(X, Y, use = "PVII"), error = function(e) NA_real_)
  
  c(
    A12_bias  = a12 - truth,
    A12_rmse  = (a12 - truth)^2,
    ORD_bias  = ord - truth,
    ORD_rmse  = (ord - truth)^2,
    SMN_bias  = smn - truth,
    SMN_rmse  = (smn - truth)^2
  )
}

## ---- Replicate with coverage estimation ----
## For coverage, we do simple bootstrap CIs per method (can be swapped for your analytical CIs)
boot_ci <- function(est_fun, X, Y, B = 500, alpha = 0.05) {
  ests <- numeric(B)
  m <- length(X); n <- length(Y)
  for (b in 1:B) {
    Xb <- sample(X, m, replace = TRUE)
    Yb <- sample(Y, n, replace = TRUE)
    ests[b] <- est_fun(Xb, Yb)
  }
  q <- quantile(ests, probs = c(alpha/2, 1 - alpha/2), na.rm = TRUE)
  c(lwr = q[1], upr = q[2])
}

one_rep_with_cov <- function(rX, rY, n, truth, bootB = 400) {
  X <- rX(n); Y <- rY(n)
  
  a12_est <- est_a12(X, Y)
  ord_est <- tryCatch(est_ordinal_concordance(X, Y), error = function(e) NA_real_)
  smn_est <- tryCatch(est_smn(X, Y, use = "PVII"), error = function(e) NA_real_)
  
  a12_ci <- boot_ci(est_a12, X, Y, B = bootB)
  ord_ci <- tryCatch(boot_ci(est_ordinal_concordance, X, Y, B = bootB), error = function(e) c(lwr=NA,upr=NA))
  smn_ci <- tryCatch(boot_ci(function(x,y) est_smn(x,y,"PVII"), X, Y, B = bootB), error = function(e) c(lwr=NA,upr=NA))
  
  c(
    A12_bias = a12_est - truth,
    A12_rmse = (a12_est - truth)^2,
    A12_cov  = as.numeric(a12_ci[1] <= truth & truth <= a12_ci[2]),
    
    ORD_bias = ord_est - truth,
    ORD_rmse = (ord_est - truth)^2,
    ORD_cov  = as.numeric(ord_ci[1] <= truth & truth <= ord_ci[2]),
    
    SMN_bias = smn_est - truth,
    SMN_rmse = (smn_est - truth)^2,
    SMN_cov  = as.numeric(smn_ci[1] <= truth & truth <= smn_ci[2])
  )
}

## ---- Master simulation ----
run_sim <- function(n_vec = c(50, 200),
                    reps = 500,      # increase to 1000 for paper runs
                    bootB = 300,     # bootstrap size for CIs
                    shift = 0.5      # separation so P(X>Y) not ~0.5 exactly
) {
  scenarios <- list(
    make_scenario("Normal", shift = shift),
    make_scenario("t3",     shift = shift),
    make_scenario("Slash",  shift = shift),
    make_scenario("PVII",   shift = shift)
  )
  
  results <- list()
  
  for (sc in scenarios) {
    for (n in n_vec) {
      mat <- matrix(NA_real_, nrow = reps, ncol = 9)
      colnames(mat) <- c("A12_bias","A12_rmse","A12_cov",
                         "ORD_bias","ORD_rmse","ORD_cov",
                         "SMN_bias","SMN_rmse","SMN_cov")
      for (r in 1:reps) {
        mat[r,] <- one_rep_with_cov(sc$rX, sc$rY, n, sc$truth, bootB = bootB)
      }
      df <- as.data.frame(mat)
      summary_row <- data.frame(
        Distribution = sc$name,
        n            = n,
        Truth        = sc$truth,
        
        A12_Bias     = mean(df$A12_bias, na.rm = TRUE),
        A12_RMSE     = sqrt(mean(df$A12_rmse, na.rm = TRUE)),
        A12_Cover    = mean(df$A12_cov,  na.rm = TRUE),
        
        ORD_Bias     = mean(df$ORD_bias, na.rm = TRUE),
        ORD_RMSE     = sqrt(mean(df$ORD_rmse, na.rm = TRUE)),
        ORD_Cover    = mean(df$ORD_cov,  na.rm = TRUE),
        
        SMN_Bias     = mean(df$SMN_bias, na.rm = TRUE),
        SMN_RMSE     = sqrt(mean(df$SMN_rmse, na.rm = TRUE)),
        SMN_Cover    = mean(df$SMN_cov,  na.rm = TRUE)
      )
      results[[length(results)+1]] <- summary_row
      cat(sprintf("Done: %s, n=%d (Truth=%.4f)\n", sc$name, n, sc$truth))
    }
  }
  do.call(rbind, results)
}

## ---- Run (quick test) ----
## For a full paper-quality run, use reps=1000, bootB=500 (longer runtime).
sim_out <- run_sim(n_vec = c(50, 200), reps = 200, bootB = 200, shift = 0.5)

print(sim_out, row.names = FALSE)

## ---- (Optional) Pretty table for LaTeX ----
## Summarize to the format used in your manuscript table
fmt_row <- function(d, n, method) {
  if (method == "SMN") {
    cbind(d$Distribution, n,
          Bias = round(d$SMN_Bias, 3),
          RMSE = round(d$SMN_RMSE, 3),
          Cover = round(d$SMN_Cover, 3))
  } else if (method == "A12") {
    cbind(d$Distribution, n,
          Bias = round(d$A12_Bias, 3),
          RMSE = round(d$A12_RMSE, 3),
          Cover = round(d$A12_Cover, 3))
  } else {
    cbind(d$Distribution, n,
          Bias = round(d$ORD_Bias, 3),
          RMSE = round(d$ORD_RMSE, 3),
          Cover = round(d$ORD_Cover, 3))
  }
}

## Example: Build a combined long table
build_long_table <- function(res) {
  out <- list()
  for (i in seq_len(nrow(res))) {
    d <- res[i,]
    out[[length(out)+1]] <- data.frame(
      Distribution = d$Distribution, n = d$n, Method = "SMN",
      Bias = d$SMN_Bias, RMSE = d$SMN_RMSE, Cover = d$SMN_Cover
    )
    out[[length(out)+1]] <- data.frame(
      Distribution = d$Distribution, n = d$n, Method = "A12",
      Bias = d$A12_Bias, RMSE = d$A12_RMSE, Cover = d$A12_Cover
    )
    out[[length(out)+1]] <- data.frame(
      Distribution = d$Distribution, n = d$n, Method = "Ordinal",
      Bias = d$ORD_Bias, RMSE = d$ORD_RMSE, Cover = d$ORD_Cover
    )
  }
  do.call(rbind, out)
}

long_tab <- build_long_table(sim_out)
long_tab
