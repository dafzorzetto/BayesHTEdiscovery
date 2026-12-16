#####################################################################
#   Gibbs sampler with probit: BART prognostic part + MCID spike-and-slab with
#   a pMOM (nonlocal) slab, for a BINARY outcome Y in {0, 1}.
#
#   P(Y_i = 1 | Z_i, X_i) = Phi( mu(X_i) + b_{Z_i} tau(X_i) )
#   Equivalently, with a latent y*_i (Albert & Chib 1993):
#     y*_i = mu(X_i) + b_{Z_i} tau(X_i) + eps_i,  eps_i ~ N(0, 1),  Y_i = I(y*_i > 0)
#   b_z       = Z_i - 0.5  in {-0.5, +0.5}
#   mu(.)     = mu0 + BART, mu0 = qnorm(mean(Y)) (fixed, as dbarts binaryOffset)
#   tau(X_i)  = alpha + sum_k sum_q beta_kq X_ikq
#
#   Priors: as in gaussian version (alpha normal; beta_kq spike + pMOM(psi_kq); gamma_kq
#   Bernoulli(pi_kq); pi_kq Beta). sigma2 is FIXED at 1 for identifiability,
#   so its full conditional and a_sigma, b_sigma disappear.
#
#   Gibbs scan on (trees, y*, alpha, beta, gamma, pi):
#     1. trees | y*, tau, then y* | trees, tau  : one dbarts run, with
#        offset = mu0 + b_z tau. dbarts does both draws, and $getLatents()
#        returns y*. No truncated-normal code is needed here.
#     2. alpha, (gamma_kq, beta_kq) | y*, mu    : with
#        sigma2 = 1 and residual r = y* - mu
#     3. pi_kq | gamma_kq                       
#
#   --- SCALE OF THE MCID: the main difference from Gaussian version ---
#   tau and beta_kq are now on the PROBIT scale, in sd units of y*, so the
#   slab cannot be calibrated directly on an MCID stated in risk points.
#     mcid    : MCID on the probit scale; sets psi_kq and P_exceed_MCID.
#               Convert with mcid_rd_to_probit(rd, p0), where p0 = control risk.
#     mcid_rd : optional MCID on the risk-difference scale, used for reporting.
#   On the risk scale, for each saved draw:
#     rd_i(tau) = Phi(mu_i + tau_i / 2) - Phi(mu_i - tau_i / 2)
#     delta_rd_kq = average over {i: X_ikq = 1} of the change in rd_i
#                   caused by beta_kq  (0 when gamma_kq = 0)
#   The same beta_kq gives different risk differences for different baseline
#   risks, so P_exceed_RD (risk scale) answers the clinical question and
#   P_exceed_MCID (probit scale) only matches it at the chosen p0.
#
#   --- Slab scale: argument slab_scale ---
#   "fixed" (default): psi_kq = psi_0kq, the MCID-calibrated value above.
#   "prior": one global factor kappa multiplies every calibrated pMOM scale
#     psi_kq = kappa * psi_0kq
#     kappa  ~ Inv-Gamma(a_scale, a_scale - 1)   =>   E[kappa] = 1, so every slab
#              is centred on its MCID calibration; a_scale sets the spread
#              (a_scale = 6: 90% prior interval of sqrt(psi_kq) = [0.69, 1.38] x sqrt(psi_0kq))
#     kappa | beta, gamma ~ Inv-Gamma(a_scale + 3 m / 2,
#                           a_scale - 1 + sum_{gamma_kq = 1} beta_kq^2 / (2 psi_0kq)),
#              m = number of active (k, q)   [pMOM density is prop. to psi^(-3/2)]
#     Over kappa, the slab is still zero at 0 but has polynomial tails;
#     prior_P_exceed is P(|beta| > MCID) under this marginal slab, and
#     prior_P_exceed_fixed the value at kappa = 1.
#####################################################################

library(dbarts)


## ------------------------------------------------------------------
## Helper: X_ikq = I(X_ik > c_kq), c_kq = q-th
## empirical quantile of X_k. Returns a list: element k is n x Q_k.
## ------------------------------------------------------------------
make_cutoff_design <- function(X, quantiles) {
  X <- as.matrix(X)
  p <- ncol(X)
  if (!is.list(quantiles)) quantiles <- rep(list(quantiles), p)
  stopifnot(length(quantiles) == p)
  out <- lapply(1:p, function(k) {
    cuts <- quantile(X[, k], probs = quantiles[[k]], names = FALSE)
    M <- sapply(cuts, function(c) as.numeric(X[, k] > c))
    M <- matrix(M, nrow = nrow(X))
    colnames(M) <- paste0("q", quantiles[[k]])
    attr(M, "cutoffs") <- cuts
    M
  })
  names(out) <- if (!is.null(colnames(X))) colnames(X) else paste0("X", 1:p)
  out
}


## ------------------------------------------------------------------
## pMOM helpers
## ------------------------------------------------------------------
# density of the pMOM(psi) prior (same as your pmom())
dpmom <- function(x, psi, log = TRUE) {
  ld <- -0.5 * log(2 * pi) - 1.5 * log(psi) - 0.5 * x^2 / psi + log(x^2)
  if (log) ld else exp(ld)
}

# P(|beta| > t) under pMOM(psi)
p_exceed_pmom <- function(t, psi) {
  u <- t / sqrt(psi)
  2 * (1 - pnorm(u) + u * dnorm(u))
}

# P(|beta| > t) under the pMOM slab mixed over kappa ~ Inv-Gamma(a, a - 1)
# (integral over u = 1 / kappa ~ Gamma(a, rate = a - 1))
p_exceed_pmom_mix <- function(t, psi0, a) {
  mapply(function(tt, p0) integrate(function(u)
    p_exceed_pmom(tt, p0 / u) * dgamma(u, shape = a, rate = a - 1),
    0, Inf, rel.tol = 1e-10)$value, t, psi0)
}

# psi such that P(|beta| > mcid) = p_exceed under pMOM(psi)
calibrate_psi <- function(mcid, p_exceed) {
  mapply(function(M, p) {
    u <- uniroot(function(u) 2 * (1 - pnorm(u) + u * dnorm(u)) - p,
                 lower = 1e-8, upper = 50, tol = 1e-12)$root
    (M / u)^2
  }, mcid, p_exceed)
}

# exact draw from p(beta) ∝ beta^2 N(beta; m, v), by inverse CDF (bisection)
r_pmom_post <- function(m, v, n_bisect = 60) {
  mu <- m / sqrt(v)
  u  <- runif(1)
  lo <- min(0, mu) - 12
  hi <- max(0, mu) + 12
  for (b in 1:n_bisect) {
    mid <- 0.5 * (lo + hi)
    Fm  <- ((mu^2 + 1) * pnorm(mid - mu) - (mid + mu) * dnorm(mid - mu)) / (mu^2 + 1)
    if (Fm < u) lo <- mid else hi <- mid
  }
  sqrt(v) * 0.5 * (lo + hi)
}


## ------------------------------------------------------------------
## MCID conversion: control risk p0 and treated risk p0 + rd.
## rd may be negative (a beneficial reduction of an adverse event).
## ------------------------------------------------------------------
mcid_rd_to_probit <- function(rd, p0) {
  stopifnot(all(p0 > 0 & p0 < 1), all(p0 + rd > 0 & p0 + rd < 1))
  abs(qnorm(p0 + rd) - qnorm(p0))
}


## ------------------------------------------------------------------
## Gibbs sampler
##   Y        : binary outcome (0/1), length n
##   Z        : binary treatment (0/1), length n
##   X        : n x p matrix of covariates for BART (mu part)
##   X_list   : list of length K; element k is n x Q_k with X_ikq (tau part)
##   ps       : optional propensity-score estimate, added as a BART covariate
##   mcid     : MCID on the PROBIT scale (see mcid_rd_to_probit); scalar or list
##   mcid_rd  : optional MCID on the risk-difference scale (> 0), for reporting
##   p_exceed, lambda, nu, psi_calibration : as in v5
##   slab_scale: "fixed" = slab scale fixed at its MCID calibration;
##               "prior" = global factor kappa ~ Inv-Gamma(a_scale, a_scale - 1),
##               E[kappa] = 1, multiplying every calibrated slab scale
##   a_scale  : shape of the prior on kappa (> 1; larger = tighter around 1).
##              Used only when slab_scale = "prior"
## ------------------------------------------------------------------
gibbs_bcf_spike_pmom_probit <- function(Y, Z, X, X_list,
                                        n_iter = 5000, burn_in = 1000,
                                        mcid, mcid_rd = NULL, p_exceed = 0.5,
                                        psi_calibration = c("variance", "p_exceed"),
                                        lambda = 0.2, nu = 1,
                                        slab_scale = c("fixed", "prior"), a_scale = 6,
                                        mu_alpha = 0, s2_alpha = 4,
                                        ps = NULL,
                                        ntree = 80,
                                        keep_tau_draws = FALSE,
                                        seed = NULL) {
  
  psi_calibration <- match.arg(psi_calibration)
  if (!is.null(seed)) set.seed(seed)
  
  X      <- as.matrix(X)
  X_list <- lapply(X_list, as.matrix)
  Y      <- as.numeric(Y)
  n      <- length(Y)
  stopifnot(length(Z) == n, nrow(X) == n,
            all(Y %in% c(0, 1)), all(Z %in% c(0, 1)),
            all(sapply(X_list, nrow) == n))
  if (length(unique(Y)) < 2) stop("Y must contain both 0 and 1")
  X_bart <- if (is.null(ps)) X else cbind(X, ps = ps)
  
  # ---- treatment coding: b_z in {-0.5, 0.5} ----
  b_z <- Z - 0.5
  
  # ---- tau design: stack (k, q) features ----
  K  <- length(X_list)
  Qk <- sapply(X_list, ncol)
  Xc <- do.call(cbind, X_list)
  P  <- ncol(Xc)
  kk <- rep(1:K, Qk)
  qq <- unlist(lapply(Qk, seq_len))
  
  expand <- function(h, name) {
    if (is.list(h)) {
      stopifnot(length(h) == K)
      h <- unlist(lapply(1:K, function(k) rep_len(h[[k]], Qk[k])))
    }
    h <- rep_len(h, P)
    if (anyNA(h)) stop(name, " has missing values")
    h
  }
  mcid     <- expand(mcid, "mcid")
  p_exceed <- expand(p_exceed, "p_exceed")
  lambda   <- expand(lambda, "lambda")
  nu       <- expand(nu, "nu")
  stopifnot(all(mcid > 0), all(p_exceed > 0 & p_exceed < 1),
            all(lambda > 0 & lambda < 1), all(nu > 0))
  if (!is.null(mcid_rd)) {
    mcid_rd <- expand(mcid_rd, "mcid_rd")
    stopifnot(all(mcid_rd > 0 & mcid_rd < 1))
  }
  
  # ---- pMOM scale, fixed and calibrated on the probit-scale MCID ----
  slab_scale <- match.arg(slab_scale)
  use_prior  <- slab_scale == "prior"
  if (use_prior) stopifnot(length(a_scale) == 1, a_scale > 1)
  s2_normal <- (mcid / qnorm(1 - p_exceed / 2))^2
  psi0 <- if (psi_calibration == "variance") s2_normal / 3 else calibrate_psi(mcid, p_exceed)
  psi <- psi0
  p_exceed_fixed   <- p_exceed_pmom(mcid, psi0)              # pMOM P(|beta| > MCID), kappa = 1
  p_exceed_implied <- if (!use_prior) p_exceed_fixed else
    p_exceed_pmom_mix(mcid, psi0, a_scale)                     # ... mixed over kappa
  a_pi <- lambda * nu / (1 - lambda)
  b_pi <- nu
  
  # design of the tau regression: each column multiplied by b_z
  W     <- b_z * Xc
  wtw   <- colSums(W^2)
  sbz2  <- sum(b_z^2)                  # = n / 4
  in_kq <- lapply(1:P, function(j) which(Xc[, j] != 0))   # subgroup of each (k, q)
  
  # ---- initial values ----
  mu0    <- qnorm(mean(Y))
  p1_hat <- (sum(Y[Z == 1]) + 0.5) / (sum(Z == 1) + 1)
  p0_hat <- (sum(Y[Z == 0]) + 0.5) / (sum(Z == 0) + 1)
  alpha  <- qnorm(p1_hat) - qnorm(p0_hat)
  beta   <- rep(0, P)
  gamma  <- rep(0L, P)
  pi_inc <- lambda
  kappa  <- 1                          # global slab-scale factor
  tau_x  <- rep(0, n)                  # sum_kq beta_kq X_ikq (without alpha)
  
  # ---- BART sampler: Y binary => dbarts runs in probit mode (sigma = 1) ----
  ctrl <- dbartsControl(n.trees = as.integer(ntree), n.chains = 1L,
                        n.threads = 1L, n.burn = 0L, n.samples = 1L,
                        updateState = FALSE, verbose = FALSE,
                        keepTrainingFits = TRUE)
  sampler <- dbarts(X_bart, Y, offset = mu0 + b_z * alpha, control = ctrl)
  # short warm-up of the trees, with tau fixed at its initial value
  invisible(sampler$run(numBurnIn = 100L, numSamples = 1L))
  # guard: latents must agree in sign with Y (fails if dbarts is not in binary mode)
  if (!all((sampler$getLatents() > 0) == (Y == 1)))
    stop("dbarts latents are inconsistent with Y")
  
  # ---- storage ----
  n_save    <- n_iter - burn_in
  alpha_s   <- numeric(n_save)
  beta_s    <- matrix(NA_real_, n_save, P)
  gamma_s   <- matrix(NA_integer_, n_save, P)
  pi_s      <- matrix(NA_real_, n_save, P)
  kappa_s  <- numeric(n_save)
  ate_rd_s  <- numeric(n_save)
  drd_s     <- matrix(0, n_save, P)
  mu_sum    <- rep(0, n)
  tau_sum   <- rep(0, n)
  rd_sum    <- rep(0, n)
  tau_draws <- if (keep_tau_draws) matrix(NA_real_, n_save, n) else NULL
  rd_draws  <- if (keep_tau_draws) matrix(NA_real_, n_save, n) else NULL
  
  rd_fun <- function(mu, tau) pnorm(mu + 0.5 * tau) - pnorm(mu - 0.5 * tau)
  
  for (it in 1:n_iter) {
    
    ###################################################################
    # 1. trees | y*, tau, then y* | trees, tau  (one dbarts iteration).
    #    In binary mode $train includes the offset, so it is removed.
    ###################################################################
    fit_tau <- b_z * (alpha + tau_x)
    sampler$setOffset(mu0 + fit_tau)
    mu <- as.vector(sampler$run(numBurnIn = 0L, numSamples = 1L)$train) - fit_tau
    y_star <- sampler$getLatents()                     # y* | trees, tau, Y
    
    ###################################################################
    # 2. tau part, as in v5 with sigma2 = 1: r = y* - mu = b_z tau(X) + eps
    ###################################################################
    r <- y_star - mu
    
    # 2a. alpha | rest ~ N
    ra  <- r - b_z * tau_x
    v_a <- 1 / (sbz2 + 1 / s2_alpha)
    m_a <- v_a * (sum(b_z * ra) + mu_alpha / s2_alpha)
    alpha <- rnorm(1, m_a, sqrt(v_a))
    
    # 2b. (gamma_kq, beta_kq) | rest, beta_kq integrated out for gamma_kq
    fit_w <- b_z * tau_x
    for (j in 1:P) {
      w_j <- W[, j]
      r_j <- r - b_z * alpha - fit_w + beta[j] * w_j   # partial residual
      
      v_j <- 1 / (wtw[j] + 1 / psi[j])
      m_j <- v_j * sum(w_j * r_j)
      
      log_BF   <- 0.5 * log(v_j / psi[j]) + 0.5 * m_j^2 / v_j +
        log((m_j^2 + v_j) / psi[j])
      log_odds <- log(pi_inc[j]) - log(1 - pi_inc[j]) + log_BF
      gamma[j] <- rbinom(1, 1, plogis(log_odds))
      
      new_beta <- if (gamma[j] == 1) r_pmom_post(m_j, v_j) else 0
      fit_w    <- fit_w + (new_beta - beta[j]) * w_j
      beta[j]  <- new_beta
    }
    tau_x <- as.vector(Xc %*% beta)

    # 2c. kappa | beta, gamma ~ Inv-Gamma (only if slab_scale = "prior")
    if (use_prior) {
      act   <- gamma == 1
      kappa <- 1 / rgamma(1, shape = a_scale + 1.5 * sum(act),
                          rate  = a_scale - 1 + 0.5 * sum(beta[act]^2 / psi0[act]))
      psi <- kappa * psi0
    }
    
    ###################################################################
    # 3. pi_kq | gamma_kq ~ Beta
    ###################################################################
    pi_inc <- rbeta(P, a_pi + gamma, b_pi + 1 - gamma)
    
    # ---- save ----
    if (it > burn_in) {
      s   <- it - burn_in
      tau <- alpha + tau_x
      rd  <- rd_fun(mu, tau)
      alpha_s[s] <- alpha; beta_s[s, ] <- beta; gamma_s[s, ] <- gamma
      pi_s[s, ] <- pi_inc; kappa_s[s] <- kappa
      ate_rd_s[s] <- mean(rd)
      for (j in which(gamma == 1)) {                   # effect of beta_kq on the risk scale
        i_j <- in_kq[[j]]
        if (length(i_j) > 0)
          drd_s[s, j] <- mean(rd[i_j] -
                                rd_fun(mu[i_j], tau[i_j] - beta[j] * Xc[i_j, j]))
      }
      mu_sum  <- mu_sum + mu
      tau_sum <- tau_sum + tau
      rd_sum  <- rd_sum + rd
      if (keep_tau_draws) { tau_draws[s, ] <- tau; rd_draws[s, ] <- rd }
    }
    
    if (it %% max(1, floor(n_iter / 10)) == 0)
      message(sprintf("[%d/%d] %d%%", it, n_iter, round(100 * it / n_iter)))
  }
  
  # ---- summaries indexed by (k, q) ----
  var_names <- if (!is.null(names(X_list))) names(X_list) else paste0("X", 1:K)
  summary_kq <- data.frame(
    variable      = var_names[kk],
    k             = kk,
    q             = qq,
    split         = unlist(lapply(X_list, function(M)
      if (is.null(colnames(M))) seq_len(ncol(M)) else colnames(M))),
    PIP           = colMeans(gamma_s),
    P_exceed_MCID = colMeans(sweep(abs(beta_s), 2, mcid, ">")),   # probit scale
    beta_mean     = colMeans(beta_s),                             # probit scale
    delta_rd_mean = colMeans(drd_s),                              # risk scale
    psi           = psi0,                                       # at kappa = 1
    slab_mode     = sqrt(2 * psi0),
    slab_sd       = sqrt(3 * psi0),
    prior_P_exceed = p_exceed_implied,                         # prior P(|beta| > MCID), over kappa if "prior"
    prior_P_exceed_fixed = p_exceed_fixed,                     # ... at kappa = 1
    pi_mean       = colMeans(pi_s)
  )
  if (!is.null(mcid_rd))
    summary_kq$P_exceed_RD <- colMeans(sweep(abs(drd_s), 2, mcid_rd, ">"))
  
  PIP_any_k <- sapply(1:K, function(k)
    mean(rowSums(gamma_s[, kk == k, drop = FALSE]) > 0))
  names(PIP_any_k) <- var_names
  
  list(alpha = alpha_s, beta = beta_s, gamma = gamma_s, pi = pi_s,
       slab_scale = slab_scale,
       kappa = if (use_prior) kappa_s else NULL,   # draws of the global slab-scale factor
       psi0 = psi0,
       mu0      = mu0,
       ate_rd   = ate_rd_s,                 # draws of the sample-average risk difference
       delta_rd = drd_s,                    # draws of delta_rd_kq
       mu_mean  = mu_sum / n_save,          # posterior mean of mu(X_i), probit scale
       tau_mean = tau_sum / n_save,         # posterior mean of tau(X_i), probit scale
       rd_mean  = rd_sum / n_save,          # posterior mean of the CATE, risk scale
       tau_draws = tau_draws, rd_draws = rd_draws,
       index = data.frame(k = kk, q = qq),
       summary_kq = summary_kq,
       PIP_any_k  = PIP_any_k)
}


## ------------------------------------------------------------------
## Example: binary version with effects on the probit scale
## ------------------------------------------------------------------
# set.seed(1)
# n <- 1000; p <- 5
# X  <- matrix(rnorm(n * p), n, p)
# ps_true <- plogis(0.3 * X[, 1] - 0.3 * X[, 4])
# Z  <- rbinom(n, 1, ps_true)
# mu_true  <- -0.3 + 0.5 * sin(X[, 1]) + 0.3 * abs(X[, 4]) + 0.4 * X[, 5]
# tau_true <- 0.3 + 0.8 * (X[, 1] > 0) + 0.6 * (X[, 2] > -0.65) - 0.8 * (X[, 3] > 0.65)
# Y  <- rbinom(n, 1, pnorm(mu_true + (Z - 0.5) * tau_true))
#
# X_list <- make_cutoff_design(X, quantiles = c(0.25, 0.50, 0.75))
# mcid_p <- mcid_rd_to_probit(rd = 0.10, p0 = 0.30)          # 10 risk points at p0 = 30%
# fit <- gibbs_bcf_spike_pmom_probit(Y, Z, X, X_list,
#                                    mcid = mcid_p, mcid_rd = 0.10, p_exceed = 0.5,
#                                    lambda = 0.2, nu = 2, ps = ps_true,
#                                    n_iter = 6000, burn_in = 2000, seed = 123)
#
# print(fit$summary_kq, digits = 2)
# round(fit$PIP_any_k, 2)
# # same model with the prior on the slab scale: add  slab_scale = "prior", a_scale = 6
# # quantile(fit$kappa, c(0.05, 0.5, 0.95))     # posterior of the global slab scale
# cor(fit$tau_mean, tau_true)
# true_rd <- pnorm(mu_true + tau_true / 2) - pnorm(mu_true - tau_true / 2)
# cor(fit$rd_mean, true_rd); mean(fit$ate_rd); mean(true_rd)