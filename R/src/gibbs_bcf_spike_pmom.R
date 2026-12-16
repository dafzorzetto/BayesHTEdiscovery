#####################################################################
#   Gibbs sampler: BART prognostic part + MCID spike-and-slab with a
#   pMOM (nonlocal) slab, over (covariate k, cutoff q) pairs.
#
#   Y_i       = mu(X_i) + b_{Z_i} tau(X_i) + eps_i,     eps_i ~ N(0, sigma2)
#   b_z       = Z_i - 0.5  in {-0.5, +0.5}   (treatment coding, Hahn et al.
#               2020, Sec. 5.3, with b_0, b_1 fixed)
#   mu(.)     ~ BART  (dbarts)
#   tau(X_i)  = alpha + sum_k sum_q beta_kq X_ikq       [this is y*_i of v3]
#
#   --- tau part ---
#   alpha     ~ N(mu_alpha, s2_alpha)
#   beta_kq   ~ (1 - gamma_kq) delta_0 + gamma_kq pMOM(psi_kq)
#               pMOM(b | psi) = (2 pi psi^3)^(-1/2) exp(-b^2 / (2 psi)) b^2
#                             = (b^2 / psi) N(b; 0, psi)     (zero density at b = 0)
#   psi_0kq   calibrated, two calibrations (argument psi_calibration):
#
#     "variance" (default): same slab variance as the normal slab of v4
#         s_kq   = MCID / qnorm(1 - p_exceed / 2)      (normal slab of v4)
#         Var_pMOM = 3 psi_kq = s_kq^2   =>   psi_kq = s_kq^2 / 3
#         -> v4 and v5 have slabs of equal width and differ only in shape
#            (pMOM has zero density at 0). Here p_exceed refers to the
#            NORMAL slab; the implied pMOM P(|beta| > MCID) is returned.
#           p_exceed = 0.5    -> psi = (0.856 MCID)^2, modes +-1.211 MCID,
#                                pMOM P(|beta| > MCID) = 0.714
#           p_exceed = 0.0455 -> psi = (0.289 MCID)^2, modes +-0.408 MCID,
#                                pMOM P(|beta| > MCID) = 0.0074
#
#     "p_exceed": same prior mass above the MCID as the normal slab
#         2 [1 - Phi(u) + u phi(u)] = p_exceed,  u = MCID / sqrt(psi_kq)
#           p_exceed = 0.5    -> psi = (0.650 MCID)^2, modes +-0.919 MCID
#           p_exceed = 0.0455 -> psi = (0.353 MCID)^2, modes +-0.499 MCID
#
#   Full conditionals that change w.r.t. v4 (W_j = b_z X_kq, r_j partial residual):
#     v_j = (W_j'W_j / sigma2 + 1/psi_kq)^-1,   m_j = v_j W_j' r_j / sigma2
#     gamma_kq (beta_kq integrated out, closed form):
#       log BF = 1/2 log(v_j/psi) + 1/2 m_j^2/v_j + log((m_j^2 + v_j) / psi)
#              = [normal-slab log BF with variance psi] + log E_N(m_j,v_j)[beta^2]/psi
#     beta_kq | gamma_kq = 1  ∝  beta^2 N(beta; m_j, v_j)
#       drawn EXACTLY by inverse CDF: with x = beta/sqrt(v), mu = m/sqrt(v),
#       F(x) = [(mu^2 + 1) Phi(x - mu) - (x + mu) phi(x - mu)] / (mu^2 + 1)
#   gamma_kq  ~ Bernoulli(pi_kq)
#   pi_kq     ~ Beta(lambda_kq * nu / (1 - lambda_kq), nu)
#   sigma2    ~ Inv-Gamma(a_sigma, b_sigma)
#
#   With b_z = Z - 0.5:  tau(x) = E[Y(1) - Y(0) | x]  (b_1 - b_0 = 1), and
#   mu(x) = (E[Y(1)|x] + E[Y(0)|x]) / 2.
#
#   Everything is on the scale of Y, so the MCID calibration of s2_kq and
#   P(|beta_kq| > MCID | data) keep their clinical meaning.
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
## Gibbs sampler
##   Y        : outcome, length n
##   Z        : binary treatment (0/1), length n
##   X        : n x p matrix of covariates for BART (mu part)
##   X_list   : list of length K; element k is n x Q_k with X_ikq (tau part)
##   ps       : optional propensity-score estimate, added as a covariate
##              of BART (recommended with observational data, Hahn et al. 2020)
##   mcid, p_exceed, lambda, nu : scalar, or list of length K (one value per cutoff)
##   psi_calibration: "variance" (3 psi = s^2 of the v4 normal slab) or
##                    "p_exceed" (pMOM P(|beta| > MCID) = p_exceed)
##   bart_mode: "persistent" = one dbarts sampler kept across iterations;
##                             each iteration draws mu | rest (proper Gibbs step)
##              "refit"      = bart() refitted at every iteration with nskip
##                             burn-in, keeping one draw (approximate, slower)
##   slab_scale: "fixed" = slab scale fixed at its MCID calibration;
##               "prior" = global factor kappa ~ Inv-Gamma(a_scale, a_scale - 1),
##               E[kappa] = 1, multiplying every calibrated slab scale
##   a_scale  : shape of the prior on kappa (> 1; larger = tighter around 1).
##              Used only when slab_scale = "prior"
## ------------------------------------------------------------------
gibbs_bcf_spike_pmom <- function(Y, Z, X, X_list,
                                 n_iter = 5000, burn_in = 1000,
                                 mcid, p_exceed = 0.5,
                                 psi_calibration = c("variance", "p_exceed"),
                                 lambda = 0.2, nu = 1,
                                 slab_scale = c("fixed", "prior"), a_scale = 6,
                                 mu_alpha = 0, s2_alpha = 100,
                                 a_sigma = 1, b_sigma = 1,
                                 ps = NULL,
                                 ntree = 80, bart_mode = c("persistent", "refit"),
                                 nskip_refit = 50,
                                 keep_tau_draws = FALSE,
                                 seed = NULL) {

  bart_mode       <- match.arg(bart_mode)
  psi_calibration <- match.arg(psi_calibration)
  if (!is.null(seed)) set.seed(seed)

  X      <- as.matrix(X)
  X_list <- lapply(X_list, as.matrix)
  n      <- length(Y)
  stopifnot(length(Z) == n, nrow(X) == n,
            all(Z %in% c(0, 1)), all(sapply(X_list, nrow) == n))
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

  # ---- pMOM scale, fixed and calibrated on the MCID ----
  slab_scale <- match.arg(slab_scale)
  use_prior  <- slab_scale == "prior"
  if (use_prior) stopifnot(length(a_scale) == 1, a_scale > 1)
  s2_normal <- (mcid / qnorm(1 - p_exceed / 2))^2     # slab variance of v4
  psi0 <- if (psi_calibration == "variance") s2_normal / 3 else calibrate_psi(mcid, p_exceed)
  psi <- psi0
  p_exceed_fixed   <- p_exceed_pmom(mcid, psi0)              # pMOM P(|beta| > MCID), kappa = 1
  p_exceed_implied <- if (!use_prior) p_exceed_fixed else
    p_exceed_pmom_mix(mcid, psi0, a_scale)                     # ... mixed over kappa
  a_pi    <- lambda * nu / (1 - lambda)
  b_pi    <- nu

  # design of the tau regression: each column multiplied by b_z
  W    <- b_z * Xc                     # n x P
  wtw  <- colSums(W^2)
  sbz2 <- sum(b_z^2)                   # = n / 4

  # ---- initial values ----
  alpha  <- mean(Y[Z == 1]) - mean(Y[Z == 0])
  beta   <- rep(0, P)
  gamma  <- rep(0L, P)
  pi_inc <- lambda
  kappa  <- 1                          # global slab-scale factor
  sigma2 <- var(Y)
  tau_x  <- rep(0, n)                  # sum_kq beta_kq X_ikq (without alpha)
  mu     <- rep(mean(Y), n)

  # ---- BART sampler (persistent mode) ----
  if (bart_mode == "persistent") {
    ctrl <- dbartsControl(n.trees = as.integer(ntree), n.chains = 1L,
                          n.threads = 1L, n.burn = 0L, n.samples = 1L,
                          updateState = FALSE, verbose = FALSE,
                          keepTrainingFits = TRUE)
    sampler <- dbarts(X_bart, Y - b_z * alpha, control = ctrl)
    # short warm-up of the trees, with tau fixed at its initial value
    invisible(sampler$run(numBurnIn = 100L, numSamples = 1L))
  }

  # ---- storage ----
  n_save   <- n_iter - burn_in
  alpha_s  <- numeric(n_save)
  beta_s   <- matrix(NA_real_, n_save, P)
  gamma_s  <- matrix(NA_integer_, n_save, P)
  pi_s     <- matrix(NA_real_, n_save, P)
  kappa_s  <- numeric(n_save)
  sigma2_s <- numeric(n_save)
  mu_sum   <- rep(0, n)
  tau_sum  <- rep(0, n)
  tau_draws <- if (keep_tau_draws) matrix(NA_real_, n_save, n) else NULL

  for (it in 1:n_iter) {

    ###################################################################
    # 1. mu | rest  ~ BART, response = Y - b_z * tau(X)
    ###################################################################
    resp_mu <- Y - b_z * (alpha + tau_x)
    if (bart_mode == "persistent") {
      sampler$setResponse(resp_mu)
      sampler$setSigma(sqrt(sigma2))
      mu <- as.vector(sampler$run(numBurnIn = 0L, numSamples = 1L)$train)
    } else {
      mu <- bart(X_bart, resp_mu, X_bart, ntree = ntree, ndpost = 1,
                 nskip = nskip_refit, verbose = FALSE)$yhat.test.mean
    }

    ###################################################################
    # 2. tau part. Residual for the effect: r = Y - mu = b_z tau(X) + eps.
    #    Equivalent to regressing (Y - mu) / b_z on [1, X_kq] with noise
    #    variance sigma2 / b_z^2 (= 4 sigma2); written with W = b_z * X so
    #    that sigma2 stays on the scale of Y.
    ###################################################################
    r <- Y - mu

    # 2a. alpha | rest ~ N
    ra  <- r - b_z * tau_x
    v_a <- 1 / (sbz2 / sigma2 + 1 / s2_alpha)
    m_a <- v_a * (sum(b_z * ra) / sigma2 + mu_alpha / s2_alpha)
    alpha <- rnorm(1, m_a, sqrt(v_a))

    # 2b. (gamma_kq, beta_kq) | rest, beta_kq integrated out for gamma_kq
    #     (pMOM slab: closed-form marginal, exact draw of beta_kq)
    fit_w <- b_z * tau_x                               # sum_kq beta_kq W_ikq
    for (j in 1:P) {
      w_j <- W[, j]
      r_j <- r - b_z * alpha - fit_w + beta[j] * w_j   # partial residual

      v_j <- 1 / (wtw[j] / sigma2 + 1 / psi[j])
      m_j <- v_j * sum(w_j * r_j) / sigma2

      # pMOM marginal: normal-slab BF (variance psi) x E[beta^2] / psi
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
    # 3. sigma2 | rest ~ Inv-Gamma (full-model residuals)
    ###################################################################
    res    <- Y - mu - b_z * (alpha + tau_x)
    sigma2 <- 1 / rgamma(1, a_sigma + n / 2, b_sigma + 0.5 * sum(res^2))

    ###################################################################
    # 4. pi_kq | gamma_kq ~ Beta
    ###################################################################
    pi_inc <- rbeta(P, a_pi + gamma, b_pi + 1 - gamma)

    # ---- save ----
    if (it > burn_in) {
      s <- it - burn_in
      alpha_s[s] <- alpha; beta_s[s, ] <- beta; gamma_s[s, ] <- gamma
      pi_s[s, ] <- pi_inc; kappa_s[s] <- kappa; sigma2_s[s] <- sigma2
      mu_sum  <- mu_sum + mu
      tau_sum <- tau_sum + alpha + tau_x
      if (keep_tau_draws) tau_draws[s, ] <- alpha + tau_x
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
    split         = unlist(lapply(X_list, function(M)            # e.g. "q0.25", ">II", "{North}"
                      if (is.null(colnames(M))) seq_len(ncol(M)) else colnames(M))),
    PIP           = colMeans(gamma_s),                            # P(gamma_kq = 1 | data)
    P_exceed_MCID = colMeans(sweep(abs(beta_s), 2, mcid, ">")),   # P(|beta_kq| > MCID | data)
    beta_mean     = colMeans(beta_s),
    psi           = psi0,                                       # at kappa = 1
    slab_mode     = sqrt(2 * psi0),                              # modes of the pMOM slab
    slab_sd       = sqrt(3 * psi0),                              # = s of v4 if "variance"
    prior_P_exceed = p_exceed_implied,                         # prior P(|beta| > MCID), over kappa if "prior"
    prior_P_exceed_fixed = p_exceed_fixed,                     # ... at kappa = 1
    pi_mean       = colMeans(pi_s)
  )
  PIP_any_k <- sapply(1:K, function(k)
    mean(rowSums(gamma_s[, kk == k, drop = FALSE]) > 0))
  names(PIP_any_k) <- var_names

  list(alpha = alpha_s, beta = beta_s, gamma = gamma_s, pi = pi_s,
       slab_scale = slab_scale,
       kappa = if (use_prior) kappa_s else NULL,   # draws of the global slab-scale factor
       sigma2 = sigma2_s, psi0 = psi0,
       mu_mean  = mu_sum / n_save,          # posterior mean of mu(X_i)
       tau_mean = tau_sum / n_save,         # posterior mean of tau(X_i)
       tau_draws = tau_draws,
       index = data.frame(k = kk, q = qq),
       summary_kq = summary_kq,
       PIP_any_k  = PIP_any_k)
}


## ------------------------------------------------------------------
## Example: simulation design
## ------------------------------------------------------------------
# set.seed(1)
# n <- 500; p <- 5
# X  <- matrix(rnorm(n * p), n, p)
# ps_true <- plogis(0.3 * X[, 1] - 0.3 * X[, 4])
# Z  <- rbinom(n, 1, ps_true)
# mu_true  <- 2 - exp(X[, 1] - 1) + abs(X[, 4]) + 2 * X[, 5]
# tau_true <- 1 + 3 * (X[, 1] > 0) + 2 * (X[, 2] > -0.65) - 3 * (X[, 3] > 0.65)
# Y  <- mu_true + Z * tau_true + rnorm(n)
#
# X_list <- make_cutoff_design(X, quantiles = c(0.25, 0.50, 0.75))
# fit <- gibbs_bcf_spike_pmom(Y, Z, X, X_list, mcid = 0.8, p_exceed = 0.5,
#                             psi_calibration = "variance",     # 3 psi = s^2 of v4
#                             lambda = 0.2, nu = 2, ps = ps_true,
#                             n_iter = 3000, burn_in = 1000, seed = 123)
#
# print(fit$summary_kq, digits = 2)
# round(fit$PIP_any_k, 2)
# # same model with the prior on the slab scale: add  slab_scale = "prior", a_scale = 6
# # quantile(fit$kappa, c(0.05, 0.5, 0.95))     # posterior of the global slab scale
# cor(fit$tau_mean, tau_true); mean(fit$sigma2)
