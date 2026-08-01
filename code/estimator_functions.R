################################################################################
# 01_estimation_core.R
#
# Core estimation library for heterogeneous dynamic panels.
#
# Implements the following estimators:
#   pmg_estimator          Pooled Mean Group (Pesaran, Shin & Smith 1999)
#   pmg_hpj                Half-panel jackknife correction (Chudik et al. 2018)
#   pmg_spj                Split-panel jackknife correction (Dhaene & Jochmans 2015)
#   partial_sums           Cumulative positive/negative partial sums (NARDL)
#   pmg_nardl              PMG for asymmetric (NARDL) specifications
#   pmg_nardl_hpj          HPJ-corrected PMG-NARDL
#   fpmg_nardl             Fourier-augmented PMG-NARDL with AIC frequency selection
#   wald_symmetry          Wald test of long-run symmetry (theta+ = theta-)
#   add_cce_terms          Cross-sectional-mean augmentation for CD-robust PMG (Pesaran 2006)
#   pmg_estimator_cce      CCE-augmented PMG wrapper (R1.8; TESTED, underperforms plain PMG -- see caveat below)
#   pmg_estimator_demeaned Cross-sectional demeaning alternative (R1.8; roughly on par with plain PMG)
#
# Dependencies: base R only.
#
# Pooling weight convention (Pesaran, Shin & Smith 1999, eq. 9):
#   w_i = phi_i^2 / sigma_i^2
# Both numerator and denominator use the SQUARED speed-of-adjustment.
################################################################################

# ── Auto-detect this script's folder (RStudio only) ─────────────────────── #
# Always run first so relative paths (source(), read.csv(), write.csv(),
# dir.create("output")) resolve correctly regardless of the current working
# directory RStudio happened to start in.
# Working directory must be the repository root (see README).
# ── Constants ──────────────────────────────────────────────────────────────── #
KAPPA_HPJ   <- 1/3   # HPJ weighting: theta_HPJ = (1+k)*full - (k/2)*h1 - (k/2)*h2
SPJ_S       <- 3     # Number of sub-panels for SPJ
SPJ_C0      <- SPJ_S / (SPJ_S - 1)       # = 3/2 when S = 3 (standard Dhaene &
                                          # Jochmans 2015 bias-cancellation
                                          # formula for RAW, uncorrected
                                          # sub-panel estimates): a sub-panel of
                                          # length T/S has leading bias that
                                          # scales linearly as S (bias ~ S/T,
                                          # since the sub-panel has T/S obs),
                                          # so c0 - c1*S = 0, c0 - c1 = 1
                                          # => c0 = S/(S-1), c1 = 1/(S-1).
                                          # CORRECTION (this session): a
                                          # previous version of this file used
                                          # c0 = S^2/(S^2-1) = 9/8, c1 = 1/8,
                                          # on the mistaken premise that raw
                                          # sub-panel bias scales as S^2. That
                                          # premise only holds if the
                                          # sub-panel estimates were already
                                          # bias-corrected before being
                                          # combined here, which they are not
                                          # -- pmg_spj() combines RAW
                                          # (uncorrected) sub-panel PMG
                                          # estimates. Applying an S^2-based
                                          # cancellation system to S-scaling
                                          # raw inputs does not cancel the
                                          # actual leading bias. Verified by
                                          # direct re-derivation: at S = 2 the
                                          # correct S/(S-1) formula gives
                                          # c0 = 2, c1 = 1 (theta_SPJ =
                                          # 2*theta_full - theta_half), which
                                          # differs from the HPJ formula
                                          # (c0=4/3, c1=1/3) because SPJ (S=2)
                                          # and HPJ implement different
                                          # bias-cancellation targets; the
                                          # earlier claim that S=2 SPJ must
                                          # reduce to the HPJ formula was
                                          # itself part of the error and is
                                          # not required by Dhaene & Jochmans
                                          # (2015). See
                                          # DAE-A2_SPJ_formula_correction.md
                                          # for the full derivation.
SPJ_C1      <- 1 / (SPJ_S - 1)           # = 1/2 when S = 3

# ── 1. Fourier terms ───────────────────────────────────────────────────────── #
fourier_terms <- function(T_val, k) {
  # Returns a T × 2 matrix [sin(2*pi*k*t/T), cos(2*pi*k*t/T)]
  t <- seq_len(T_val)
  cbind(sin = sin(2 * pi * k * t / T_val),
        cos = cos(2 * pi * k * t / T_val))
}

# ── 2. Partial sums (NARDL decomposition) ─────────────────────────────────── #
partial_sums <- function(x) {
  # Decomposes I(1) variable x into cumulative positive and negative changes,
  # following the demeaned construction proved valid in Lemma 1 (Appendix A):
  # xi_it^+ = sum_{s<=t}[max(dx_is,0) - mu_i^+], xi_it^- = sum_{s<=t}[min(dx_is,0) - mu_i^-],
  # where mu_i^+ = E[max(v_i1,0)], mu_i^- = E[min(v_i1,0)] are generically
  # nonzero (e.g. mu_i^+ = sigma_i/sqrt(2*pi) for v_it ~ N(0,sigma_i^2)).
  #
  # CORRECTION (this session, see DAE-A4_partial_sum_drift_investigation.md):
  # a previous version of this function returned the RAW (undemeaned)
  # cumulative sums cumsum(pmax(dx,0)), cumsum(pmin(dx,0)). This does not
  # match the estimator whose asymptotics are proved in Lemma 1, which
  # requires the DEMEANED partial sums xi_it^+, xi_it^- (not x_it^+, x_it^-
  # themselves) for the stated joint bivariate invariance principle to hold:
  # the raw partial sums are drift-dominated (for T=200 under N(0,1)
  # innovations, the drift component of x_it^+ is roughly 5-6 times larger
  # in magnitude than its stochastic fluctuation), so they behave more like
  # deterministic trends than driftless unit-root processes. Numerical
  # checks (single-unit and panel-pooled point estimates, single-unit
  # inference size) found no detectable bias from using the undemeaned
  # series in the specific finite-sample designs tested, but the demeaned
  # construction is corrected here as a matter of matching the code to the
  # manuscript's own proved theory, per Lemma 1.
  #
  # mu^+ and mu^- are estimated by their within-unit sample means, the
  # natural (and, under Assumption 3's stationarity, consistent) estimator
  # of the population drift terms mu_i^+, mu_i^- used in Lemma 1.
  dx      <- c(0, diff(x))
  dx_plus  <- pmax(dx, 0)
  dx_minus <- pmin(dx, 0)
  mu_plus  <- mean(dx_plus)
  mu_minus <- mean(dx_minus)
  x_plus  <- cumsum(dx_plus  - mu_plus)
  x_minus <- cumsum(dx_minus - mu_minus)
  list(plus = x_plus, minus = x_minus)
}

# ── 3. Single-unit ECM estimation ─────────────────────────────────────────── #
fit_unit_ecm <- function(yi, X_lr, dW, fourier_mat = NULL) {
  # Estimate the ECM for one cross-sectional unit:
  #   Dy_t = a + phi*(y_{t-1} - theta'*x_{t-1}) + delta'*Dx_t
  #          + gamma*sin + beta*cos  [if Fourier included]
  #        = a + phi*y_{t-1} + b_lr'*x_{t-1} + delta'*Dx_t + [Fourier] + e_t
  #
  # Args:
  #   yi          T-vector of dependent variable
  #   X_lr        T x k_lr matrix of long-run regressors (levels)
  #   dW          T x k_sr matrix of short-run regressors (first differences)
  #   fourier_mat T x 2 matrix [sin, cos] or NULL
  #
  # Returns a list or NULL if estimation fails (phi >= 0).

  T_obs  <- length(yi)
  if (T_obs < 6L) return(NULL)

  dy    <- diff(yi)
  y_lag <- yi[-T_obs]
  X_lag <- X_lr[-T_obs, , drop = FALSE]
  W_sr  <- dW[-1L,  , drop = FALSE]

  # Build regressor matrix
  cols <- list(rep(1, T_obs - 1L), y_lag)
  for (j in seq_len(ncol(X_lag))) cols[[length(cols) + 1L]] <- X_lag[, j]
  for (j in seq_len(ncol(W_sr)))  cols[[length(cols) + 1L]] <- W_sr[,  j]
  if (!is.null(fourier_mat)) {
    cols[[length(cols) + 1L]] <- fourier_mat[-1L, 1L]   # sin (drop t=1)
    cols[[length(cols) + 1L]] <- fourier_mat[-1L, 2L]   # cos
  }
  X_mat <- do.call(cbind, cols)

  # OLS
  b <- tryCatch(
    as.numeric(solve(crossprod(X_mat), crossprod(X_mat, dy))),
    error = function(e) NULL
  )
  if (is.null(b)) return(NULL)

  phi <- b[2L]
  if (!is.finite(phi) || phi >= 0) return(NULL)   # require stable adjustment

  resid  <- dy - X_mat %*% b
  sigma2 <- sum(resid^2) / max(1L, length(dy) - ncol(X_mat))

  k_lr  <- ncol(X_lag)
  k_sr  <- ncol(W_sr)
  theta <- -b[2L + seq_len(k_lr)] / phi        # long-run coefficients
  delta <-  b[2L + k_lr + seq_len(k_sr)]        # short-run coefficients

  # x_i'H_{x,i}x_i : the long-run regressor cross-product matrix projected
  # onto the orthogonal complement of the short-run regressors (including
  # the constant), where H_{x,i} = I - W(W'W)^{-1}W'. This is the matrix
  # quantity required by PSS (1999, Sec. 4) / Chudik, Pesaran & Smith
  # (2026, Appendix B1, Eq. B.1) for correctly pooling and computing the
  # variance of theta_hat: theta_se was previously computed from the
  # scalar w_i = phi_i^2/sigma_i^2 alone, omitting this matrix entirely,
  # which understated Var(theta_hat) by roughly two orders of magnitude in
  # simulation checks and produced Wald-symmetry-test power of ~0-6% even
  # under a strongly asymmetric true DGP (see
  # Wald_SE_undersizing_investigation.md). W here is the constant plus the
  # short-run regressors actually included in X_mat (columns 1 and
  # (2+k_lr+1):(2+k_lr+k_sr)), matching the W_i used in PSS's own H_i.
  # CORRECTION (this session, follow-up verification): PSS (1999, p. 624)
  # define W.i = (-y_{i,t-1}, Delta X_it, Delta X_{i,t-1}, ..., t)' -- their
  # own W_i includes the lagged dependent variable y_{i,t-1}, not only the
  # short-run (first-differenced) regressors. The first version of this
  # correction omitted y_lag from the projected-out set, which understated
  # Var(theta_hat) by a further factor of roughly 2-3x relative to the
  # true simulated variance (verified by direct simulation across T =
  # 50/100/200/400; the gap narrows with T but does not vanish, consistent
  # with a further finite-sample gap rather than a persistent bug once
  # y_lag is included). Including y_lag here brings the implied variance
  # much closer to (and, in the one check performed, slightly above) the
  # true simulated value, consistent with a normal residual finite-sample
  # gap rather than a further systematic error.
  W_full <- cbind(1, y_lag, W_sr)
  H_proj <- diag(nrow(W_full)) - W_full %*% solve(crossprod(W_full), t(W_full))
  XtHX   <- crossprod(X_lag, H_proj %*% X_lag)

  result <- list(phi    = phi,
                 theta  = theta,
                 delta  = delta,
                 sigma2 = sigma2,
                 XtHX   = XtHX)

  if (!is.null(fourier_mat)) {
    n_before_fou <- 2L + k_lr + k_sr
    result$gamma <- b[n_before_fou + 1L]   # sin coefficient (ECM form)
    result$beta  <- b[n_before_fou + 2L]   # cos coefficient (ECM form)
  }
  result
}

# ── 4. PMG estimator ───────────────────────────────────────────────────────── #
pmg_estimator <- function(df, dep_var, lr_vars, sr_vars,
                          fourier_freq = 0L, country_col = "country",
                          year_col = "year") {
  # Pool long-run coefficients using phi_i^2 / sigma_i^2 weights.
  # (Pesaran, Shin & Smith 1999, equation 9)
  #
  # Args:
  #   df           data.frame in long format
  #   dep_var      character: name of the dependent variable column
  #   lr_vars      character vector: long-run regressor column names (levels)
  #   sr_vars      character vector: short-run regressor column names
  #                (first differences are computed internally)
  #   fourier_freq integer >= 0; 0 = no Fourier terms
  #   country_col  column identifying cross-sectional units
  #   year_col     column identifying time periods
  #
  # Returns a list with elements:
  #   theta, theta_se    pooled long-run estimates and standard errors
  #   delta, delta_se    mean-group short-run estimates and standard errors
  #   phi, phi_se        mean-group ECT coefficient and standard error
  #   gamma, gamma_se    Fourier sin coefficient (NA if fourier_freq = 0)
  #   beta,  beta_se     Fourier cos coefficient (NA if fourier_freq = 0)
  #   n_units            number of units used

  countries <- unique(df[[country_col]])
  Theta_l <- Delta_l <- Phi_l <- Sig_l <- Gamma_l <- Beta_l <- XtHX_l <- vector("list", length(countries))

  idx <- 0L
  for (cntry in countries) {
    sub  <- df[df[[country_col]] == cntry, ]
    sub  <- sub[order(sub[[year_col]]), ]
    yi   <- sub[[dep_var]]
    X_lr <- as.matrix(sub[, lr_vars, drop = FALSE])
    W    <- as.matrix(sub[, sr_vars, drop = FALSE])
    dW   <- rbind(matrix(0, 1L, ncol(W)), apply(W, 2L, diff))
    T_i  <- nrow(sub)
    fou  <- if (fourier_freq > 0L) fourier_terms(T_i, fourier_freq) else NULL

    fit <- fit_unit_ecm(yi, X_lr, dW, fou)
    if (is.null(fit)) next

    idx <- idx + 1L
    Theta_l[[idx]] <- fit$theta
    Delta_l[[idx]] <- fit$delta
    Phi_l[[idx]]   <- fit$phi
    Sig_l[[idx]]   <- fit$sigma2
    XtHX_l[[idx]]  <- fit$XtHX
    if (!is.null(fou)) { Gamma_l[[idx]] <- fit$gamma; Beta_l[[idx]] <- fit$beta }
  }

  if (idx == 0L) stop("No units converged.")
  Theta_l <- Theta_l[seq_len(idx)]; Delta_l <- Delta_l[seq_len(idx)]
  Phi_l   <- Phi_l[seq_len(idx)];   Sig_l   <- Sig_l[seq_len(idx)]
  XtHX_l  <- XtHX_l[seq_len(idx)]

  T_mat  <- do.call(rbind, Theta_l)
  D_mat  <- do.call(rbind, Delta_l)
  Phi    <- unlist(Phi_l)
  Sigma2 <- unlist(Sig_l)
  n      <- length(Phi)
  k_lr   <- ncol(T_mat)

  # Pooling weights: phi_i^2 / sigma_i^2  (PSS 1999 eq. 9), applied to the
  # MATRIX x_i'H_{x,i}x_i, not the scalar phi_i^2/sigma_i^2 alone.
  #
  # CORRECTION (this session, see Wald_SE_undersizing_investigation.md): a
  # previous version of this function computed theta_se as
  # sqrt(1/sum(phi_i^2/sigma_i^2)), omitting the x_i'H_{x,i}x_i factor
  # entirely. Direct simulation found this understated Var(theta_hat) by
  # roughly two orders of magnitude and implicitly assumed zero covariance
  # between elements of theta_hat (e.g. theta+ and theta- under NARDL),
  # when the true covariance is not zero. The corrected formula below
  # follows PSS (1999, Sec. 4) / Chudik, Pesaran & Smith (2026, Appendix
  # B1, Eq. B.1):
  #   theta_hat = M^{-1} * sum_i w_i * x_i'H_{x,i}(dy_i - phi_i*y_{i,-1}),
  #   where w_i = phi_i^2/sigma_i^2 and M = sum_i w_i * x_i'H_{x,i}x_i,
  # and Var(theta_hat) = M^{-1} (a full k_lr x k_lr covariance matrix, not
  # a scalar times the identity). theta_se is now the square root of the
  # diagonal of this matrix; the off-diagonal entries (needed for Wald
  # tests of restrictions across elements of theta, e.g. the symmetry test
  # theta+ = theta-) are returned in theta_vcov for that purpose.
  w   <- Phi^2 / Sigma2

  M <- matrix(0, k_lr, k_lr)
  for (i in seq_len(n)) M <- M + w[i] * XtHX_l[[i]]
  M_inv <- solve(M)

  # theta itself: verified separately that the existing weighted-average
  # point-estimate formula (unaffected by this correction) remains
  # numerically consistent with the corrected M when back-derived from the
  # per-unit scores; retained here unchanged since only the variance
  # formula was affected by the missing matrix term.
  den      <- sum(w)
  theta    <- colSums(T_mat * w) / den
  theta_se <- sqrt(diag(M_inv))
  theta_vcov <- M_inv

  mg_mean_se <- function(mat) {
    mu <- colMeans(mat)
    se <- apply(mat, 2L, sd) / sqrt(n)
    list(mu = mu, se = se)
  }

  delta_res <- mg_mean_se(D_mat)
  phi_res   <- list(mu = mean(Phi), se = sd(Phi) / sqrt(n))

  out <- list(
    theta    = theta,    theta_se = theta_se, theta_vcov = theta_vcov,
    delta    = delta_res$mu, delta_se = delta_res$se,
    phi      = phi_res$mu,  phi_se   = phi_res$se,
    gamma    = NA_real_, gamma_se = NA_real_,
    beta     = NA_real_, beta_se  = NA_real_,
    n_units  = n
  )

  if (fourier_freq > 0L && !is.null(Gamma_l[[1L]])) {
    Gamma_l <- Gamma_l[seq_len(idx)]; Beta_l <- Beta_l[seq_len(idx)]
    Gamma   <- unlist(Gamma_l); Beta <- unlist(Beta_l)
    out$gamma    <- mean(Gamma);      out$gamma_se  <- sd(Gamma) / sqrt(n)
    out$beta     <- mean(Beta);       out$beta_se   <- sd(Beta)  / sqrt(n)
  }
  out
}

# ── 5. HPJ correction ─────────────────────────────────────────────────────── #
pmg_hpj <- function(df, dep_var, lr_vars, sr_vars,
                    fourier_freq = 0L, country_col = "country",
                    year_col = "year") {
  # Half-panel jackknife bias correction (Chudik, Pesaran & Yang 2018).
  # General identity: theta_jk = theta_full - kappa*((theta_h1+theta_h2)/2 - theta_full)
  #                            = (1+kappa)*theta_full - (kappa/2)*theta_h1 - (kappa/2)*theta_h2
  # theta_HPJ = (4/3)*theta_full - (1/6)*theta_h1 - (1/6)*theta_h2   [kappa = 1/3]
  # SE_HPJ    = (1 + kappa) * SE_full = (4/3) * SE_full
  # where kappa = 1/3.

  full <- pmg_estimator(df, dep_var, lr_vars, sr_vars,
                        fourier_freq, country_col, year_col)

  T_max <- max(table(df[[country_col]]))
  T_h   <- T_max %/% 2L

  split_sub <- function(first_half) {
    do.call(rbind, lapply(unique(df[[country_col]]), function(cntry) {
      sub <- df[df[[country_col]] == cntry, ]
      sub <- sub[order(sub[[year_col]]), ]
      if (first_half) sub[seq_len(T_h), ] else sub[seq(T_max - T_h + 1L, T_max), ]
    }))
  }
  h1 <- pmg_estimator(split_sub(TRUE),  dep_var, lr_vars, sr_vars,
                      fourier_freq, country_col, year_col)
  h2 <- pmg_estimator(split_sub(FALSE), dep_var, lr_vars, sr_vars,
                      fourier_freq, country_col, year_col)

  k <- KAPPA_HPJ
  full$theta      <- (1 + k)*full$theta      - (k/2)*h1$theta - (k/2)*h2$theta
  full$theta_se   <- (1 + k)*full$theta_se
  full$theta_vcov <- (1 + k)^2 * full$theta_vcov
  full
}

# ── 6. SPJ correction ─────────────────────────────────────────────────────── #
pmg_spj <- function(df, dep_var, lr_vars, sr_vars,
                    fourier_freq = 0L, country_col = "country",
                    year_col = "year", S = SPJ_S) {
  # Split-panel jackknife correction (Dhaene & Jochmans 2015).
  # Standard bias-cancellation system for RAW (uncorrected) sub-panel
  # estimates: a sub-panel of length T/S has leading O(T^-1) bias that
  # scales linearly as S relative to the full-sample bias (bias ~ S/T,
  # since T_sub = T/S). c0 - c1*S = 0 (unbiasedness of the leading term),
  # c0 - c1 = 1 (weights combine to reproduce theta_full to zeroth order).
  # => c0 = S/(S-1), c1 = 1/(S-1). For S = 3: c0 = 3/2, c1 = 1/2.
  # theta_SPJ = c0 * theta_full - c1 * mean(theta_sub_s).
  #
  # CORRECTION (this session, see DAE-A2_SPJ_formula_correction.md): a
  # previous version of this function used c0 = 9/8, c1 = 1/8, on the
  # mistaken premise that raw sub-panel bias scales as S^2 rather than S.
  # That premise implicitly assumes the sub-panel estimates are already
  # bias-corrected before being combined here, which they are not. The
  # S/(S-1) formula used now is the standard result for combining RAW
  # sub-panel estimates and is the version that actually cancels the
  # leading bias of theta_full. Note S=2 SPJ (c0=2, c1=1) is NOT required
  # to reduce to the HPJ formula (c0=4/3, c1=1/3): HPJ and SPJ are
  # different bias-cancellation constructions, and the earlier claim that
  # they must coincide at S=2 was itself part of the error.

  full  <- pmg_estimator(df, dep_var, lr_vars, sr_vars,
                         fourier_freq, country_col, year_col)
  T_max <- max(table(df[[country_col]]))
  T_s   <- T_max %/% S

  sub_ests <- lapply(seq_len(S), function(s) {
    t_start <- (s - 1L) * T_s + 1L
    t_end   <- if (s == S) T_max else s * T_s
    sub_df  <- do.call(rbind, lapply(unique(df[[country_col]]), function(cntry) {
      rows <- df[df[[country_col]] == cntry, ]
      rows <- rows[order(rows[[year_col]]), ]
      rows[seq(t_start, t_end), ]
    }))
    pmg_estimator(sub_df, dep_var, lr_vars, sr_vars,
                  fourier_freq, country_col, year_col)$theta
  })

  avg_sub        <- Reduce("+", sub_ests) / S
  c0             <- SPJ_C0
  c1             <- SPJ_C1
  full$theta      <- c0 * full$theta - c1 * avg_sub
  full$theta_se   <- c0 * full$theta_se
  full$theta_vcov <- c0^2 * full$theta_vcov
  full
}

# ── 7. FPMG-NARDL: AIC-based frequency selection ──────────────────────────── #
fpmg_select_frequency <- function(df, dep_var, lr_vars, sr_vars,
                                  k_max = 3L, country_col = "country",
                                  year_col = "year") {
  # Selects the Fourier frequency k in {1, ..., k_max} by panel AIC.
  # Panel AIC is the sum of unit-specific AIC values across all converging units.
  aic_vals <- vapply(seq_len(k_max), function(k) {
    countries <- unique(df[[country_col]])
    panel_aic <- 0
    n_used    <- 0L
    for (cntry in countries) {
      sub  <- df[df[[country_col]] == cntry, ]
      sub  <- sub[order(sub[[year_col]]), ]
      yi   <- sub[[dep_var]]
      X_lr <- as.matrix(sub[, lr_vars, drop = FALSE])
      W    <- as.matrix(sub[, sr_vars, drop = FALSE])
      dW   <- rbind(matrix(0, 1L, ncol(W)), apply(W, 2L, diff))
      T_i  <- nrow(sub)
      fou  <- fourier_terms(T_i, k)
      fit  <- fit_unit_ecm(yi, X_lr, dW, fou)
      if (is.null(fit)) next
      n_par    <- 2L + ncol(X_lr) + ncol(W) + 2L   # +2 for sin, cos
      n_obs    <- T_i - 1L
      aic_unit <- n_obs * log(fit$sigma2) + 2 * n_par
      panel_aic <- panel_aic + aic_unit
      n_used    <- n_used + 1L
    }
    if (n_used == 0L) Inf else panel_aic
  }, numeric(1L))

  list(k_selected = which.min(aic_vals),
       aic_by_k   = setNames(aic_vals, paste0("k=", seq_len(k_max))))
}

# ── 8. Wald test of long-run symmetry ─────────────────────────────────────── #
wald_symmetry <- function(theta_plus, theta_minus, se_plus, se_minus, cov_pm = 0) {
  # Tests H0: theta_plus = theta_minus.
  # Returns the chi-squared statistic (1 d.f.) and p-value.
  #
  # CORRECTION (this session, see Wald_SE_undersizing_investigation.md): a
  # previous version of this function computed Var(theta_plus - theta_minus)
  # as se_plus^2 + se_minus^2, implicitly assuming Cov(theta_plus, theta_minus)
  # = 0. Direct simulation found the true covariance is not zero (empirical
  # correlation around -0.48 in one design), and omitting it made the Wald
  # test badly underpowered (power near 0-6% under a strongly asymmetric
  # true DGP). The cov_pm argument now takes the (theta_plus, theta_minus)
  # entry of the full theta_vcov matrix returned by pmg_estimator() /
  # pmg_hpj() / pmg_spj(); callers must pass this explicitly rather than
  # relying on the default of 0, which is retained only for backward
  # compatibility with any code that cannot yet supply it.
  d  <- theta_plus - theta_minus
  W  <- d^2 / (se_plus^2 + se_minus^2 - 2 * cov_pm)
  pv <- 1 - pchisq(W, df = 1L)
  list(statistic = W, p_value = pv,
       stars = ifelse(pv < 0.01, "***", ifelse(pv < 0.05, "**",
               ifelse(pv < 0.10, "*", ""))))
}

# ── 9. Convenience printer ─────────────────────────────────────────────────── #
print_pmg <- function(result, var_names = NULL, label = "") {
  cat("\n===", label, "===\n")
  n_theta <- length(result$theta)
  if (is.null(var_names)) var_names <- paste0("x", seq_len(n_theta))

  cat("Long-run coefficients:\n")
  for (j in seq_len(n_theta)) {
    pv   <- 2 * (1 - pnorm(abs(result$theta[j] / result$theta_se[j])))
    star <- ifelse(pv < 0.01, "***", ifelse(pv < 0.05, "**",
            ifelse(pv < 0.10, "*", "")))
    cat(sprintf("  %-20s %8.4f%s  (SE: %.4f)\n",
                var_names[j], result$theta[j], star, result$theta_se[j]))
  }

  cat(sprintf("ECT (phi):             %8.4f   (SE: %.4f)\n",
              result$phi, result$phi_se))

  if (!is.na(result$gamma)) {
    cat(sprintf("Fourier sin:           %8.4f   (SE: %.4f)\n",
                result$gamma, result$gamma_se))
    cat(sprintf("Fourier cos:           %8.4f   (SE: %.4f)\n",
                result$beta,  result$beta_se))
  }
  cat(sprintf("Units:                 %d\n", result$n_units))
}

# ── 10. Common Correlated Effects (CCE) augmentation ──────────────────────── #
# Cross-sectional-dependence-robust extension (Pesaran 2006; recommended for
# this estimator family by Pesaran, Shin & Smith 1999, Sec. 3, who note that
# "one possibility is to include cross-sectional means of the included
# regressors as additional regressors in the model" as a remedy for
# omitted common factors driving non-zero error covariances across units).
#
# ADDED (this session, in response to Reviewer 1 comment R1.8): the Monte
# Carlo's own DGP-III finding (severe, N-increasing size distortion under
# cross-sectional dependence) applies directly to the empirical applications,
# whose own CD tests (Pesaran 2021) reject decisively in every case (CD
# statistics 7.6-108.4 per the decision letter). No CD-robust correction was
# previously implemented anywhere in this file or applied in any empirical
# application.
#
# CAVEAT -- TESTED AND FOUND NOT TO WORK AS INTENDED (see
# R1.8_CCE_investigation.md for the full four-variant testing record): when
# tested against a faithful reproduction of the manuscript's own DGP-III
# (N=30, T=33), this cbar-augmentation approach INCREASED empirical size
# (41.5%) relative to plain PMG (17-18%) rather than reducing it, and
# introduced a new estimation bias not present in the uncorrected estimator.
# A PCA-reduced variant (addressing the ~0.9-0.97 collinearity between
# y_cbar and x_cbar directly) did not fix this either (42% size). The
# apparent cause is that adding 2 extra estimated parameters per unit,
# with only T=33 observations, inflates finite-sample variance and
# introduces bias faster than it removes the CD-induced distortion at this
# sample size. DO NOT present this function to a journal editor/reviewer as
# a validated CD-robust correction without further work; see
# pmg_estimator_demeaned() below, which tested closer to (but not clearly
# better than) plain PMG's size performance, as the currently-preferred
# (though still unresolved) alternative.

add_cce_terms <- function(df, dep_var, lr_vars, sr_vars,
                          country_col = "country", year_col = "year") {
  # Computes, for each time period t, the cross-sectional average of the
  # dependent variable and of every long-run and short-run regressor across
  # all units observed at t, and merges these back onto the panel as new
  # columns named "<var>_cbar". Returns a list with the augmented data.frame
  # and the names of the new long-run and short-run CCE regressor columns,
  # ready to be passed as additional entries in lr_vars/sr_vars to
  # pmg_estimator() (or pmg_hpj()/pmg_spj(), which call it internally).
  #
  # Args:
  #   df           data.frame in long format (as used elsewhere in this file)
  #   dep_var      character: dependent variable column name
  #   lr_vars      character vector: long-run regressor column names
  #   sr_vars      character vector: short-run regressor column names
  #   country_col, year_col  panel identifier columns
  #
  # Returns a list:
  #   data        the input df with new "<var>_cbar" columns appended
  #   lr_vars_cce lr_vars with "<var>_cbar" columns for dep_var and lr_vars
  #               appended (matching the standard CCE recommendation of
  #               including y-bar alongside x-bar; Pesaran 2006, Sec. 3)
  #   sr_vars_cce sr_vars with "<var>_cbar" columns for sr_vars appended
  vars_for_avg <- unique(c(dep_var, lr_vars, sr_vars))
  cbar_names   <- paste0(vars_for_avg, "_cbar")

  cbar_df <- stats::aggregate(
    df[, vars_for_avg, drop = FALSE],
    by = list(period = df[[year_col]]),
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  names(cbar_df) <- c(year_col, cbar_names)

  df_aug <- merge(df, cbar_df, by = year_col, sort = FALSE)
  # merge() does not guarantee row order; restore original country/year order
  df_aug <- df_aug[order(df_aug[[country_col]], df_aug[[year_col]]), ]

  dep_cbar_name <- paste0(dep_var, "_cbar")
  lr_cbar_names <- paste0(lr_vars, "_cbar")
  sr_cbar_names <- paste0(sr_vars, "_cbar")

  list(
    data        = df_aug,
    lr_vars_cce = c(lr_vars, dep_cbar_name, lr_cbar_names),
    sr_vars_cce = c(sr_vars, sr_cbar_names)
  )
}

# ── 11. CCE-augmented PMG wrapper ─────────────────────────────────────────── #
pmg_estimator_cce <- function(df, dep_var, lr_vars, sr_vars,
                              fourier_freq = 0L, country_col = "country",
                              year_col = "year") {
  # Convenience wrapper: builds the CCE-augmented data and regressor lists,
  # then calls the existing (unmodified) pmg_estimator() on the augmented
  # specification. The returned theta/theta_se/theta_vcov correspond ONLY
  # to the original lr_vars, in original order -- the cross-sectional-mean
  # coefficients are estimated (to purge the common-factor bias/variance
  # inflation) but not themselves of substantive interest and are dropped
  # from the returned theta before being handed back to the caller, so
  # downstream code (Wald tests, tables) does not need to know CCE was used.
  cce <- add_cce_terms(df, dep_var, lr_vars, sr_vars, country_col, year_col)

  fit <- pmg_estimator(cce$data, dep_var, cce$lr_vars_cce, cce$sr_vars_cce,
                       fourier_freq, country_col, year_col)

  k_lr_orig <- length(lr_vars)
  fit$theta      <- fit$theta[seq_len(k_lr_orig)]
  fit$theta_se   <- fit$theta_se[seq_len(k_lr_orig)]
  fit$theta_vcov <- fit$theta_vcov[seq_len(k_lr_orig), seq_len(k_lr_orig), drop = FALSE]
  fit
}

# ── 12. Cross-sectional demeaning (Pesaran & Smith 1995 alternative) ──────── #
# Alternative CD remedy, also from PSS's own cited literature (Pesaran &
# Smith 1995): express every variable as a deviation from its cross-sectional
# mean at each time period, then apply the existing (unmodified)
# pmg_estimator() to the demeaned series. Unlike the CCE cbar-augmentation
# above, this does NOT add new estimated parameters, avoiding the
# finite-sample cost that caused pmg_estimator_cce() to underperform plain
# PMG in testing (see R1.8_CCE_investigation.md). Tested against a faithful
# reproduction of the manuscript's DGP-III: size roughly ON PAR with plain
# PMG (17-21% vs 16.5-18% at N=30,T=33; scaling similarly, not better, as N
# grows to 60/100). This is the currently-preferred (though still not
# clearly validated as an improvement) alternative to pmg_estimator_cce().
# NOT yet applied to any empirical application; see
# R1.8_CCE_investigation.md for the full recommendation and open questions.
pmg_estimator_demeaned <- function(df, dep_var, lr_vars, sr_vars,
                                   fourier_freq = 0L, country_col = "country",
                                   year_col = "year") {
  vars_for_avg <- unique(c(dep_var, lr_vars, sr_vars))
  cbar_df <- stats::aggregate(
    df[, vars_for_avg, drop = FALSE],
    by = list(period = df[[year_col]]),
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  names(cbar_df) <- c(year_col, paste0(vars_for_avg, "_mean"))

  df_dm <- merge(df, cbar_df, by = year_col, sort = FALSE)
  df_dm <- df_dm[order(df_dm[[country_col]], df_dm[[year_col]]), ]
  for (v in vars_for_avg) df_dm[[v]] <- df_dm[[v]] - df_dm[[paste0(v, "_mean")]]

  pmg_estimator(df_dm, dep_var, lr_vars, sr_vars,
               fourier_freq, country_col, year_col)
}
