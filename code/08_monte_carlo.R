################################################################################
# 04_monte_carlo.R
#
# Monte Carlo simulation: finite-sample performance of PMG-ARDL, PMG-NARDL,
# and FPMG-NARDL estimators with HPJ and SPJ bias corrections.
#
# Three exercises, each over the full 25-cell (N, T) grid.
#
# EXERCISE 1 — PMG-ARDL (symmetric cointegration)
#   Estimators: PMG, HPJ-PMG, SPJ-PMG
#   Metrics:    Bias, RMSE, empirical Size (H0: theta=1.0 at 5% nominal),
#               empirical Power (H0: theta=0.5)
#
# EXERCISE 2 — PMG-NARDL (asymmetric cointegration)
#   Estimators: PMG-NARDL, HPJ-PMG-NARDL, SPJ-PMG-NARDL
#   Metrics:    Bias_Plus, Bias_Minus, RMSE_Plus, RMSE_Minus,
#               Wald_Power (Wald test of H0: theta+ = theta-; DGP has theta+
#               != theta- so this measures power, not size). Var(theta_plus -
#               theta_minus) is computed as se_plus^2 + se_minus^2 - 2*cov_pm,
#               with cov_pm taken from the (theta_plus, theta_minus) entry of
#               each replication's theta_vcov matrix, consistent with the
#               cov_pm fix already applied to wald_symmetry() and the three
#               replicate_*.R scripts (see
#               Wald_SE_undersizing_investigation.md). Prior to this fix, the
#               Wald statistic here assumed zero covariance, which the same
#               investigation found to be false (empirical correlation around
#               -0.48 in one design).
#
# EXERCISE 3 — FPMG-NARDL (Fourier-augmented asymmetric cointegration)
#   Estimators: HPJ-PMG-NARDL (no Fourier) vs FPMG-NARDL (AIC-selected k)
#   Metrics:    Bias, RMSE for both; AIC frequency selection proportions
#
# DGP parameters:
#   EX 1: theta_0 = 1.0 (symmetric)
#   EX 2: theta_plus_0 = 1.2, theta_minus_0 = 0.8
#   EX 3: same as EX 2 plus a Fourier intercept break in the DGP
#          (gamma_true = 0.05, beta_true = -0.03, k_true = 1)
#   All: phi_i in {-0.2, -0.3, -0.4, -0.5, -0.6} (cycled)
#        gamma_i in {0.4, 0.45, 0.5, 0.55, 0.6}  (cycled)
#        sigma_i^2 ~ Uniform(0.5, 1.5)
#        x_it = I(1) random walk; burn-in = 50 observations
#
# N x T grid: {40, 50, 100, 150, 200} x {40, 50, 100, 150, 200} = 25 cells
#
# Recommended replications:
#   R_ARDL  = 1000, R_NARDL = 1000, R_FPMG = 300
#   Quick test: set all to 100
#
# Output:
#   output/mc_ardl_results.csv
#   output/mc_nardl_results.csv
#   output/mc_fpmg_results.csv
#
# Dependency: 01_estimation_core.R
################################################################################

# ── Auto-detect this script's folder (RStudio only) ─────────────────────── #
# Always run first so relative paths (source(), read.csv(), write.csv(),
# dir.create("output")) resolve correctly regardless of the current working
# directory RStudio happened to start in.
# Working directory must be the repository root (see README).
# ── User settings ─────────────────────────────────────────────────────────── #
AUTO_SOURCE  <- TRUE    # source 01_estimation_core.R automatically
USE_PARALLEL <- FALSE   # set TRUE to use parallel::mclapply (Unix/macOS only)
N_CORES      <- 4L      # cores to use if USE_PARALLEL = TRUE

SEED_MC      <- 42L     # global seed; each replication uses a derived seed

R_ARDL  <- 1000L        # replications for EX 1 (set to 100 for quick test)
R_NARDL <- 1000L        # replications for EX 2
R_FPMG  <-  300L        # replications for EX 3 (FPMG is heavier)

# ── DGP true values ────────────────────────────────────────────────────────── #
THETA_0       <- 1.0    # EX 1
THETA_PLUS_0  <- 1.2    # EX 2, 3
THETA_MINUS_0 <- 0.8    # EX 2, 3
GAMMA_TRUE    <- 0.05   # EX 3 Fourier sin coefficient in DGP intercept
BETA_TRUE     <- -0.03  # EX 3 Fourier cos coefficient in DGP intercept
K_TRUE        <- 1L     # EX 3 true Fourier frequency

PHI_CYCLE    <- c(-0.2, -0.3, -0.4, -0.5, -0.6)
GAMMA_CYCLE  <- c( 0.4,  0.45, 0.5,  0.55, 0.6)
BURN_IN      <- 50L
ALPHA_LEVEL  <- 0.05
Z_CRIT       <- qnorm(1 - ALPHA_LEVEL / 2)
CHI_CRIT     <- qchisq(1 - ALPHA_LEVEL, df = 1L)

# ── (N, T) grid ────────────────────────────────────────────────────────────── #
N_VALS <- c(40L, 50L, 100L, 150L, 200L)
T_VALS <- c(40L, 50L, 100L, 150L, 200L)
GRID   <- expand.grid(N = N_VALS, T = T_VALS)   # 25 rows

# ── Source estimation functions ────────────────────────────────────────────── #
# NOTE: works whether 01_estimation_core.R sits in an R/ subfolder (original
# repo layout) or in the same flat folder as this script (this standalone
# bundle). Set your working directory to this script's folder before running.
if (AUTO_SOURCE) {
  core_path <- if (file.exists("R/01_estimation_core.R")) {
    "R/01_estimation_core.R"
  } else {
    "01_estimation_core.R"
  }
  source(core_path)
}
if (!dir.exists("output")) dir.create("output")

################################################################################
# A. Data-generating processes
################################################################################

dgp_ardl <- function(N, T_obs, theta_true, seed) {
  set.seed(seed)
  T_tot <- T_obs + BURN_IN
  rows  <- vector("list", N)
  for (i in seq_len(N)) {
    phi_i <- PHI_CYCLE[(i-1L) %% 5L + 1L]
    gam_i <- GAMMA_CYCLE[(i-1L) %% 5L + 1L]
    sig_i <- sqrt(runif(1L, 0.5, 1.5))
    v <- rnorm(T_tot); x <- cumsum(v); e <- rnorm(T_tot, sd = sig_i)
    y <- numeric(T_tot)
    for (t in 2L:T_tot)
      y[t] <- y[t-1L] + phi_i*(y[t-1L] - theta_true*x[t-1L]) + gam_i*v[t] + e[t]
    rows[[i]] <- data.frame(country = paste0("i",i), year = seq_len(T_obs),
                            y = tail(y,T_obs), x = tail(x,T_obs))
  }
  do.call(rbind, rows)
}


# ── A2. DGP-II: near-unit-root adjustment speeds (Table 1, Panel B) ──────── #
# Added this session to complete the Table 1 re-run: DGP-II was previously
# only implemented in an EARLIER version of this file (now superseded) whose
# Panel B/C numbers currently sit, unverified, in the manuscript's Table 1.
# Faithfully reproduces the manuscript's own stated design (Section 4):
# baseline phi_i cycle replaced by the near-unit-root set
# phi_i in {-0.05,-0.10,-0.15,-0.20,-0.25}, error structure otherwise
# unchanged (homoscedastic, no common factor) -- i.e. identical to
# dgp_ardl() except for PHI_CYCLE_DGP2 replacing PHI_CYCLE.
PHI_CYCLE_DGP2 <- c(-0.05, -0.10, -0.15, -0.20, -0.25)

dgp_ardl2 <- function(N, T_obs, theta_true, seed) {
  set.seed(seed)
  T_tot <- T_obs + BURN_IN
  rows  <- vector("list", N)
  for (i in seq_len(N)) {
    phi_i <- PHI_CYCLE_DGP2[(i-1L) %% 5L + 1L]
    gam_i <- GAMMA_CYCLE[(i-1L) %% 5L + 1L]
    sig_i <- sqrt(runif(1L, 0.5, 1.5))
    v <- rnorm(T_tot); x <- cumsum(v); e <- rnorm(T_tot, sd = sig_i)
    y <- numeric(T_tot)
    for (t in 2L:T_tot)
      y[t] <- y[t-1L] + phi_i*(y[t-1L] - theta_true*x[t-1L]) + gam_i*v[t] + e[t]
    rows[[i]] <- data.frame(country = paste0("i",i), year = seq_len(T_obs),
                            y = tail(y,T_obs), x = tail(x,T_obs))
  }
  do.call(rbind, rows)
}

# ── A3. DGP-III: cross-sectional dependence via a single common factor ────── #
# (Table 1, Panel C). Baseline PHI_CYCLE restored (per the manuscript's own
# statement that DGP-III "restores the baseline adjustment speeds"); error
# term follows epsilon_it = lambda_i*f_t + v_it, f_t ~ NID(0,1),
# lambda_i ~ U[-1,1], v_it ~ NID(0,1), exactly as stated in Section 4. This
# is the SAME specification already faithfully reproduced and validated
# during this session's R1.8 CCE investigation (confirmed there to
# reproduce the manuscript's own qualitative size-distortion pattern:
# size rising with N, holding T fixed).
dgp_ardl3 <- function(N, T_obs, theta_true, seed) {
  set.seed(seed)
  T_tot <- T_obs + BURN_IN
  f_t   <- rnorm(T_tot)  # common factor, stationary NID(0,1), per Section 4
  rows  <- vector("list", N)
  for (i in seq_len(N)) {
    phi_i    <- PHI_CYCLE[(i-1L) %% 5L + 1L]   # baseline speeds restored
    gam_i    <- GAMMA_CYCLE[(i-1L) %% 5L + 1L]
    lambda_i <- runif(1L, -1, 1)                # U[-1,1] factor loading
    v <- rnorm(T_tot); x <- cumsum(v)
    e <- lambda_i * f_t + rnorm(T_tot)           # v_it ~ NID(0,1), unit variance
    y <- numeric(T_tot)
    for (t in 2L:T_tot)
      y[t] <- y[t-1L] + phi_i*(y[t-1L] - theta_true*x[t-1L]) + gam_i*v[t] + e[t]
    rows[[i]] <- data.frame(country = paste0("i",i), year = seq_len(T_obs),
                            y = tail(y,T_obs), x = tail(x,T_obs))
  }
  do.call(rbind, rows)
}

# ── B2/B3. sim_ardl2 / sim_ardl3: run the existing estimator machinery ───── #
# against the new DGP-II/DGP-III generators. Structurally IDENTICAL to
# sim_ardl() (EX 1) -- same single-pass mat structure, same f() closure,
# same Power convention (H0: theta = 0.5) -- only the DGP call, RNG stream
# offset (to keep replications independent of EX 1's stream), and output
# file differ.
sim_ardl2 <- function(N, T_obs, R) {
  mat <- matrix(NA_real_, R, 6L)
  for (r in seq_len(R)) {
    pan <- dgp_ardl2(N, T_obs, THETA_0, seed = SEED_MC*3000L + r)
    pmg <- tryCatch(pmg_estimator(pan,"y","x","x"), error=function(e)NULL)
    hpj <- tryCatch(pmg_hpj(pan,     "y","x","x"), error=function(e)NULL)
    spj <- tryCatch(pmg_spj(pan,     "y","x","x"), error=function(e)NULL)
    if (is.null(pmg)||is.null(hpj)||is.null(spj)) next
    mat[r,] <- c(pmg$theta, hpj$theta, spj$theta,
                 pmg$theta_se, hpj$theta_se, spj$theta_se)
  }
  ok <- which(complete.cases(mat)); m <- mat[ok,,drop=FALSE]
  if (!nrow(m)) return(NULL)
  f <- function(j) {
    th <- m[,j]; se <- m[,j+3L]
    c(Bias  = mean(th-THETA_0),
      RMSE  = sqrt(mean((th-THETA_0)^2)),
      Size  = mean(abs((th-THETA_0)/se) > Z_CRIT)*100,
      Power = mean(abs((th-0.5)/se)     > Z_CRIT)*100)
  }
  p <- f(1L); h <- f(2L); s <- f(3L)
  data.frame(N=N, T=T_obs,
    Bias_PMG=p["Bias"], RMSE_PMG=p["RMSE"], Size_PMG=p["Size"], Pow_PMG=p["Power"],
    Bias_HPJ=h["Bias"], RMSE_HPJ=h["RMSE"], Size_HPJ=h["Size"], Pow_HPJ=h["Power"],
    Bias_SPJ=s["Bias"], RMSE_SPJ=s["RMSE"], Size_SPJ=s["Size"], Pow_SPJ=s["Power"],
    row.names=NULL)
}

sim_ardl3 <- function(N, T_obs, R) {
  mat <- matrix(NA_real_, R, 6L)
  for (r in seq_len(R)) {
    pan <- dgp_ardl3(N, T_obs, THETA_0, seed = SEED_MC*4000L + r)
    pmg <- tryCatch(pmg_estimator(pan,"y","x","x"), error=function(e)NULL)
    hpj <- tryCatch(pmg_hpj(pan,     "y","x","x"), error=function(e)NULL)
    spj <- tryCatch(pmg_spj(pan,     "y","x","x"), error=function(e)NULL)
    if (is.null(pmg)||is.null(hpj)||is.null(spj)) next
    mat[r,] <- c(pmg$theta, hpj$theta, spj$theta,
                 pmg$theta_se, hpj$theta_se, spj$theta_se)
  }
  ok <- which(complete.cases(mat)); m <- mat[ok,,drop=FALSE]
  if (!nrow(m)) return(NULL)
  f <- function(j) {
    th <- m[,j]; se <- m[,j+3L]
    c(Bias  = mean(th-THETA_0),
      RMSE  = sqrt(mean((th-THETA_0)^2)),
      Size  = mean(abs((th-THETA_0)/se) > Z_CRIT)*100,
      Power = mean(abs((th-0.5)/se)     > Z_CRIT)*100)
  }
  p <- f(1L); h <- f(2L); s <- f(3L)
  data.frame(N=N, T=T_obs,
    Bias_PMG=p["Bias"], RMSE_PMG=p["RMSE"], Size_PMG=p["Size"], Pow_PMG=p["Power"],
    Bias_HPJ=h["Bias"], RMSE_HPJ=h["RMSE"], Size_HPJ=h["Size"], Pow_HPJ=h["Power"],
    Bias_SPJ=s["Bias"], RMSE_SPJ=s["RMSE"], Size_SPJ=s["Size"], Pow_SPJ=s["Power"],
    row.names=NULL)
}

dgp_nardl <- function(N, T_obs, tp, tm, seed) {
  set.seed(seed)
  T_tot <- T_obs + BURN_IN
  rows  <- vector("list", N)
  for (i in seq_len(N)) {
    phi_i <- PHI_CYCLE[(i-1L) %% 5L + 1L]
    gam_i <- GAMMA_CYCLE[(i-1L) %% 5L + 1L]
    sig_i <- sqrt(runif(1L, 0.5, 1.5))
    v  <- rnorm(T_tot); x <- cumsum(v)
    dx <- c(0, diff(x)); dx_p <- pmax(dx,0); dx_m <- pmin(dx,0)
    # Demeaned per Lemma 1 (Appendix A) / partial_sums() correction, DAE-A4:
    xp <- cumsum(dx_p - mean(dx_p)); xm <- cumsum(dx_m - mean(dx_m))
    e  <- rnorm(T_tot, sd = sig_i); y <- numeric(T_tot)
    for (t in 2L:T_tot)
      y[t] <- y[t-1L] + phi_i*(y[t-1L] - tp*xp[t-1L] - tm*xm[t-1L]) +
              gam_i*v[t] + e[t]
    rows[[i]] <- data.frame(country = paste0("i",i), year = seq_len(T_obs),
                            y  = tail(y,T_obs),  x  = tail(x,T_obs),
                            xp = tail(xp,T_obs), xm = tail(xm,T_obs))
  }
  do.call(rbind, rows)
}

dgp_fpmg <- function(N, T_obs, tp, tm, gam_fou, bet_fou, k_fou, seed) {
  set.seed(seed)
  T_tot <- T_obs + BURN_IN
  rows  <- vector("list", N)
  tseq  <- seq_len(T_tot)
  sin_t <- sin(2*pi*k_fou*tseq/T_tot)
  cos_t <- cos(2*pi*k_fou*tseq/T_tot)
  for (i in seq_len(N)) {
    phi_i <- PHI_CYCLE[(i-1L) %% 5L + 1L]
    gam_i <- GAMMA_CYCLE[(i-1L) %% 5L + 1L]
    sig_i <- sqrt(runif(1L, 0.5, 1.5))
    v  <- rnorm(T_tot); x <- cumsum(v)
    dx <- c(0, diff(x)); dx_p <- pmax(dx,0); dx_m <- pmin(dx,0)
    # Demeaned per Lemma 1 (Appendix A) / partial_sums() correction, DAE-A4:
    xp <- cumsum(dx_p - mean(dx_p)); xm <- cumsum(dx_m - mean(dx_m))
    e  <- rnorm(T_tot, sd = sig_i); y <- numeric(T_tot)
    for (t in 2L:T_tot)
      y[t] <- y[t-1L] +
              phi_i*(y[t-1L] - tp*xp[t-1L] - tm*xm[t-1L]) +
              gam_fou*sin_t[t] + bet_fou*cos_t[t] +
              gam_i*v[t] + e[t]
    rows[[i]] <- data.frame(country = paste0("i",i), year = seq_len(T_obs),
                            y  = tail(y,T_obs),  x  = tail(x,T_obs),
                            xp = tail(xp,T_obs), xm = tail(xm,T_obs))
  }
  do.call(rbind, rows)
}

################################################################################
# B. Cell simulation functions (one row of results per call)
################################################################################

# ── EX 1: PMG-ARDL ────────────────────────────────────────────────────────── #
sim_ardl <- function(N, T_obs, R) {
  mat <- matrix(NA_real_, R, 6L)   # theta & se for PMG/HPJ/SPJ
  for (r in seq_len(R)) {
    pan <- dgp_ardl(N, T_obs, THETA_0, seed = SEED_MC*1000L + r)
    pmg <- tryCatch(pmg_estimator(pan,"y","x","x"), error=function(e)NULL)
    hpj <- tryCatch(pmg_hpj(pan,     "y","x","x"), error=function(e)NULL)
    spj <- tryCatch(pmg_spj(pan,     "y","x","x"), error=function(e)NULL)
    if (is.null(pmg)||is.null(hpj)||is.null(spj)) next
    mat[r,] <- c(pmg$theta, hpj$theta, spj$theta,
                 pmg$theta_se, hpj$theta_se, spj$theta_se)
  }
  ok <- which(complete.cases(mat)); m <- mat[ok,,drop=FALSE]
  if (!nrow(m)) return(NULL)
  f <- function(j) {
    th <- m[,j]; se <- m[,j+3L]
    c(Bias  = mean(th-THETA_0),
      RMSE  = sqrt(mean((th-THETA_0)^2)),
      Size  = mean(abs((th-THETA_0)/se) > Z_CRIT)*100,
      Power = mean(abs((th-0.5)/se)     > Z_CRIT)*100)
  }
  p <- f(1L); h <- f(2L); s <- f(3L)
  data.frame(N=N, T=T_obs,
    Bias_PMG=p["Bias"], RMSE_PMG=p["RMSE"], Size_PMG=p["Size"], Pow_PMG=p["Power"],
    Bias_HPJ=h["Bias"], RMSE_HPJ=h["RMSE"], Size_HPJ=h["Size"], Pow_HPJ=h["Power"],
    Bias_SPJ=s["Bias"], RMSE_SPJ=s["RMSE"], Size_SPJ=s["Size"], Pow_SPJ=s["Power"],
    row.names=NULL)
}

# ── EX 2: PMG-NARDL ───────────────────────────────────────────────────────── #
sim_nardl <- function(N, T_obs, R) {
  lr <- c("xp","xm"); sr <- c("xp","xm")
  # cols: tp,tm,se_p,se_m,cov_pm for PMG / HPJ / SPJ (15 cols total)
  #
  # CORRECTION (this session, mirrors the cov_pm fix already applied in
  # 02/03/05_replicate_*.R via wald_symmetry()'s cov_pm argument,
  # see Wald_SE_undersizing_investigation.md): a previous version of this
  # function computed the Wald statistic as (tp-tm)^2/(sp^2+sm^2), implicitly
  # assuming Cov(theta_plus, theta_minus) = 0. This is now corrected by
  # storing the (theta_plus, theta_minus) entry of each replication's
  # theta_vcov matrix (returned by pmg_estimator()/pmg_hpj()/pmg_spj()) and
  # passing it through to the Wald construction below, exactly as the three
  # replication scripts already do via cov_pm = <result>$theta_vcov[1,2].
  mat <- matrix(NA_real_, R, 15L)
  for (r in seq_len(R)) {
    pan <- dgp_nardl(N, T_obs, THETA_PLUS_0, THETA_MINUS_0,
                     seed = SEED_MC*2000L + r)
    pmg <- tryCatch(pmg_estimator(pan,"y",lr,sr), error=function(e)NULL)
    hpj <- tryCatch(pmg_hpj(pan,     "y",lr,sr), error=function(e)NULL)
    spj <- tryCatch(pmg_spj(pan,     "y",lr,sr), error=function(e)NULL)
    if (is.null(pmg)||is.null(hpj)||is.null(spj)) next
    mat[r,] <- c(pmg$theta[1], pmg$theta[2],
                 hpj$theta[1], hpj$theta[2],
                 spj$theta[1], spj$theta[2],
                 pmg$theta_se[1], pmg$theta_se[2],
                 hpj$theta_se[1], hpj$theta_se[2],
                 spj$theta_se[1], spj$theta_se[2],
                 pmg$theta_vcov[1,2],
                 hpj$theta_vcov[1,2],
                 spj$theta_vcov[1,2])
  }
  ok <- which(complete.cases(mat)); m <- mat[ok,,drop=FALSE]
  if (!nrow(m)) return(NULL)
  f <- function(jp,jm,jsp,jsm,jcov) {
    tp <- m[,jp]; tm <- m[,jm]; sp <- m[,jsp]; sm <- m[,jsm]; cpm <- m[,jcov]
    W  <- (tp-tm)^2 / (sp^2+sm^2-2*cpm)
    c(Bias_Plus  = mean(tp-THETA_PLUS_0),
      Bias_Minus = mean(tm-THETA_MINUS_0),
      RMSE_Plus  = sqrt(mean((tp-THETA_PLUS_0)^2)),
      RMSE_Minus = sqrt(mean((tm-THETA_MINUS_0)^2)),
      Wald_Power = mean(W > CHI_CRIT)*100)
  }
  p <- f(1,2,7, 8, 13)
  h <- f(3,4,9, 10,14)
  s <- f(5,6,11,12,15)
  data.frame(N=N, T=T_obs,
    Bias_Plus_PMG=p["Bias_Plus"], Bias_Minus_PMG=p["Bias_Minus"],
    RMSE_Plus_PMG=p["RMSE_Plus"], RMSE_Minus_PMG=p["RMSE_Minus"],
    Wald_Power_PMG=p["Wald_Power"],
    Bias_Plus_HPJ=h["Bias_Plus"], Bias_Minus_HPJ=h["Bias_Minus"],
    RMSE_Plus_HPJ=h["RMSE_Plus"], RMSE_Minus_HPJ=h["RMSE_Minus"],
    Wald_Power_HPJ=h["Wald_Power"],
    Bias_Plus_SPJ=s["Bias_Plus"], Bias_Minus_SPJ=s["Bias_Minus"],
    RMSE_Plus_SPJ=s["RMSE_Plus"], RMSE_Minus_SPJ=s["RMSE_Minus"],
    Wald_Power_SPJ=s["Wald_Power"],
    row.names=NULL)
}

# ── EX 3: FPMG-NARDL ──────────────────────────────────────────────────────── #
sim_fpmg <- function(N, T_obs, R) {
  lr <- c("xp","xm"); sr <- c("xp","xm")
  mat_base <- matrix(NA_real_, R, 4L)   # HPJ-NARDL (no Fourier): tp,tm,sep,sem
  mat_fpmg <- matrix(NA_real_, R, 5L)   # FPMG: tp,tm,sep,sem,k_selected
  k_counts <- integer(3L)

  for (r in seq_len(R)) {
    pan <- dgp_fpmg(N, T_obs, THETA_PLUS_0, THETA_MINUS_0,
                   GAMMA_TRUE, BETA_TRUE, K_TRUE,
                   seed = SEED_MC*3000L + r)
    # Baseline: HPJ-NARDL without Fourier
    base <- tryCatch(pmg_hpj(pan,"y",lr,sr), error=function(e)NULL)
    if (!is.null(base))
      mat_base[r,] <- c(base$theta[1], base$theta[2],
                        base$theta_se[1], base$theta_se[2])
    # FPMG: AIC frequency selection then estimate
    sel <- tryCatch(fpmg_select_frequency(pan,"y",lr,sr,k_max=3L),
                    error=function(e)NULL)
    if (!is.null(sel)) {
      k <- sel$k_selected; k_counts[k] <- k_counts[k] + 1L
      est <- tryCatch(pmg_estimator(pan,"y",lr,sr,fourier_freq=k),
                      error=function(e)NULL)
      if (!is.null(est))
        mat_fpmg[r,] <- c(est$theta[1], est$theta[2],
                          est$theta_se[1], est$theta_se[2], k)
    }
  }

  ok_b <- which(complete.cases(mat_base))
  ok_f <- which(complete.cases(mat_fpmg))
  if (!length(ok_b) || !length(ok_f)) return(NULL)

  mb <- mat_base[ok_b,,drop=FALSE]; mf <- mat_fpmg[ok_f,,drop=FALSE]
  bias_rmse <- function(m, tp0, tm0) {
    c(Bias_Plus  = mean(m[,1]-tp0), Bias_Minus = mean(m[,2]-tm0),
      RMSE_Plus  = sqrt(mean((m[,1]-tp0)^2)),
      RMSE_Minus = sqrt(mean((m[,2]-tm0)^2)))
  }
  rb <- bias_rmse(mb, THETA_PLUS_0, THETA_MINUS_0)
  rf <- bias_rmse(mf, THETA_PLUS_0, THETA_MINUS_0)
  n_sel <- sum(k_counts)
  kp <- if (n_sel>0) k_counts/n_sel*100 else rep(NA_real_,3)

  data.frame(N=N, T=T_obs,
    Bias_Plus_NoFou=rb["Bias_Plus"], Bias_Minus_NoFou=rb["Bias_Minus"],
    RMSE_Plus_NoFou=rb["RMSE_Plus"], RMSE_Minus_NoFou=rb["RMSE_Minus"],
    Bias_Plus_FPMG =rf["Bias_Plus"], Bias_Minus_FPMG =rf["Bias_Minus"],
    RMSE_Plus_FPMG =rf["RMSE_Plus"], RMSE_Minus_FPMG =rf["RMSE_Minus"],
    k1_pct=kp[1], k2_pct=kp[2], k3_pct=kp[3],
    Mean_k=if(n_sel>0) weighted.mean(1:3,k_counts) else NA_real_,
    row.names=NULL)
}

################################################################################
# C. Run the grid for each exercise
################################################################################

run_grid <- function(sim_fn, R, label, outfile) {
  cat(sprintf("\n%s\n%s  (R=%d)\n%s\n",strrep("=",68),label,R,strrep("=",68)))
  run_one <- function(i) {
    N <- GRID$N[i]; T <- GRID$T[i]
    cat(sprintf("  (N=%3d, T=%3d) ",N,T))
    res <- sim_fn(N, T, R)
    if (is.null(res)) { cat("[skip]\n"); return(NULL) }
    cat("\n"); res
  }
  results <- if (USE_PARALLEL)
    parallel::mclapply(seq_len(nrow(GRID)), run_one, mc.cores=N_CORES)
  else
    lapply(seq_len(nrow(GRID)), run_one)

  df <- do.call(rbind, Filter(Negate(is.null), results))
  write.csv(df, outfile, row.names=FALSE)
  cat(sprintf("\nSaved: %s  (%d / 25 cells)\n", outfile, nrow(df)))
  df
}

set.seed(SEED_MC)
res1 <- run_grid(sim_ardl,  R_ARDL,  "EX 1: PMG-ARDL",    "output/mc_ardl_results.csv")
res1b <- run_grid(sim_ardl2, R_ARDL, "EX 1B: PMG-ARDL (DGP-II, near-unit-root)",
                  "output/mc_ardl_dgp2_results.csv")
res1c <- run_grid(sim_ardl3, R_ARDL, "EX 1C: PMG-ARDL (DGP-III, cross-sectional dependence)",
                  "output/mc_ardl_dgp3_results.csv")
res2 <- run_grid(sim_nardl, R_NARDL, "EX 2: PMG-NARDL",   "output/mc_nardl_results.csv")
res3 <- run_grid(sim_fpmg,  R_FPMG,  "EX 3: FPMG-NARDL",  "output/mc_fpmg_results.csv")

################################################################################
# D. Summary across all 25 cells
################################################################################

cat("\n",strrep("=",68),"\n")
cat("CROSS-CELL SUMMARY (means across all 25 (N,T) cells)\n")
cat(strrep("=",68),"\n\n")

cat("EX 1: PMG-ARDL\n")
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "PMG",  mean(res1$Bias_PMG),mean(res1$RMSE_PMG),mean(res1$Size_PMG),mean(res1$Pow_PMG)))
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "HPJ-PMG",mean(res1$Bias_HPJ),mean(res1$RMSE_HPJ),mean(res1$Size_HPJ),mean(res1$Pow_HPJ)))
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "SPJ-PMG",mean(res1$Bias_SPJ),mean(res1$RMSE_SPJ),mean(res1$Size_SPJ),mean(res1$Pow_SPJ)))

cat("\nEX 1B: PMG-ARDL (DGP-II, near-unit-root)\n")
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "PMG",  mean(res1b$Bias_PMG),mean(res1b$RMSE_PMG),mean(res1b$Size_PMG),mean(res1b$Pow_PMG)))
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "HPJ-PMG",mean(res1b$Bias_HPJ),mean(res1b$RMSE_HPJ),mean(res1b$Size_HPJ),mean(res1b$Pow_HPJ)))
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "SPJ-PMG",mean(res1b$Bias_SPJ),mean(res1b$RMSE_SPJ),mean(res1b$Size_SPJ),mean(res1b$Pow_SPJ)))

cat("\nEX 1C: PMG-ARDL (DGP-III, cross-sectional dependence)\n")
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "PMG",  mean(res1c$Bias_PMG),mean(res1c$RMSE_PMG),mean(res1c$Size_PMG),mean(res1c$Pow_PMG)))
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "HPJ-PMG",mean(res1c$Bias_HPJ),mean(res1c$RMSE_HPJ),mean(res1c$Size_HPJ),mean(res1c$Pow_HPJ)))
cat(sprintf("  %-8s  Bias=%+.4f  RMSE=%.4f  Size=%5.2f%%  Power=%5.2f%%\n",
    "SPJ-PMG",mean(res1c$Bias_SPJ),mean(res1c$RMSE_SPJ),mean(res1c$Size_SPJ),mean(res1c$Pow_SPJ)))

cat("\nEX 2: PMG-NARDL (theta+ =",THETA_PLUS_0,", theta- =",THETA_MINUS_0,")\n")
for (est in c("PMG","HPJ","SPJ"))
  cat(sprintf("  %-8s  Bias+=%+.4f  Bias-=%+.4f  RMSE+= %.4f  Wald_Power=%5.2f%%\n",
    paste0(est,ifelse(est=="PMG","","-PMG")),
    mean(res2[[paste0("Bias_Plus_",est)]]),
    mean(res2[[paste0("Bias_Minus_",est)]]),
    mean(res2[[paste0("RMSE_Plus_",est)]]),
    mean(res2[[paste0("Wald_Power_",est)]])))

cat("\nEX 3: FPMG-NARDL (true k =",K_TRUE,")\n")
cat(sprintf("  %-14s  Bias+=%+.4f  Bias-=%+.4f\n",
    "HPJ-NARDL",mean(res3$Bias_Plus_NoFou),mean(res3$Bias_Minus_NoFou)))
cat(sprintf("  %-14s  Bias+=%+.4f  Bias-=%+.4f\n",
    "FPMG-NARDL",mean(res3$Bias_Plus_FPMG),mean(res3$Bias_Minus_FPMG)))
cat(sprintf("  k selection: k=1: %.1f%%  k=2: %.1f%%  k=3: %.1f%%  Mean_k=%.2f\n",
    mean(res3$k1_pct,na.rm=TRUE), mean(res3$k2_pct,na.rm=TRUE),
    mean(res3$k3_pct,na.rm=TRUE), mean(res3$Mean_k,na.rm=TRUE)))
