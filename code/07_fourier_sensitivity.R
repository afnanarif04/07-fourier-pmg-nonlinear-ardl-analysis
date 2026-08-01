################################################################################
# 07_fourier_frequency_sensitivity.R
#
# Reviewer 2 comment R2.3: Fourier frequency sensitivity to AIC selection.
# This is distinct from the DAE-16 sub-panel AIC-stability diagnostic
# (Section 5.4), which checks whether the SAME frequency k is re-selected
# across early/middle/late sub-panels. R2.3 instead asks how SENSITIVE the
# long-run coefficients and Wald-symmetry test are to the CHOICE of k,
# holding the full sample fixed -- i.e. does the substantive conclusion
# change if k-1 or k+1 had been used instead of the AIC-selected k.
#
# For each of the three empirical applications, this script:
#   1. Re-estimates FPMG-NARDL at k_selected - 1, k_selected, k_selected + 1
#      (skipping k-1 = 0, since fourier_freq = 0 means no Fourier terms and
#      is already reported as the HPJ-NARDL baseline in scripts 02/03/05)
#   2. Reports theta+, theta-, their standard errors, and the Wald test of
#      long-run symmetry at each candidate k
#   3. Computes the percentage change in each long-run coefficient and in
#      the Wald statistic, relative to the AIC-selected k, to give a direct
#      answer to "how much does the result move if a different k had been
#      chosen".
#
# Output: console tables only, matching this project's other replication
# scripts (02/03/05); adapt the write.csv() calls if a saved file is wanted.
#
# Dependencies: 01_estimation_core.R (source before running this script).
# Requires the same three data files as scripts 02, 03, and 05:
#   data/oil_gdp_panel.csv, data/energy_demand_panel.csv,
#   data/reer_gdp_panel.csv
################################################################################

# ── Auto-detect this script's folder (RStudio only) ─────────────────────── #
# Working directory must be the repository root (see README).

source("code/estimator_functions.R")



# ── Helper: run the k-sensitivity check for one application ──────────────── #
run_k_sensitivity <- function(df, dep_var, lr_vars, sr_vars, k_selected,
                              label, var_names) {
  cat(sprintf("\n%s\n%s  (AIC-selected k = %d)\n%s\n",
              strrep("=", 70), label, k_selected, strrep("=", 70)))

  k_candidates <- unique(pmax(k_selected - 1L, 1L):min(k_selected + 1L, 3L))
  # k_max = 3 throughout this project (matches fpmg_select_frequency's
  # k_max = 3L default used in scripts 02/03/05); k must stay in {1,2,3}.

  results <- vector("list", length(k_candidates))
  names(results) <- paste0("k", k_candidates)

  for (k in k_candidates) {
    fit <- tryCatch(
      pmg_estimator(df, dep_var, lr_vars, sr_vars, fourier_freq = k),
      error = function(e) { cat(sprintf("  k=%d: estimation failed (%s)\n", k, conditionMessage(e))); NULL }
    )
    if (is.null(fit)) next

    # This diagnostic evaluates the asymmetric (NARDL) applications, so
    # theta has 2 elements (theta+, theta-) in every one of the three
    # empirical applications in this project. If lr_vars has a 3rd element
    # (a control, e.g. WGDP or ln_gdp), that element is theta[3] and is
    # reported but not included in the Wald symmetry test, matching
    # scripts 02/03/05's own convention (Wald test always uses theta[1],
    # theta[2] specifically).
    wald <- wald_symmetry(fit$theta[1], fit$theta[2],
                          fit$theta_se[1], fit$theta_se[2],
                          cov_pm = fit$theta_vcov[1,2])

    results[[paste0("k", k)]] <- list(
      theta_plus  = fit$theta[1],  theta_plus_se  = fit$theta_se[1],
      theta_minus = fit$theta[2],  theta_minus_se = fit$theta_se[2],
      wald_stat   = wald$statistic, wald_p = wald$p_value, wald_stars = wald$stars
    )

    cat(sprintf("  k=%d:  %s+ = %+.4f (%.4f)   %s- = %+.4f (%.4f)   Wald = %.3f %s (p=%.4f)\n",
                k, var_names[1], fit$theta[1], fit$theta_se[1],
                var_names[2], fit$theta[2], fit$theta_se[2],
                wald$statistic, wald$stars, wald$p_value))
  }

  # Percentage change relative to the AIC-selected k, for whichever
  # neighbouring k values were actually estimated
  base <- results[[paste0("k", k_selected)]]
  if (!is.null(base)) {
    cat(sprintf("\n  --- %% change relative to AIC-selected k=%d ---\n", k_selected))
    for (k in k_candidates) {
      if (k == k_selected) next
      r <- results[[paste0("k", k)]]
      if (is.null(r)) next
      pct_plus  <- 100 * (r$theta_plus  - base$theta_plus)  / abs(base$theta_plus)
      pct_minus <- 100 * (r$theta_minus - base$theta_minus) / abs(base$theta_minus)
      pct_wald  <- 100 * (r$wald_stat   - base$wald_stat)   / abs(base$wald_stat)
      cat(sprintf("  k=%d vs k=%d:  %s+ change = %+.1f%%   %s- change = %+.1f%%   Wald change = %+.1f%%\n",
                  k, k_selected, var_names[1], pct_plus, var_names[2], pct_minus, pct_wald))
    }
  }

  results
}

# ── Application 1: Oil-price effect on GDP ────────────────────────────────── #
df1 <- read.csv("data/oil_gdp_panel.csv", stringsAsFactors = FALSE)
df1 <- df1[order(df1$country, df1$year), ]
df1$ln_gdp <- log(df1$gdp); df1$ln_z <- log(df1$gdp_world); df1$ln_oil <- log(df1$oil)
n_obs <- table(df1$country); T_max <- max(n_obs)
df1 <- df1[df1$country %in% names(n_obs[n_obs == T_max]), ]
df1$oil_plus <- 0; df1$oil_minus <- 0
for (cntry in unique(df1$country)) {
  idx <- df1$country == cntry
  ps  <- partial_sums(df1$ln_oil[idx])
  df1$oil_plus[idx] <- ps$plus; df1$oil_minus[idx] <- ps$minus
}
lr1 <- c("oil_plus", "oil_minus", "ln_z"); sr1 <- lr1
aic1 <- fpmg_select_frequency(df1, "ln_gdp", lr1, sr1, k_max = 3L)
res1 <- run_k_sensitivity(df1, "ln_gdp", lr1, sr1, aic1$k_selected,
                          "Oil price effect on GDP", c("OIL", "OIL"))

# ── Application 2: Aggregate energy demand ────────────────────────────────── #
df2 <- read.csv("data/energy_demand_panel.csv", stringsAsFactors = FALSE)
df2 <- df2[order(df2$country, df2$year), ]
df2$ln_E <- log(df2$E); df2$ln_gdp <- log(df2$gdp); df2$ln_p <- log(df2$p)
n_obs2 <- table(df2$country); T_max2 <- max(n_obs2)
df2 <- df2[df2$country %in% names(n_obs2[n_obs2 == T_max2]), ]
df2$p_plus <- 0; df2$p_minus <- 0
for (cntry in unique(df2$country)) {
  idx <- df2$country == cntry
  ps  <- partial_sums(df2$ln_p[idx])
  df2$p_plus[idx] <- ps$plus; df2$p_minus[idx] <- ps$minus
}
lr2 <- c("ln_gdp", "p_plus", "p_minus"); sr2 <- lr2
aic2 <- fpmg_select_frequency(df2, "ln_E", lr2, sr2, k_max = 3L)
res2 <- run_k_sensitivity(df2, "ln_E", lr2, sr2, aic2$k_selected,
                          "Aggregate energy demand", c("PRICE", "PRICE"))

# ── Application 3: REER effect on GDP ──────────────────────────────────────── #
df3 <- read.csv("data/reer_gdp_panel.csv", stringsAsFactors = FALSE)
df3 <- df3[order(df3$country, df3$year), ]
df3$ln_gdp <- log(df3$gdp); df3$ln_reer <- log(df3$reer)
n_obs3 <- table(df3$country); T_max3 <- max(n_obs3)
df3 <- df3[df3$country %in% names(n_obs3[n_obs3 == T_max3]), ]
df3$reer_plus <- 0; df3$reer_minus <- 0
for (cntry in unique(df3$country)) {
  idx <- df3$country == cntry
  ps  <- partial_sums(df3$ln_reer[idx])
  df3$reer_plus[idx] <- ps$plus; df3$reer_minus[idx] <- ps$minus
}
lr3 <- c("reer_plus", "reer_minus"); sr3 <- lr3
aic3 <- fpmg_select_frequency(df3, "ln_gdp", lr3, sr3, k_max = 3L)
res3 <- run_k_sensitivity(df3, "ln_gdp", lr3, sr3, aic3$k_selected,
                          "REER effect on GDP", c("REER", "REER"))

cat("\n", strrep("=", 70), "\n")
cat("R2.3 sensitivity check complete for all three applications.\n")
cat("If any %-change figure above is large (e.g. >20-30% or a sign flip),\n")
cat("this should be reported explicitly in the response letter and in\n")
cat("Section 5's discussion as a robustness caveat, rather than omitted.\n")

cat("07_fourier_sensitivity.R complete
")
