################################################################################
# 03_replicate_energy_demand.R
#
# Replication script: Aggregate energy demand.
#
# Panel: 24 OECD economies, 1992–2024 (N = 24, T = 33).
#
# Estimators: PMG, HPJ-PMG, SPJ-PMG (symmetric);
#             PMG-NARDL, HPJ-PMG-NARDL (asymmetric);
#             FPMG-NARDL with AIC-selected Fourier frequency.
#
# Dependencies: 01_estimation_core.R (source before running this script).
################################################################################

# ── Auto-detect this script's folder (RStudio only) ─────────────────────── #
# Always run first so relative paths (source(), read.csv(), write.csv(),
# dir.create("output")) resolve correctly regardless of the current working
# directory RStudio happened to start in.
# Working directory must be the repository root (see README).
source("code/estimator_functions.R")



# ── 1. Load data ──────────────────────────────────────────────────────────── #
df <- read.csv("data/energy_demand_panel.csv", stringsAsFactors = FALSE)
df <- df[order(df$country, df$year), ]

# Log-transform
df$ln_E   <- log(df$E)
df$ln_gdp <- log(df$gdp)
df$ln_p   <- log(df$p)

# Balanced panel only
n_obs <- table(df$country)
T_max <- max(n_obs)
df    <- df[df$country %in% names(n_obs[n_obs == T_max]), ]
cat(sprintf("Panel: N = %d, T = %d\n", length(unique(df$country)), T_max))

# ── 2. Partial-sum decomposition ──────────────────────────────────────────── #
df$p_plus  <- 0; df$p_minus <- 0
for (cntry in unique(df$country)) {
  idx <- df$country == cntry
  ps  <- partial_sums(df$ln_p[idx])
  df$p_plus[idx]  <- ps$plus
  df$p_minus[idx] <- ps$minus
}

# ── 3. Symmetric estimates ────────────────────────────────────────────────── #
cat("\n--- Symmetric PMG-ARDL ---\n")
sym_lr <- c("ln_gdp", "ln_p")
sym_sr <- c("ln_gdp", "ln_p")

sym_pmg <- pmg_estimator(df, "ln_E", sym_lr, sym_sr)
sym_hpj <- pmg_hpj(df, "ln_E", sym_lr, sym_sr)
sym_spj <- pmg_spj(df, "ln_E", sym_lr, sym_sr)

print_pmg(sym_pmg, var_names = c("GDP", "P"), label = "PMG (uncorrected)")
print_pmg(sym_hpj, var_names = c("GDP", "P"), label = "HPJ-PMG")
print_pmg(sym_spj, var_names = c("GDP", "P"), label = "SPJ-PMG")
cat("\nNote: Negative income elasticity in symmetric model indicates misspecification.\n")
cat("      The NARDL model recovers the correct sign (see below).\n")

# ── 4. Asymmetric estimates (PMG-NARDL) ───────────────────────────────────── #
cat("\n--- Asymmetric PMG-NARDL ---\n")
nardl_lr <- c("ln_gdp", "p_plus", "p_minus")
nardl_sr <- c("ln_gdp", "p_plus", "p_minus")

nardl_pmg <- pmg_estimator(df, "ln_E", nardl_lr, nardl_sr)
nardl_hpj <- pmg_hpj(df, "ln_E", nardl_lr, nardl_sr)

print_pmg(nardl_pmg, var_names = c("GDP", "P+", "P-"), label = "PMG-NARDL")
print_pmg(nardl_hpj, var_names = c("GDP", "P+", "P-"), label = "HPJ-PMG-NARDL")

w_nardl_pmg <- wald_symmetry(nardl_pmg$theta[2], nardl_pmg$theta[3],
                              nardl_pmg$theta_se[2], nardl_pmg$theta_se[3],
                              cov_pm = nardl_pmg$theta_vcov[2,3])
cat(sprintf("\nWald test (PMG-NARDL): W = %.3f, p = %.4f %s\n",
            w_nardl_pmg$statistic, w_nardl_pmg$p_value, w_nardl_pmg$stars))

w_nardl <- wald_symmetry(nardl_hpj$theta[2], nardl_hpj$theta[3],
                          nardl_hpj$theta_se[2], nardl_hpj$theta_se[3],
                          cov_pm = nardl_hpj$theta_vcov[2,3])
cat(sprintf("\nWald test (HPJ-NARDL): W = %.3f, p = %.4f %s\n",
            w_nardl$statistic, w_nardl$p_value, w_nardl$stars))

# ── 5. FPMG-NARDL ─────────────────────────────────────────────────────────── #
cat("\n--- Fourier-augmented NARDL (FPMG-NARDL) ---\n")

aic_result <- fpmg_select_frequency(df, "ln_E", nardl_lr, nardl_sr, k_max = 3L)
k_best     <- aic_result$k_selected
cat(sprintf("AIC values: %s\n",
            paste(names(aic_result$aic_by_k),
                  round(aic_result$aic_by_k, 2), sep = " = ", collapse = ";  ")))
cat(sprintf("Selected frequency: k = %d\n", k_best))

fpmg <- pmg_estimator(df, "ln_E", nardl_lr, nardl_sr, fourier_freq = k_best)
print_pmg(fpmg, var_names = c("GDP", "P+", "P-"), label = "FPMG-NARDL")

w_fpmg <- wald_symmetry(fpmg$theta[2], fpmg$theta[3],
                         fpmg$theta_se[2], fpmg$theta_se[3],
                         cov_pm = fpmg$theta_vcov[2,3])
cat(sprintf("\nWald test (FPMG-NARDL): W = %.3f, p = %.4f %s\n",
            w_fpmg$statistic, w_fpmg$p_value, w_fpmg$stars))

cat("05_energy_demand.R complete
")
