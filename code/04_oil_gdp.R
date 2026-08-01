################################################################################
# 02_replicate_oil_gdp.R
#
# Replication script: Asymmetric oil-price effect on real GDP.
#
# Panel: 30 OECD oil-importing economies, 1992–2024 (N = 30, T = 33).
#
# Estimators: PMG, HPJ-PMG, SPJ-PMG (symmetric);
#             PMG-NARDL, HPJ-PMG-NARDL (asymmetric);
#             FPMG-NARDL with AIC-selected Fourier frequency.
#
# Output: console tables.  Adapt the write.csv() calls to save results.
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
df <- read.csv("data/oil_gdp_panel.csv", stringsAsFactors = FALSE)
df <- df[order(df$country, df$year), ]

# Log-transform (all variables enter in logs)
df$ln_gdp   <- log(df$gdp)
df$ln_z     <- log(df$gdp_world)
df$ln_oil   <- log(df$oil)

# Retain only countries with complete balanced panel
n_obs_by_country <- table(df$country)
T_max            <- max(n_obs_by_country)
df               <- df[df$country %in% names(n_obs_by_country[n_obs_by_country == T_max]), ]
cat(sprintf("Panel: N = %d, T = %d\n", length(unique(df$country)), T_max))

# ── 2. Partial-sum decomposition (NARDL) ──────────────────────────────────── #
df$oil_plus  <- 0; df$oil_minus <- 0
for (cntry in unique(df$country)) {
  idx <- df$country == cntry
  ps  <- partial_sums(df$ln_oil[idx])
  df$oil_plus[idx]  <- ps$plus
  df$oil_minus[idx] <- ps$minus
}

# ── 3. Symmetric estimates ────────────────────────────────────────────────── #
cat("\n--- Symmetric PMG-ARDL ---\n")
sym_lr  <- c("ln_oil", "ln_z")
sym_sr  <- c("ln_oil", "ln_z")

sym_pmg <- pmg_estimator(df, "ln_gdp", sym_lr, sym_sr)
sym_hpj <- pmg_hpj(df, "ln_gdp", sym_lr, sym_sr)
sym_spj <- pmg_spj(df, "ln_gdp", sym_lr, sym_sr)

print_pmg(sym_pmg, var_names = c("OIL", "WGDP"), label = "PMG (uncorrected)")
print_pmg(sym_hpj, var_names = c("OIL", "WGDP"), label = "HPJ-PMG")
print_pmg(sym_spj, var_names = c("OIL", "WGDP"), label = "SPJ-PMG")

# ── 4. Asymmetric estimates (PMG-NARDL) ───────────────────────────────────── #
cat("\n--- Asymmetric PMG-NARDL ---\n")
nardl_lr <- c("oil_plus", "oil_minus", "ln_z")
nardl_sr <- c("oil_plus", "oil_minus", "ln_z")

nardl_pmg <- pmg_estimator(df, "ln_gdp", nardl_lr, nardl_sr)
nardl_hpj <- pmg_hpj(df, "ln_gdp", nardl_lr, nardl_sr)

print_pmg(nardl_pmg, var_names = c("OIL+", "OIL-", "WGDP"), label = "PMG-NARDL")
print_pmg(nardl_hpj, var_names = c("OIL+", "OIL-", "WGDP"), label = "HPJ-PMG-NARDL")

# Wald test of symmetry
w_nardl_pmg <- wald_symmetry(nardl_pmg$theta[1], nardl_pmg$theta[2],
                              nardl_pmg$theta_se[1], nardl_pmg$theta_se[2],
                              cov_pm = nardl_pmg$theta_vcov[1,2])
cat(sprintf("\nWald test (PMG-NARDL): W = %.3f, p = %.4f %s\n",
            w_nardl_pmg$statistic, w_nardl_pmg$p_value, w_nardl_pmg$stars))

w_nardl <- wald_symmetry(nardl_hpj$theta[1], nardl_hpj$theta[2],
                          nardl_hpj$theta_se[1], nardl_hpj$theta_se[2],
                          cov_pm = nardl_hpj$theta_vcov[1,2])
cat(sprintf("\nWald test (HPJ-NARDL): W = %.3f, p = %.4f %s\n",
            w_nardl$statistic, w_nardl$p_value, w_nardl$stars))

# ── 5. Fourier-augmented NARDL (FPMG-NARDL) ───────────────────────────────── #
cat("\n--- Fourier-augmented NARDL (FPMG-NARDL) ---\n")

# Frequency selection by AIC
aic_result <- fpmg_select_frequency(df, "ln_gdp", nardl_lr, nardl_sr, k_max = 3L)
k_best     <- aic_result$k_selected
cat(sprintf("AIC values: %s\n",
            paste(names(aic_result$aic_by_k),
                  round(aic_result$aic_by_k, 2), sep = " = ", collapse = ";  ")))
cat(sprintf("Selected frequency: k = %d\n", k_best))

fpmg <- pmg_estimator(df, "ln_gdp", nardl_lr, nardl_sr, fourier_freq = k_best)
print_pmg(fpmg, var_names = c("OIL+", "OIL-", "WGDP"), label = "FPMG-NARDL")

w_fpmg <- wald_symmetry(fpmg$theta[1], fpmg$theta[2],
                         fpmg$theta_se[1], fpmg$theta_se[2],
                         cov_pm = fpmg$theta_vcov[1,2])
cat(sprintf("\nWald test (FPMG-NARDL): W = %.3f, p = %.4f %s\n",
            w_fpmg$statistic, w_fpmg$p_value, w_fpmg$stars))

# ── 6. Summary table ──────────────────────────────────────────────────────── #
format_coef <- function(v, s) {
  pv   <- 2 * (1 - pnorm(abs(v / s)))
  star <- ifelse(pv < 0.01, "***", ifelse(pv < 0.05, "**",
          ifelse(pv < 0.10, "*", "")))
  sprintf("%.4f%s (%.4f)", v, star, s)
}

cat("\n=== SUMMARY TABLE: Long-run coefficients ===\n")
cat(sprintf("%-25s  %-22s  %-22s\n", "Estimator", "OIL / OIL+", "OIL-"))
cat(sprintf("%-25s  %-22s  %-22s\n",
            "PMG",       format_coef(sym_pmg$theta[1],  sym_pmg$theta_se[1]), "—"))
cat(sprintf("%-25s  %-22s  %-22s\n",
            "HPJ-PMG",   format_coef(sym_hpj$theta[1],  sym_hpj$theta_se[1]), "—"))
cat(sprintf("%-25s  %-22s  %-22s\n",
            "SPJ-PMG",   format_coef(sym_spj$theta[1],  sym_spj$theta_se[1]), "—"))
cat(sprintf("%-25s  %-22s  %-22s\n",
            "PMG-NARDL", format_coef(nardl_pmg$theta[1], nardl_pmg$theta_se[1]),
                         format_coef(nardl_pmg$theta[2], nardl_pmg$theta_se[2])))
cat(sprintf("%-25s  %-22s  %-22s\n",
            "HPJ-PMG-NARDL", format_coef(nardl_hpj$theta[1], nardl_hpj$theta_se[1]),
                              format_coef(nardl_hpj$theta[2], nardl_hpj$theta_se[2])))
cat(sprintf("%-25s  %-22s  %-22s\n",
            paste0("FPMG-NARDL (k=", k_best, ")"),
            format_coef(fpmg$theta[1], fpmg$theta_se[1]),
            format_coef(fpmg$theta[2], fpmg$theta_se[2])))

cat("\nNote: All variables in logarithms. Standard errors in parentheses.\n")
cat("      * p<0.10  ** p<0.05  *** p<0.01\n")

cat("04_oil_gdp.R complete
")
