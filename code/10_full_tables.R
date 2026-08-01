################################################################################
# 10_full_tables.R
#
# Extracts every coefficient needed to populate Tables 3, 4 and 5 of the
# manuscript: long-run, short-run, Fourier terms, adjustment speed, Wald
# statistic, selected frequency and panel dimensions, for all six estimators.
#
# Writes: full_tables_3to5.csv  (long format, one row per cell)
#
# Run AFTER 00_build_empirical_panels.R.
################################################################################

# Working directory must be the repository root (see README).

source("code/estimator_functions.R")

## ---- Formatting -------------------------------------------------------------

star <- function(est, se) {
  if (is.na(est) || is.na(se) || se <= 0) return("")
  p <- 2 * (1 - pnorm(abs(est / se)))
  if (p < 0.01) "***" else if (p < 0.05) "**" else if (p < 0.10) "*" else ""
}

cell <- function(est, se) {
  if (is.na(est)) return("-")
  sprintf("%.4f%s (%.4f)", est, star(est, se), se)
}

## ---- Pull one estimator into a named vector --------------------------------

grab <- function(fit, lr_names, sr_names) {
  out <- list()
  if (is.null(fit)) return(out)
  for (i in seq_along(lr_names))
    out[[paste0("LR_", lr_names[i])]] <- cell(fit$theta[i], fit$theta_se[i])
  for (i in seq_along(sr_names))
    out[[paste0("SR_", sr_names[i])]] <- cell(fit$delta[i], fit$delta_se[i])
  out[["ECT"]] <- cell(fit$phi, fit$phi_se)
  out[["sin"]] <- if (!is.null(fit$gamma) && !is.na(fit$gamma))
                    cell(fit$gamma, fit$gamma_se) else "-"
  out[["cos"]] <- if (!is.null(fit$beta) && !is.na(fit$beta))
                    cell(fit$beta, fit$beta_se) else "-"
  out[["units"]] <- as.character(fit$n_units)
  out
}

## ---- Build partial sums -----------------------------------------------------

add_ps <- function(d, var, nm) {
  d[[paste0(nm, "_plus")]] <- 0; d[[paste0(nm, "_minus")]] <- 0
  for (cn in unique(d$country)) {
    idx <- d$country == cn
    ps <- partial_sums(d[[var]][idx])
    d[[paste0(nm, "_plus")]][idx]  <- ps$plus
    d[[paste0(nm, "_minus")]][idx] <- ps$minus
  }
  d
}

## ---- Run one application ----------------------------------------------------

run_app <- function(file, dep, sym_var, asym_nm, extra_lr, label) {
  d <- read.csv(file.path("data", file), stringsAsFactors = FALSE)
  d <- d[order(d$country, d$year), ]

  # logs
  for (v in names(d)) if (is.numeric(d[[v]]) && v != "year" && all(d[[v]] > 0))
    d[[paste0("ln_", v)]] <- log(d[[v]])

  nobs <- table(d$country); d <- d[d$country %in% names(nobs[nobs == max(nobs)]), ]
  Tn <- length(unique(d$year)); Nn <- length(unique(d$country))

  d <- add_ps(d, sym_var, asym_nm)

  sym_lr  <- c(sym_var, extra_lr)
  asym_lr <- c(paste0(asym_nm, "_plus"), paste0(asym_nm, "_minus"), extra_lr)

  fits <- list(
    PMG          = pmg_estimator(d, dep, sym_lr,  sym_lr),
    `HPJ-PMG`    = pmg_hpj(d, dep, sym_lr,  sym_lr),
    `SPJ-PMG`    = pmg_spj(d, dep, sym_lr,  sym_lr),
    `PMG-NARDL`  = pmg_estimator(d, dep, asym_lr, asym_lr),
    `HPJ-NARDL`  = pmg_hpj(d, dep, asym_lr, asym_lr)
  )

  aic <- fpmg_select_frequency(d, dep, asym_lr, asym_lr, k_max = 3L)
  fits[["FPMG-NARDL"]] <- pmg_estimator(d, dep, asym_lr, asym_lr,
                                        fourier_freq = aic$k_selected)

  rows <- list()
  for (nm in names(fits)) {
    lrn <- if (grepl("NARDL", nm)) asym_lr else sym_lr
    g <- grab(fits[[nm]], lrn, lrn)
    for (k in names(g))
      rows[[length(rows) + 1]] <- data.frame(
        application = label, estimator = nm, item = k, value = g[[k]],
        stringsAsFactors = FALSE)
    rows[[length(rows) + 1]] <- data.frame(
      application = label, estimator = nm, item = "N,T",
      value = sprintf("%s, %d", g[["units"]], Tn), stringsAsFactors = FALSE)
  }

  # Wald tests
  for (nm in c("PMG-NARDL", "HPJ-NARDL", "FPMG-NARDL")) {
    w <- tryCatch(wald_symmetry(fits[[nm]],
                                paste0(asym_nm, "_plus"),
                                paste0(asym_nm, "_minus"), asym_lr),
                  error = function(e) NULL)
    v <- if (is.null(w)) "-" else
      sprintf("%.3f%s", w$statistic,
              if (w$p_value < 0.01) "***" else
              if (w$p_value < 0.05) "**"  else
              if (w$p_value < 0.10) "*"   else "")
    rows[[length(rows) + 1]] <- data.frame(
      application = label, estimator = nm, item = "Wald", value = v,
      stringsAsFactors = FALSE)
  }
  rows[[length(rows) + 1]] <- data.frame(
    application = label, estimator = "FPMG-NARDL", item = "AIC",
    value = sprintf("k = %d", aic$k_selected), stringsAsFactors = FALSE)

  cat(sprintf("%s: N=%d T=%d, AIC k=%d\n", label, Nn, Tn, aic$k_selected))
  do.call(rbind, rows)
}

## ---- Run all three ----------------------------------------------------------

r1 <- run_app("oil_gdp_panel.csv",       "ln_gdp", "ln_oil",  "oil",
              "ln_gdp_world", "oil price")
r2 <- run_app("energy_demand_panel.csv", "ln_E",   "ln_p",    "p",
              "ln_gdp",       "energy demand")
r3 <- run_app("reer_gdp_panel.csv",      "ln_gdp", "ln_reer", "reer",
              character(0),   "REER-GDP")

tab <- rbind(r1, r2, r3)
dir.create("output", showWarnings = FALSE)
write.csv(tab, file.path("output", "tables_3to5_coefficients.csv"), row.names = FALSE)

cat("\n10_full_tables.R complete\n\n")
