################################################################################
# 11_forecast_evaluation.R
#
# Out-of-sample forecasting comparison requested by Reviewer 2, comment 1.
#
# Design: rolling one-step-ahead forecasts of the dependent variable in each of
# the three applications. For each origin the model is re-estimated on data up
# to that point, a one-step-ahead forecast of the level is formed from the
# error-correction representation, and the forecast is compared with the
# realised value.
#
#   forecast:  y_{i,t+1} = y_{i,t} + phi*(y_{i,t} - theta'x_{i,t})
#                                  + delta'(x_{i,t+1} - x_{i,t})
#
# Regressors are treated as known at the forecast origin (a conditional, not an
# unconditional, forecast), which isolates the contribution of the estimated
# long-run coefficient rather than confounding it with a separate model for the
# regressors.
#
# Estimators compared: PMG, HPJ-PMG, PMG-NARDL, HPJ-NARDL.
# Metrics: RMSFE and MAFE pooled across units and origins, plus the
# Diebold-Mariano test of equal predictive accuracy against PMG.
#
# Writes: output/forecast_evaluation.csv
################################################################################

# Working directory must be the repository root (see README).

source("code/estimator_functions.R")

N_ORIGINS <- 8L        # number of rolling forecast origins
MIN_TRAIN <- 20L       # minimum training length before the first origin

## ---- Helpers ----------------------------------------------------------------

add_ps <- function(d, var, nm) {
  d[[paste0(nm, "_plus")]] <- 0
  d[[paste0(nm, "_minus")]] <- 0
  for (cn in unique(d$country)) {
    idx <- d$country == cn
    ps <- partial_sums(d[[var]][idx])
    d[[paste0(nm, "_plus")]][idx] <- ps$plus
    d[[paste0(nm, "_minus")]][idx] <- ps$minus
  }
  d
}

# One-step-ahead forecast errors for a fitted model, at a single origin.
# The estimator does not return the unit-specific intercept mu_i, which the
# error-correction representation requires:
#   dy_it = mu_i + phi*(y_{i,t-1} - theta'x_{i,t}) + delta'dx_it + e_it
# It is recovered here as the within-unit mean of the training-sample ECM
# residual. Omitting it biases every forecast by a unit-specific constant.
fc_errors <- function(fit, train, test, dep, lr) {
  if (is.null(fit) || is.null(fit$theta)) return(numeric(0))
  dlt <- if (!is.null(fit$delta)) fit$delta else rep(0, length(lr))
  errs <- c()
  for (cn in unique(test$country)) {
    tr <- train[train$country == cn, ]
    te <- test[test$country == cn, ]
    if (!nrow(te) || nrow(tr) < 5) next

    Y <- tr[[dep]]
    X <- as.matrix(tr[, lr, drop = FALSE])
    if (anyNA(Y) || anyNA(X)) next

    # in-sample ECM fitted values, excluding the intercept
    n_tr <- length(Y)
    dy   <- diff(Y)
    ect_in <- Y[-n_tr] - as.vector(X[-1L, , drop = FALSE] %*% fit$theta)
    dx_in  <- X[-1L, , drop = FALSE] - X[-n_tr, , drop = FALSE]
    fitted_no_mu <- fit$phi * ect_in + as.vector(dx_in %*% dlt)
    mu_i <- mean(dy - fitted_no_mu)                    # unit intercept

    y_last <- Y[n_tr]
    x_last <- as.numeric(X[n_tr, ])
    x_next <- as.numeric(te[1, lr])
    if (any(is.na(c(y_last, x_last, x_next)))) next

    ect  <- y_last - sum(fit$theta * x_next)
    yhat <- y_last + mu_i + fit$phi * ect + sum(dlt * (x_next - x_last))
    errs <- c(errs, te[[dep]][1] - yhat)
  }
  errs
}

# Diebold-Mariano test of equal predictive accuracy, squared-error loss.
dm_test <- function(e1, e2) {
  n <- min(length(e1), length(e2))
  if (n < 8) return(c(NA, NA))
  d <- e1[seq_len(n)]^2 - e2[seq_len(n)]^2
  dbar <- mean(d)
  s <- sd(d) / sqrt(n)
  if (!is.finite(s) || s <= 0) return(c(NA, NA))
  stat <- dbar / s
  c(stat, 2 * (1 - pnorm(abs(stat))))
}

## ---- Run one application ----------------------------------------------------

run_fc <- function(file, dep, sym_var, asym_nm, extra_lr, label) {

  d <- read.csv(file.path("data", file), stringsAsFactors = FALSE)
  d <- d[order(d$country, d$year), ]
  for (v in names(d)) {
    if (is.numeric(d[[v]]) && v != "year" && all(d[[v]] > 0)) {
      d[[paste0("ln_", v)]] <- log(d[[v]])
    }
  }
  nobs <- table(d$country)
  d <- d[d$country %in% names(nobs[nobs == max(nobs)]), ]
  d <- add_ps(d, sym_var, asym_nm)

  sym_lr  <- c(sym_var, extra_lr)
  asym_lr <- c(paste0(asym_nm, "_plus"), paste0(asym_nm, "_minus"), extra_lr)

  yrs   <- sort(unique(d$year))
  start <- length(yrs) - N_ORIGINS
  if (start < MIN_TRAIN) start <- MIN_TRAIN

  err <- list(PMG = c(), `HPJ-PMG` = c(),
              `PMG-NARDL` = c(), `HPJ-NARDL` = c())

  for (k in seq(start, length(yrs) - 1L)) {
    train <- d[d$year <= yrs[k], ]
    test  <- d[d$year == yrs[k + 1L], ]
    if (!nrow(test)) next

    f1 <- tryCatch(pmg_estimator(train, dep, sym_lr,  sym_lr),  error = function(e) NULL)
    f2 <- tryCatch(pmg_hpj(train, dep, sym_lr,  sym_lr),        error = function(e) NULL)
    f3 <- tryCatch(pmg_estimator(train, dep, asym_lr, asym_lr), error = function(e) NULL)
    f4 <- tryCatch(pmg_hpj(train, dep, asym_lr, asym_lr),       error = function(e) NULL)

    err$PMG           <- c(err$PMG,           fc_errors(f1, train, test, dep, sym_lr))
    err$`HPJ-PMG`     <- c(err$`HPJ-PMG`,     fc_errors(f2, train, test, dep, sym_lr))
    err$`PMG-NARDL`   <- c(err$`PMG-NARDL`,   fc_errors(f3, train, test, dep, asym_lr))
    err$`HPJ-NARDL`   <- c(err$`HPJ-NARDL`,   fc_errors(f4, train, test, dep, asym_lr))
  }

  cat("\n", strrep("=", 60), "\n", label, "\n", strrep("=", 60), "\n", sep = "")
  rows <- list()
  base <- err$PMG
  for (nm in names(err)) {
    e <- err[[nm]]
    if (!length(e)) { cat(sprintf("  %-12s no forecasts\n", nm)); next }
    rmsfe <- sqrt(mean(e^2)); mafe <- mean(abs(e))
    dm <- if (nm == "PMG") c(NA, NA) else dm_test(base, e)
    cat(sprintf("  %-12s RMSFE %.5f   MAFE %.5f   n=%3d   DM %6s  p %5s\n",
                nm, rmsfe, mafe, length(e),
                ifelse(is.na(dm[1]), "-", sprintf("%.2f", dm[1])),
                ifelse(is.na(dm[2]), "-", sprintf("%.3f", dm[2]))))
    rows[[length(rows) + 1]] <- data.frame(
      application = label, estimator = nm,
      RMSFE = round(rmsfe, 6), MAFE = round(mafe, 6), n = length(e),
      DM_vs_PMG = ifelse(is.na(dm[1]), NA, round(dm[1], 3)),
      DM_p = ifelse(is.na(dm[2]), NA, round(dm[2], 4)),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

## ---- Run --------------------------------------------------------------------

r1 <- run_fc("oil_gdp_panel.csv",       "ln_gdp", "ln_oil",  "oil",
             "ln_gdp_world", "Oil price and output")
r2 <- run_fc("energy_demand_panel.csv", "ln_E",   "ln_p",    "p",
             "ln_gdp",       "Aggregate energy demand")
r3 <- run_fc("reer_gdp_panel.csv",      "ln_gdp", "ln_reer", "reer",
             character(0),   "REER and output")

dir.create("output", showWarnings = FALSE)
write.csv(rbind(r1, r2, r3), file.path("output", "forecast_evaluation.csv"),
          row.names = FALSE)

cat("\n11_forecast_evaluation.R complete\n")
