################################################################################
# 03b_cointegration_westerlund.R
#
# Panel cointegration tests for Table 2, Panel C.
#
# Replaces the Pedroni (2004) residual-based tests. Two reasons. First, the
# Pedroni panel-ADF and group-ADF statistics require the tabulated adjustment
# moments of Pedroni (1999), which no R implementation on CRAN provides, so the
# test cannot be computed in this package. Second, and more substantively, the
# Pedroni statistics assume cross-sectional independence. The Pesaran (2021) CD
# statistics for these three panels range from 41 to 79, so that assumption
# fails badly and the asymptotic critical values are not valid here.
#
# The Westerlund (2007) error-correction tests are used instead. They test the
# null of no cointegration by asking whether the error-correction term in a
# conditional panel ECM is zero, which is the same object the PMG estimator
# itself estimates, and their bootstrap p-values are robust to cross-sectional
# dependence.
#
#   Gt, Ga   group-mean statistics: cointegration in at least some units
#   Pt, Pa   panel statistics: cointegration in the panel as a whole
#
# Reads:  data/*.csv
# Writes: output/table2_panelC_cointegration.csv
################################################################################

# Working directory must be the repository root (see README).

if (!requireNamespace("Westerlund", quietly = TRUE)) {
  install.packages("Westerlund", repos = "https://cloud.r-project.org")
}
suppressMessages(library(Westerlund))

set.seed(20260726)          # bootstrap replications are random

N_BOOT <- 200L              # bootstrap replications for the robust p-values
LAG_RANGE  <- c(1, 3)       # AIC searches over this lag range
LEAD_RANGE <- c(0, 2)       # and this lead range
LR_WINDOW  <- 3L            # Bartlett kernel window for the long-run variance

## ---- Applications -----------------------------------------------------------

specs <- list(
  list(file = "oil_gdp_panel.csv",       y = "ln_gdp", x = c("ln_oil", "ln_z"),
       label = "Oil price and output"),
  list(file = "energy_demand_panel.csv", y = "ln_E",   x = c("ln_gdp", "ln_p"),
       label = "Aggregate energy demand"),
  list(file = "reer_gdp_panel.csv",      y = "ln_gdp", x = c("ln_reer"),
       label = "REER and output")
)

## ---- Run ---------------------------------------------------------------------

rows <- list()

for (s in specs) {

  d <- read.csv(file.path("data", s$file), stringsAsFactors = FALSE)
  d <- d[order(d$country, d$year), ]

  # logs of every strictly positive numeric column
  for (v in names(d)) {
    if (is.numeric(d[[v]]) && v != "year" && all(d[[v]] > 0)) {
      d[[paste0("ln_", v)]] <- log(d[[v]])
    }
  }
  if (!is.null(d$ln_gdp_world)) d$ln_z <- d$ln_gdp_world

  r <- westerlund_test(data = d, yvar = s$y, xvars = s$x,
                       idvar = "country", timevar = "year",
                       constant = TRUE, trend = FALSE,
                       lags = LAG_RANGE, leads = LEAD_RANGE,
                       bootstrap = N_BOOT, lrwindow = LR_WINDOW)

  cat("\n", strrep("=", 62), "\n", sep = "")
  cat(s$label, "\n")
  cat(strrep("=", 62), "\n", sep = "")
  cat(sprintf("  N = %d, T = %d\n",
              length(unique(d$country)), length(unique(d$year))))
  cat(sprintf("  %-4s %10s %18s\n", "", "statistic", "bootstrap p-value"))
  for (st in c("Gt", "Ga", "Pt", "Pa")) {
    cat(sprintf("  %-4s %10.3f %18.3f\n",
                st, r$test_stats[[st]], r$boot_pvals[[st]]))
    rows[[length(rows) + 1]] <- data.frame(
      application = s$label, statistic = st,
      value = round(r$test_stats[[st]], 3),
      boot_p = round(r$boot_pvals[[st]], 3),
      stringsAsFactors = FALSE)
  }
  # The mean-group adjustment speed is the same object the PMG estimator
  # reports, and is printed here for direct comparison with Tables 3 to 5.
  mg <- r$mean_group
  cat(sprintf("  mean-group adjustment speed: %.4f (SE %.4f), t = %.2f\n",
              mg$mg_alpha, mg$se_mg_alpha, mg$mg_alpha / mg$se_mg_alpha))
  rows[[length(rows) + 1]] <- data.frame(
    application = s$label, statistic = "MG adjustment speed",
    value = round(mg$mg_alpha, 4), boot_p = round(mg$se_mg_alpha, 4),
    stringsAsFactors = FALSE)
}

dir.create("output", showWarnings = FALSE)
write.csv(do.call(rbind, rows),
          file.path("output", "table2_panelC_cointegration.csv"),
          row.names = FALSE)


## ---- Defactored re-test ------------------------------------------------------
# The bootstrap p-values above are conservative under strong common factors.
# To establish whether non-rejection is driven by those factors, the tests are
# repeated on cross-sectionally demeaned data. Subtracting the year mean from
# each series removes a single common factor and is the one-factor case of the
# common correlated effects approach of Pesaran (2006).
#
# Note: regressors that are cross-section-invariant (the oil price, the real
# energy price, world output) are identically zero after demeaning and are
# dropped. Where every regressor is invariant, the application cannot be tested
# this way at all, which is reported rather than worked around.

cat("\n", strrep("=", 62), "\n", sep = "")
cat("Defactored re-test (cross-sectionally demeaned)\n")
cat(strrep("=", 62), "\n", sep = "")

for (s in specs) {

  d <- read.csv(file.path("data", s$file), stringsAsFactors = FALSE)
  d <- d[order(d$country, d$year), ]
  for (v in names(d)) {
    if (is.numeric(d[[v]]) && v != "year" && all(d[[v]] > 0)) {
      d[[paste0("ln_", v)]] <- log(d[[v]])
    }
  }
  if (!is.null(d$ln_gdp_world)) d$ln_z <- d$ln_gdp_world

  vars <- c(s$y, s$x)
  for (v in vars) d[[v]] <- d[[v]] - ave(d[[v]], d$year, FUN = mean)

  # keep only regressors that retain variation after demeaning
  keep <- s$x[sapply(s$x, function(v) diff(range(d[[v]])) > 1e-8)]

  cat("\n", s$label, "\n", sep = "")
  if (!length(keep)) {
    cat("  All regressors are cross-section-invariant and vanish under\n")
    cat("  demeaning. This application cannot be tested on defactored data.\n")
    next
  }

  r <- westerlund_test(data = d, yvar = s$y, xvars = keep,
                       idvar = "country", timevar = "year",
                       constant = TRUE, trend = FALSE,
                       lags = LAG_RANGE, leads = LEAD_RANGE,
                       bootstrap = N_BOOT, lrwindow = LR_WINDOW)
  cat("  regressors retained:", paste(keep, collapse = ", "), "\n")
  for (st in c("Gt", "Ga", "Pt", "Pa")) {
    cat(sprintf("  %-4s %10.3f %18.3f\n",
                st, r$test_stats[[st]], r$boot_pvals[[st]]))
  }
}

cat("\n03b_cointegration_westerlund.R complete\n")
