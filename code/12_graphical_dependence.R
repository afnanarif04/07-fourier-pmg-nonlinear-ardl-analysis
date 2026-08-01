################################################################################
# 12_graphical_dependence.R
#
# Graphical Gaussian model of the cross-sectional dependence structure,
# requested by Reviewer 2, comment 2.
#
# The Pesaran (2021) CD statistic reports whether cross-sectional dependence is
# present but says nothing about its shape. A Gaussian graphical model
# characterises the CONDITIONAL dependence structure: an edge between two units
# indicates correlation that survives conditioning on every other unit in the
# panel, and its absence indicates conditional independence.
#
# The distinction matters for the estimators in this paper. Dependence arising
# from a small number of pervasive common factors implies a dense marginal
# correlation matrix but a sparse conditional graph once the factors are
# absorbed. Dependence arising from local or bilateral linkages implies a graph
# whose sparsity does not respond to removing a common factor.
#
# Procedure:
#   1. estimate the unit-level error-correction regression for each economy
#   2. form the N x N correlation matrix of the residuals
#   3. fit a graphical lasso (Friedman, Hastie and Tibshirani, 2008) over a
#      grid of penalties, recording edge density
#   4. repeat on cross-sectionally demeaned data, which removes one common
#      factor, and compare
#
# Writes: output/graphical_dependence.csv
################################################################################

# Working directory must be the repository root (see README).

if (!requireNamespace("glasso", quietly = TRUE)) {
  install.packages("glasso", repos = "https://cloud.r-project.org")
}
suppressMessages(library(glasso))

RHO <- c(0.1, 0.3, 0.5, 0.7)      # sparsity penalties

## ---- Residuals from the unit-level error-correction regression -------------

resid_matrix <- function(d, dep, regs) {
  cs <- unique(d$country)
  out <- NULL
  keep <- c()
  for (cn in cs) {
    x <- d[d$country == cn, ]
    y <- x[[dep]]
    n <- length(y)
    if (n < 8) next
    dy <- diff(y)
    df <- data.frame(dy = dy, yl = y[-n])
    for (r in regs) {
      df[[paste0(r, "_l")]] <- x[[r]][-n]
      df[[paste0("d_", r)]] <- diff(x[[r]])
    }
    # drop regressors with no within-unit variation (cross-section-invariant
    # series are constant within a unit only after demeaning)
    df <- df[, vapply(df, function(z) sd(z) > 1e-10, logical(1)), drop = FALSE]
    if (!"dy" %in% names(df) || ncol(df) < 2) next
    fit <- lm(dy ~ ., data = df)
    out <- cbind(out, residuals(fit))
    keep <- c(keep, cn)
  }
  if (is.null(out)) return(NULL)
  colnames(out) <- keep
  out
}

## ---- Edge density of the fitted graph --------------------------------------

edge_density <- function(R, rho) {
  S <- cor(R)
  g <- tryCatch(glasso(S, rho = rho), error = function(e) NULL)
  if (is.null(g)) return(NA_real_)
  adj <- abs(g$wi) > 1e-6
  diag(adj) <- FALSE
  sum(adj) / (ncol(S) * (ncol(S) - 1))
}

## ---- Applications -----------------------------------------------------------

specs <- list(
  list(file = "oil_gdp_panel.csv",       dep = "ln_gdp",
       regs = c("ln_oil", "ln_z"),       label = "Oil price and output"),
  list(file = "energy_demand_panel.csv", dep = "ln_E",
       regs = c("ln_gdp", "ln_p"),       label = "Aggregate energy demand"),
  list(file = "reer_gdp_panel.csv",      dep = "ln_gdp",
       regs = c("ln_reer"),              label = "REER and output")
)

rows <- list()

for (s in specs) {

  d <- read.csv(file.path("data", s$file), stringsAsFactors = FALSE)
  d <- d[order(d$country, d$year), ]
  for (v in names(d)) {
    if (is.numeric(d[[v]]) && v != "year" && all(d[[v]] > 0)) {
      d[[paste0("ln_", v)]] <- log(d[[v]])
    }
  }
  if (!is.null(d$ln_gdp_world)) d$ln_z <- d$ln_gdp_world
  nobs <- table(d$country)
  d <- d[d$country %in% names(nobs[nobs == max(nobs)]), ]

  # defactored copy: subtract the year mean from each series
  dm <- d
  for (v in c(s$dep, s$regs)) {
    dm[[v]] <- dm[[v]] - ave(dm[[v]], dm$year, FUN = mean)
  }

  R_raw <- resid_matrix(d,  s$dep, s$regs)
  R_dm  <- resid_matrix(dm, s$dep, s$regs)
  if (is.null(R_raw)) next

  S <- cor(R_raw)
  mean_abs <- mean(abs(S[upper.tri(S)]))

  cat("\n", strrep("=", 62), "\n", s$label, "\n", strrep("=", 62), "\n", sep = "")
  cat(sprintf("  N = %d, mean |pairwise residual correlation| = %.3f\n",
              ncol(R_raw), mean_abs))
  cat(sprintf("  %-8s %16s %16s\n", "penalty", "edge density", "after defactoring"))

  for (rho in RHO) {
    e1 <- edge_density(R_raw, rho)
    e2 <- if (is.null(R_dm)) NA_real_ else edge_density(R_dm, rho)
    cat(sprintf("  %-8.1f %16.3f %16s\n", rho, e1,
                ifelse(is.na(e2), "-", sprintf("%.3f", e2))))
    rows[[length(rows) + 1]] <- data.frame(
      application = s$label, N = ncol(R_raw),
      mean_abs_corr = round(mean_abs, 3), penalty = rho,
      edge_density = round(e1, 4),
      edge_density_defactored = ifelse(is.na(e2), NA, round(e2, 4)),
      stringsAsFactors = FALSE)
  }
}

dir.create("output", showWarnings = FALSE)
write.csv(do.call(rbind, rows),
          file.path("output", "graphical_dependence.csv"), row.names = FALSE)

cat("\n12_graphical_dependence.R complete\n")
