################################################################################
# 01_packages_data.R  -- packages, estimator library, panel loading
#
# Sourced first by 00_run_all.R and available to every downstream script.
# Working directory must be the repository root.
#
# Creates in the global environment:
#   oil_panel, energy_panel, reer_panel   raw panels as read from data/
#   panel_dims                            N and T for each application
# and loads the estimator library (pmg_estimator, pmg_hpj, pmg_spj,
# partial_sums, fpmg_select_frequency, wald_symmetry).
################################################################################

# Working directory must be the repository root (see README).

## ---- Packages ---------------------------------------------------------------
# plm    : cross-sectional dependence and panel unit-root tests (Table 2)
# ggplot2: figures
# jsonlite: only needed by 02_build_panels.R, which rebuilds the panels
# Westerlund: error-correction panel cointegration tests (Table 2, Panel C)

required_pkgs <- c("plm", "ggplot2", "jsonlite", "Westerlund")

for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing missing package: ", p)
    install.packages(p, repos = "https://cloud.r-project.org")
  }
}

suppressMessages({
  library(plm)
  library(ggplot2)
})

## ---- Estimator library ------------------------------------------------------
# Defines the PMG, HPJ-PMG, SPJ-PMG, PMG-NARDL, HPJ-NARDL and FPMG-NARDL
# estimators, the demeaned partial-sum construction, the AIC frequency
# selector, and the Wald test of long-run symmetry.

source("code/estimator_functions.R")

## ---- Panels -----------------------------------------------------------------

read_panel <- function(f) {
  path <- file.path("data", f)
  if (!file.exists(path)) {
    stop("Missing data file: ", path,
         ". Run source(\"code/02_build_panels.R\") to rebuild it.")
  }
  d <- read.csv(path, stringsAsFactors = FALSE)
  d[order(d$country, d$year), ]
}

oil_panel    <- read_panel("oil_gdp_panel.csv")
energy_panel <- read_panel("energy_demand_panel.csv")
reer_panel   <- read_panel("reer_gdp_panel.csv")

panel_dims <- data.frame(
  application = c("oil price", "energy demand", "REER-GDP"),
  N = c(length(unique(oil_panel$country)),
        length(unique(energy_panel$country)),
        length(unique(reer_panel$country))),
  T = c(length(unique(oil_panel$year)),
        length(unique(energy_panel$year)),
        length(unique(reer_panel$year))),
  first_year = c(min(oil_panel$year), min(energy_panel$year), min(reer_panel$year)),
  last_year  = c(max(oil_panel$year), max(energy_panel$year), max(reer_panel$year)),
  stringsAsFactors = FALSE
)

cat("Panels loaded:\n")
print(panel_dims, row.names = FALSE)
cat("\n01_packages_data.R complete\n\n")
