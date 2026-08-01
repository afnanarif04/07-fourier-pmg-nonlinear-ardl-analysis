################################################################################
# 00_run_all.R  -- Master replication script
#
# Set the working directory to the REPOSITORY ROOT (the folder containing
# code/, data/, output/ and figures/) before running, then:
#
#   source("code/00_run_all.R")
#
# All scripts write to output/ or figures/. Nothing is written outside the
# repository. Each script is wrapped in tryCatch, so a failure in one step does
# not abort the remaining steps.
################################################################################

rm(list = ls())
set.seed(20260726)

code_dir <- "code"

# 02_build_panels.R is EXCLUDED from the default run: it downloads the three
# panels from the World Bank, FRED and BIS, which requires an internet
# connection and takes several minutes. The resulting CSVs are already supplied
# in data/. Run it manually to rebuild them from source.
#
# 08_monte_carlo.R is also EXCLUDED by default: the full grid is 25 (N,T) cells
# at 1,000 replications and takes several hours. Run it manually to reproduce
# Tables B1 to B7.
#
# 03b_cointegration_westerlund.R is EXCLUDED by default as well. Its bootstrap
# is the slowest step in the package, taking upwards of half an hour, and it is
# needed only for Panel C of Table 1. Run it manually when that panel is
# required.

scripts <- c(
  "01_packages_data.R",     # packages, estimator library, panel loading
  "03_prelim_tests.R",      # Table 1, Panels A, B and D
  "04_oil_gdp.R",           # Table 2  -- oil-price application
  "05_energy_demand.R",     # Table 3  -- energy demand application
  "06_reer_gdp.R",          # Table 4  -- REER application
  "10_full_tables.R",       # Tables 2-4 as a single tidy coefficient file
  "07_fourier_sensitivity.R", # Fourier frequency sensitivity check
  "11_forecast_evaluation.R", # Table B8 -- out-of-sample forecasts
  "12_graphical_dependence.R", # dependence structure diagnostic (Section 5.4)
  "09_figures.R"            # Figures 1-6
)

dir.create("output",  showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

cat("\n", strrep("=", 68), "\n", sep = "")
cat("Replication run started: ", format(Sys.time()), "\n", sep = "")
cat(strrep("=", 68), "\n\n", sep = "")

# Console output of each script is echoed AND saved to output/log_<script>.txt,
# so the numbers behind every table are recoverable without re-running.
# The loop variables are dot-prefixed because each script is sourced into the
# global environment and several of them use short names such as "s" and "i"
# internally; a plain loop variable would be silently overwritten mid-run.
for (.script in scripts) {
  cat(sprintf("--- Running %-30s", .script))
  .t0  <- proc.time()["elapsed"]
  .log <- character(0)
  .out <- file.path("output",
                    paste0("log_", sub("\\.R$", "", .script), ".txt"))
  tryCatch(
    .log <- capture.output(
      source(file.path(code_dir, .script), echo = FALSE, local = FALSE)
    ),
    error = function(e) cat("\n  *** ERROR:", conditionMessage(e), "\n")
  )
  try(writeLines(.log, .out), silent = TRUE)
  cat(sprintf(" [%.1f s]\n", proc.time()["elapsed"] - .t0))
}

cat("\n", strrep("=", 68), "\n", sep = "")
cat("Complete. Tables are in output/, figures in figures/.\n")
cat("Slow steps, excluded above, run individually if needed:\n")
cat("  panels from public sources  source(\"code/02_build_panels.R\")  minutes\n")
cat("  cointegration bootstrap     source(\"code/03b_cointegration_westerlund.R\")  ~30 min\n")
cat("  Monte Carlo, Tables B1-B7   source(\"code/08_monte_carlo.R\")  hours\n")
cat(strrep("=", 68), "\n", sep = "")
