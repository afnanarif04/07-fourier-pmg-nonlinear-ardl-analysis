################################################################################
# 08_pretests_table2.R
#
# Regenerates Table 2 of the manuscript (pretest results for the three
# empirical applications) from the rebuilt panels.
#
# Panel A: cross-sectional dependence  - Breusch-Pagan LM, Pesaran scaled LM,
#                                        Pesaran CD (Pesaran, 2021)
# Panel B: panel unit root             - CIPS (Pesaran, 2007) for cross-section
#                                        varying series; IPS (Im et al., 2003)
#                                        for cross-section-invariant series
# Panel C: cointegration               - Pedroni (2004) panel ADF and group ADF
# Panel D: slope homogeneity           - Pesaran & Yamagata (2008) Delta and
#                                        adjusted Delta
#
# Reads:  data/oil_gdp_panel.csv, data/energy_demand_panel.csv,
#         data/reer_gdp_panel.csv
# Writes: table2_pretests.csv
#
# Run AFTER 00_build_empirical_panels.R and BEFORE writing Section 5.
################################################################################

# Working directory must be the repository root (see README).

suppressMessages(library(plm))

## ---- Helpers ----------------------------------------------------------------

stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.01) "***" else if (p < 0.05) "**" else if (p < 0.10) "*" else ""
}

fmt <- function(stat, p) sprintf("%.3f%s", stat, stars(p))

# Is a series cross-section invariant (identical across units in every year)?
# The oil price, the real energy price and world GDP per capita are common to
# all units, so CIPS cannot be applied and IPS is used instead.
is_invariant <- function(df, var) {
  agg <- tapply(df[[var]], df$year, function(z) diff(range(z)))
  all(agg < 1e-8)
}

## ---- Panel A: cross-sectional dependence -----------------------------------
# Applied to the residuals of the unit-specific ADF-style auxiliary regression
# of the dependent variable, following standard practice.

cd_tests <- function(df, dep) {
  pd  <- pdata.frame(df, index = c("country", "year"))
  fml <- as.formula(paste(dep, "~ lag(", dep, ", 1)"))
  mod <- plm(fml, data = pd, model = "within")

  bp  <- tryCatch(pcdtest(mod, test = "lm"),      error = function(e) NULL)
  slm <- tryCatch(pcdtest(mod, test = "sclm"),    error = function(e) NULL)
  cd  <- tryCatch(pcdtest(mod, test = "cd"),      error = function(e) NULL)

  list(
    bp  = if (is.null(bp))  NA else fmt(unname(bp$statistic),  bp$p.value),
    slm = if (is.null(slm)) NA else fmt(unname(slm$statistic), slm$p.value),
    cd  = if (is.null(cd))  NA else fmt(unname(cd$statistic),  cd$p.value)
  )
}

## ---- Panel B: panel unit root ----------------------------------------------

# CIPS: cross-sectionally augmented IPS (Pesaran, 2007), constant only.
cips_stat <- function(df, var, lags = 1L) {
  pd <- pdata.frame(df[, c("country", "year", var)], index = c("country", "year"))
  r  <- tryCatch(cipstest(pd[[var]], lags = lags, type = "drift",
                          model = "cmg", truncated = TRUE),
                 error = function(e) NULL)
  if (is.null(r)) return(c(NA, NA))
  c(unname(r$statistic), r$p.value)
}

# IPS: used where the series is cross-section invariant and CIPS is undefined.
ips_stat <- function(df, var, lags = 1L) {
  pd <- pdata.frame(df[, c("country", "year", var)], index = c("country", "year"))
  r  <- tryCatch(purtest(pd[[var]], test = "ips", exo = "intercept", lags = lags),
                 error = function(e) NULL)
  if (is.null(r)) return(c(NA, NA))
  c(unname(r$statistic$statistic), r$statistic$p.value)
}

# Reports the statistic in levels and then in first differences.
unit_root_pair <- function(df, var, invariant) {
  f <- if (invariant) ips_stat else cips_stat
  lv <- f(df, var)
  d  <- df
  d[[paste0("d_", var)]] <- ave(d[[var]], d$country,
                                FUN = function(z) c(NA, diff(z)))
  d  <- d[!is.na(d[[paste0("d_", var)]]), ]
  fd <- f(d, paste0("d_", var))
  c(level = sprintf("%.3f%s", lv[1], stars(lv[2])),
    diff  = sprintf("%.3f%s", fd[1], stars(fd[2])))
}

## ---- Panel C: Pedroni cointegration ----------------------------------------
# NOT COMPUTED HERE. Pedroni's panel-ADF and group-ADF statistics require the
# tabulated adjustment moments from Pedroni (1999, Table 2), which vary with
# the number of regressors. No verified R implementation exists on CRAN, and
# these constants must not be guessed. Compute in RStudio with a verified
# routine (e.g. Stata xtcointtest pedroni, or EViews panel cointegration) and
# insert the values into Table 2 manually.

pedroni_adf <- function(df, dep, regs) {
  c(panel = "[compute in RStudio]", group = "[compute in RStudio]")
}

## ---- Panel D: Pesaran-Yamagata slope homogeneity ---------------------------
# Applied to the ARDL(1,1) error-correction form actually estimated, not to the
# levels regression: the test assumes stationary regressors, and applying it to
# I(1) levels inflates the statistic by orders of magnitude.
#
# S = sum_i (b_i - b_WFE)' (X_i' M_tau X_i / s2_i) (b_i - b_WFE)
# Delta     = sqrt(N) (S/N - k) / sqrt(2k)
# Delta_adj = sqrt(N) (S/N - k) / sqrt(2k(T-k-1)/(T+1))

delta_core <- function(d, dep, regs) {
  k  <- length(regs); Ns <- unique(d$country); N <- length(Ns)
  Tb <- min(table(d$country)); dm <- function(z) z - mean(z)
  b_i <- list(); s2 <- c(); XX <- list()
  for (cn in Ns) {
    idx <- d$country == cn
    X <- as.matrix(d[idx, regs, drop = FALSE]); y <- d[[dep]][idx]
    Xd <- apply(X, 2, dm); yd <- dm(y)
    b <- solve(crossprod(Xd), crossprod(Xd, yd)); e <- yd - Xd %*% b
    b_i[[cn]] <- b; s2[cn] <- sum(e^2) / (length(y) - k - 1)
    XX[[cn]] <- crossprod(Xd)
  }
  A <- 0; B <- 0
  for (cn in Ns) { A <- A + XX[[cn]] / s2[cn]
                   B <- B + XX[[cn]] %*% b_i[[cn]] / s2[cn] }
  b_w <- solve(A, B); S <- 0
  for (cn in Ns) { dl <- b_i[[cn]] - b_w
                   S <- S + as.numeric(t(dl) %*% XX[[cn]] %*% dl / s2[cn]) }
  v <- 2 * k * (Tb - k - 1) / (Tb + 1)
  c(Delta = sqrt(N) * (S / N - k) / sqrt(2 * k),
    Delta_adj = sqrt(N) * (S / N - k) / sqrt(v))
}

# Builds the ARDL(1,1) error-correction regressors.
make_ec <- function(d, dep, xs) {
  d <- d[order(d$country, d$year), ]
  d$dy    <- ave(d[[dep]], d$country, FUN = function(z) c(NA, diff(z)))
  d$y_lag <- ave(d[[dep]], d$country, FUN = function(z) c(NA, head(z, -1)))
  for (x in xs) {
    d[[paste0(x, "_lag")]] <- ave(d[[x]], d$country,
                                  FUN = function(z) c(NA, head(z, -1)))
    d[[paste0("d_", x)]]   <- ave(d[[x]], d$country,
                                  FUN = function(z) c(NA, diff(z)))
  }
  d[complete.cases(d[, c("dy", "y_lag", paste0(xs, "_lag"),
                         paste0("d_", xs))]), ]
}

delta_test <- function(df, dep, regs) {
  dd <- make_ec(df, dep, regs)
  rg <- c("y_lag", paste0(regs, "_lag"), paste0("d_", regs))
  r  <- delta_core(dd, "dy", rg)
  pv <- 2 * (1 - pnorm(abs(r)))
  c(delta = sprintf("%.3f%s", r[["Delta"]],     stars(pv[["Delta"]])),
    adj   = sprintf("%.3f%s", r[["Delta_adj"]], stars(pv[["Delta_adj"]])))
}

## ---- Load and prepare the three panels -------------------------------------

d1 <- read.csv("data/oil_gdp_panel.csv", stringsAsFactors = FALSE)
d1$ln_gdp <- log(d1$gdp); d1$ln_oil <- log(d1$oil); d1$ln_z <- log(d1$gdp_world)

d2 <- read.csv("data/energy_demand_panel.csv", stringsAsFactors = FALSE)
d2$ln_E <- log(d2$E); d2$ln_p <- log(d2$p); d2$ln_gdp <- log(d2$gdp)

d3 <- read.csv("data/reer_gdp_panel.csv", stringsAsFactors = FALSE)
d3$ln_gdp <- log(d3$gdp); d3$ln_reer <- log(d3$reer)

apps <- list(
  list(nm = "oil price",  d = d1, dep = "ln_gdp",
       regs = c("ln_oil", "ln_z"),
       show = c("ln_gdp", "ln_oil", "ln_z")),
  list(nm = "energy",     d = d2, dep = "ln_E",
       regs = c("ln_gdp", "ln_p"),
       show = c("ln_E", "ln_gdp", "ln_p")),
  list(nm = "REER-GDP",   d = d3, dep = "ln_gdp",
       regs = c("ln_reer"),
       show = c("ln_gdp", "ln_reer"))
)

## ---- Run --------------------------------------------------------------------

out <- list()

for (a in apps) {
  cat("\n=====================", a$nm, "=====================\n")
  cat(sprintf("N = %d, T = %d\n",
              length(unique(a$d$country)), length(unique(a$d$year))))

  cd <- cd_tests(a$d, a$dep)
  cat(sprintf("A. CD  : BP-LM = %s | scaled LM = %s | CD = %s\n",
              cd$bp, cd$slm, cd$cd))

  cat("B. Unit root (level / first difference):\n")
  ur <- list()
  for (v in a$show) {
    inv <- is_invariant(a$d, v)
    p   <- unit_root_pair(a$d, v, inv)
    ur[[v]] <- p
    cat(sprintf("   %-10s %-6s  %10s  %10s\n", v,
                if (inv) "IPS" else "CIPS", p["level"], p["diff"]))
  }

  pe <- pedroni_adf(a$d, a$dep, a$regs)
  cat(sprintf("C. Pedroni: panel ADF = %s | group ADF = %s\n",
              pe["panel"], pe["group"]))

  dl <- delta_test(a$d, a$dep, a$regs)
  cat(sprintf("D. Slope homogeneity: Delta = %s | adj Delta = %s\n",
              dl["delta"], dl["adj"]))

  out[[a$nm]] <- list(cd = cd, ur = ur, pe = pe, dl = dl)
}

## ---- Write ------------------------------------------------------------------

rows <- list()
for (nm in names(out)) {
  o <- out[[nm]]
  rows[[length(rows) + 1]] <- data.frame(
    application = nm, panel = "A", test = "Breusch-Pagan LM", statistic = o$cd$bp)
  rows[[length(rows) + 1]] <- data.frame(
    application = nm, panel = "A", test = "Pesaran scaled LM", statistic = o$cd$slm)
  rows[[length(rows) + 1]] <- data.frame(
    application = nm, panel = "A", test = "Pesaran CD", statistic = o$cd$cd)
  for (v in names(o$ur)) {
    rows[[length(rows) + 1]] <- data.frame(
      application = nm, panel = "B", test = paste0(v, " (level)"),
      statistic = o$ur[[v]]["level"])
    rows[[length(rows) + 1]] <- data.frame(
      application = nm, panel = "B", test = paste0(v, " (first diff)"),
      statistic = o$ur[[v]]["diff"])
  }
  rows[[length(rows) + 1]] <- data.frame(
    application = nm, panel = "C", test = "Pedroni panel ADF", statistic = o$pe["panel"])
  rows[[length(rows) + 1]] <- data.frame(
    application = nm, panel = "C", test = "Pedroni group ADF", statistic = o$pe["group"])
  rows[[length(rows) + 1]] <- data.frame(
    application = nm, panel = "D", test = "Delta", statistic = o$dl["delta"])
  rows[[length(rows) + 1]] <- data.frame(
    application = nm, panel = "D", test = "Adjusted Delta", statistic = o$dl["adj"])
}

tab <- do.call(rbind, rows)
dir.create("output", showWarnings = FALSE)
write.csv(tab, file.path("output", "table2_pretests.csv"), row.names = FALSE)

cat("\n03_prelim_tests.R complete\n")

