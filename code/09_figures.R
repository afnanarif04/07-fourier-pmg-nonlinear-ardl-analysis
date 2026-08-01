################################################################################
# 09_figures.R
#
# Regenerates Figures 1-6 of the manuscript from the rebuilt panels.
#
#   Figure 1  Asymmetric decomposition of the oil price          (8 economies)
#   Figure 2  De-trended GDP vs fitted Fourier component         (8 economies)
#   Figure 3  Asymmetric decomposition of the energy price       (8 economies)
#   Figure 4  De-trended energy consumption vs Fourier component (8 economies)
#   Figure 5  Asymmetric decomposition of the REER               (8 economies)
#   Figure 6  Long-run output deviation vs Fourier component     (8 economies)
#
# Reads:  data/oil_gdp_panel.csv, data/energy_demand_panel.csv,
#         data/reer_gdp_panel.csv
# Writes: figure_1_oil_decomposition.png ... figure_6_reer_fourier.png
#
# Run AFTER 08_pretests_table2.R.
################################################################################

# Working directory must be the repository root (see README).

suppressMessages(library(ggplot2))

## ---- Shared settings --------------------------------------------------------

# Eight representative economies, chosen for coverage across the three panels.
PANEL_COUNTRIES <- c("DEU", "FRA", "GBR", "ITA", "ESP", "JPN", "KOR", "CHE")

# No in-figure title; the manuscript caption supplies it. White background,
# linetype as the primary signal so the figure survives greyscale printing.
fig_theme <- theme_bw(base_size = 9) +
  theme(legend.position    = "bottom",
        legend.title       = element_blank(),
        legend.key.width   = unit(1.2, "cm"),
        panel.grid.minor   = element_blank(),
        strip.background   = element_rect(fill = "grey92", colour = NA))

zstd <- function(z) (z - mean(z, na.rm = TRUE)) / sd(z, na.rm = TRUE)

# Demeaned partial sums, matching Lemma 1 (the demeaning is required; raw
# cumulative sums produce a code-theory mismatch).
partial_sums <- function(x) {
  dx <- c(0, diff(x))
  dx <- dx - mean(dx)
  list(plus = cumsum(pmax(dx, 0)), minus = cumsum(pmin(dx, 0)))
}

# Set FIG_DEVICE to "tiff" for journal submission (most publishers
# accept .ps, .eps, .tif or .jpeg, but not .png), or to "png"
# for a quick on-screen check.
FIG_DEVICE <- "tiff"

save_fig <- function(p, file) {
  dir.create("figures", showWarnings = FALSE)
  file <- sub("\\.png$", paste0(".", FIG_DEVICE), file)
  args <- list(filename = file.path("figures", file), plot = p,
               width = 7, height = 4.5, dpi = 300, bg = "white")
  if (FIG_DEVICE == "tiff") args$compression <- "lzw"   # keeps file size sane
  do.call(ggsave, args)
  cat("  wrote", file, "\n")
}

## ---- Fourier helper ---------------------------------------------------------
# Fits y_it on a unit intercept, a linear trend, and the k-frequency Fourier
# pair, returning the de-trended series and the fitted Fourier component.

fourier_fit <- function(y, k) {
  Tn <- length(y); t <- seq_len(Tn)
  s  <- sin(2 * pi * k * t / Tn); cc <- cos(2 * pi * k * t / Tn)
  m1 <- lm(y ~ t)                          # de-trend
  yd <- residuals(m1)
  m2 <- lm(yd ~ s + cc)                    # Fourier component
  list(detrended = yd, fitted = fitted(m2))
}

## ---- Decomposition figure builder ------------------------------------------

decomp_figure <- function(df, series_var, level_var, lab_plus, lab_minus,
                          lab_level, file) {
  d <- df[df$country %in% PANEL_COUNTRIES, ]
  d <- d[order(d$country, d$year), ]
  out <- list()
  for (cn in unique(d$country)) {
    idx <- d$country == cn
    ps  <- partial_sums(log(d[[series_var]][idx]))
    out[[cn]] <- rbind(
      data.frame(country = cn, year = d$year[idx],
                 value = zstd(log(d[[level_var]][idx])), series = lab_level),
      data.frame(country = cn, year = d$year[idx],
                 value = zstd(ps$plus),  series = lab_plus),
      data.frame(country = cn, year = d$year[idx],
                 value = zstd(abs(ps$minus)), series = lab_minus))
  }
  pd <- do.call(rbind, out)
  pd$series <- factor(pd$series, levels = c(lab_level, lab_plus, lab_minus))

  p <- ggplot(pd, aes(year, value, colour = series, linetype = series)) +
    geom_line(linewidth = 0.45) +
    facet_wrap(~ country, ncol = 4) +
    scale_colour_manual(values = c("grey15", "#B2182B", "#2166AC")) +
    scale_linetype_manual(values = c("solid", "dotted", "dotdash")) +
    labs(x = NULL, y = "Standardised") +
    fig_theme
  save_fig(p, file)
}

## ---- Fourier figure builder -------------------------------------------------

fourier_figure <- function(df, var, k, file, ylab) {
  d <- df[df$country %in% PANEL_COUNTRIES, ]
  d <- d[order(d$country, d$year), ]
  out <- list()
  for (cn in unique(d$country)) {
    idx <- d$country == cn
    ff  <- fourier_fit(log(d[[var]][idx]), k)
    out[[cn]] <- rbind(
      data.frame(country = cn, year = d$year[idx],
                 value = ff$detrended, series = "De-trended series"),
      data.frame(country = cn, year = d$year[idx],
                 value = ff$fitted, series = sprintf("Fourier component (k = %d)", k)))
  }
  pd <- do.call(rbind, out)

  p <- ggplot(pd, aes(year, value, colour = series, linetype = series)) +
    geom_line(linewidth = 0.45) +
    facet_wrap(~ country, ncol = 4) +
    scale_colour_manual(values = c("grey15", "#B2182B")) +
    scale_linetype_manual(values = c("solid", "dashed")) +
    labs(x = NULL, y = ylab) +
    fig_theme
  save_fig(p, file)
}

## ---- Load --------------------------------------------------------------------

d1 <- read.csv("data/oil_gdp_panel.csv",       stringsAsFactors = FALSE)
d2 <- read.csv("data/energy_demand_panel.csv", stringsAsFactors = FALSE)
d3 <- read.csv("data/reer_gdp_panel.csv",      stringsAsFactors = FALSE)

cat("Building figures...\n")

## ---- Figures ------------------------------------------------------------------

# Figure 1: oil-price decomposition against GDP.
decomp_figure(d1, "oil", "gdp", "OIL+", "|OIL-|", "GDP per capita",
              "figure_1_oil_decomposition.png")

# Figure 2: de-trended GDP against the fitted Fourier component, k = 1
# (AIC selects k = 1 for this application on the rebuilt panel).
fourier_figure(d1, "gdp", 1L, "figure_2_gdp_fourier.png", "De-trended log GDP")

# Figure 3: energy-price decomposition against energy consumption.
decomp_figure(d2, "p", "E", "P+", "|P-|", "Energy per capita",
              "figure_3_energy_decomposition.png")

# Figure 4: de-trended energy consumption against the Fourier component, k = 1.
fourier_figure(d2, "E", 1L, "figure_4_energy_fourier.png",
               "De-trended log energy use")

# Figure 5: REER decomposition against GDP.
decomp_figure(d3, "reer", "gdp", "REER+", "|REER-|", "GDP per capita",
              "figure_5_reer_decomposition.png")

# Figure 6: de-trended GDP against the Fourier component in the REER panel.
fourier_figure(d3, "gdp", 1L, "figure_6_reer_fourier.png",
               "De-trended log GDP")

cat("\nAll six figures written at 300 dpi.\n")
cat("Figures written as", FIG_DEVICE, "-- set FIG_DEVICE at the top of this\n")
cat("script to change format.\n")
