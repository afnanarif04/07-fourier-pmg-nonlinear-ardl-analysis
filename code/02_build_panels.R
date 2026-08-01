################################################################################
# 00_build_empirical_panels.R
#
# Rebuilds the three empirical panel datasets used in Sections 5.1-5.3 of the
# accompanying paper from open, publicly available sources.
#
# Produces, in the SAME folder as this script:
#   oil_gdp_panel.csv        country, year, gdp, oil, gdp_world
#   energy_demand_panel.csv  country, year, E,   p,   gdp
#   reer_gdp_panel.csv       country, year, gdp, reer
#   panel_country_lists.csv  country membership of each panel (for the
#                            appendix table the manuscript currently lacks)
#
# Sources (all open access, no API key required):
#   World Bank WDI  NY.GDP.PCAP.KD        real GDP per capita, constant 2015 USD
#   World Bank WDI  EG.USE.PCAP.KG.OE     energy use per capita, kg oil equiv.
#   FRED            MCOILBRENTEU          Brent crude, USD/barrel, monthly
#   FRED            CPIAUCSL              US CPI, deflator for the real oil price
#   FRED/BIS        RB<ISO2>BIS           real broad effective exchange rate
#
# NOTE ON SUBFOLDERS: scripts 02/03/05/07 read from "data/<file>.csv".  This
# script writes to the flat folder per the house style.  Either move the three
# CSVs into a "data" subfolder, or edit the read.csv() paths in 02/03/05/07.
#
# Run this BEFORE 02_replicate_oil_gdp.R, 03_replicate_energy_demand.R,
# 05_replicate_reer_gdp.R and 07_fourier_frequency_sensitivity.R.
################################################################################

## ---- 0. Working directory ---------------------------------------------------
# Always run first so relative paths resolve to the script's own folder.
# Working directory must be the repository root (see README).

library(jsonlite)

## ---- 1. Parameters ----------------------------------------------------------

YEAR_MIN <- 1992L                       # first calendar year requested
YEAR_MAX <- 2024L                       # last calendar year requested

# OECD membership, ISO3 codes. Used as the candidate pool for all three panels;
# the balanced-panel filter below determines final N in each application.
OECD_ISO3 <- c("AUS","AUT","BEL","CAN","CHL","COL","CRI","CZE","DNK","EST",
               "FIN","FRA","DEU","GRC","HUN","ISL","IRL","ISR","ITA","JPN",
               "KOR","LVA","LTU","LUX","MEX","NLD","NZL","NOR","POL","PRT",
               "SVK","SVN","ESP","SWE","CHE","TUR","GBR","USA")

# Major oil exporters, excluded from the oil-price application only, so that
# the oil price enters unambiguously as a cost shock (Section 5.1).
OIL_EXPORTERS <- c("NOR","CAN","MEX","COL","USA","AUS")

# ISO3 -> ISO2 map, needed to build the FRED/BIS REER series codes RB<ISO2>BIS.
ISO3_TO_ISO2 <- c(AUS="AU",AUT="AT",BEL="BE",CAN="CA",CHL="CL",COL="CO",
                  CRI="CR",CZE="CZ",DNK="DK",EST="EE",FIN="FI",FRA="FR",
                  DEU="DE",GRC="GR",HUN="HU",ISL="IS",IRL="IE",ISR="IL",
                  ITA="IT",JPN="JP",KOR="KR",LVA="LV",LTU="LT",LUX="LU",
                  MEX="MX",NLD="NL",NZL="NZ",NOR="NO",POL="PL",PRT="PT",
                  SVK="SK",SVN="SI",ESP="ES",SWE="SE",CHE="CH",TUR="TR",
                  GBR="GB",USA="US")

## ---- 2. Download helpers ----------------------------------------------------

# World Bank WDI: one indicator, one economy, returned as year/value.
wdi_fetch <- function(iso3, indicator) {
  url <- sprintf(paste0("https://api.worldbank.org/v2/country/%s/indicator/%s",
                        "?format=json&date=%d:%d&per_page=500"),
                 iso3, indicator, YEAR_MIN, YEAR_MAX)
  raw <- tryCatch(fromJSON(url), error = function(e) NULL)      # Rule 11
  if (is.null(raw) || length(raw) < 2 || is.null(raw[[2]])) return(NULL)
  d <- raw[[2]]
  if (!all(c("date", "value") %in% names(d))) return(NULL)
  out <- data.frame(year  = as.integer(d$date),
                    value = as.numeric(d$value),
                    stringsAsFactors = FALSE)
  out <- out[!is.na(out$value), ]
  if (nrow(out) == 0) return(NULL)
  out[order(out$year), ]
}

# FRED: one series as CSV, no API key required. Monthly series are collapsed
# to calendar-year means before being returned.
fred_fetch_annual <- function(series_id) {
  url <- sprintf("https://fred.stlouisfed.org/graph/fredgraph.csv?id=%s",
                 series_id)
  d <- tryCatch(read.csv(url, stringsAsFactors = FALSE),                # Rule 11
                error = function(e) NULL)
  if (is.null(d) || ncol(d) < 2) return(NULL)
  names(d) <- c("date", "value")
  d$value <- suppressWarnings(as.numeric(d$value))
  d$year  <- as.integer(substr(d$date, 1, 4))
  d <- d[!is.na(d$value) & d$year >= YEAR_MIN & d$year <= YEAR_MAX, ]
  if (nrow(d) == 0) return(NULL)
  ag <- aggregate(value ~ year, data = d, FUN = mean)
  ag[order(ag$year), ]
}

# Keeps only economies observed in EVERY year of the modal (longest) span,
# reproducing the balanced-panel filter already applied inside scripts 02/03/05.
balance_panel <- function(df) {
  tab   <- table(df$country)
  T_max <- max(tab)
  keep  <- names(tab[tab == T_max])
  df    <- df[df$country %in% keep, ]
  df[order(df$country, df$year), ]
}

## ---- 3. Common (cross-section-invariant) series -----------------------------
# The oil price, the real energy price, and world GDP per capita are common to
# all economies. This is why Table 2 of the manuscript applies the IPS test,
# not CIPS, to these three variables.

cat("Downloading common series...\n")

brent   <- fred_fetch_annual("MCOILBRENTEU")   # Brent, USD/barrel, nominal
us_cpi  <- fred_fetch_annual("CPIAUCSL")       # US CPI, deflator
stopifnot(!is.null(brent), !is.null(us_cpi))

# Real Brent price, rebased so that the deflator equals 100 in YEAR_MIN.
cpi_base   <- us_cpi$value[us_cpi$year == YEAR_MIN]
common_oil <- merge(brent, us_cpi, by = "year", suffixes = c("_oil", "_cpi"))
common_oil$oil_real <- common_oil$value_oil / (common_oil$value_cpi / cpi_base)
common_oil <- common_oil[, c("year", "oil_real")]

# Real world GDP per capita, WDI aggregate "WLD".
wld <- wdi_fetch("WLD", "NY.GDP.PCAP.KD")
stopifnot(!is.null(wld))
names(wld)[2] <- "gdp_world"

cat(sprintf("  Brent (real): %d-%d | World GDP pc: %d-%d\n",
            min(common_oil$year), max(common_oil$year),
            min(wld$year), max(wld$year)))

## ---- 4. Country-level series ------------------------------------------------

cat("Downloading country series (this takes a few minutes)...\n")

gdp_list <- list()   # real GDP per capita
eng_list <- list()   # energy use per capita
rer_list <- list()   # real broad effective exchange rate

for (iso3 in OECD_ISO3) {

  g <- wdi_fetch(iso3, "NY.GDP.PCAP.KD")
  if (!is.null(g)) {
    gdp_list[[iso3]] <- data.frame(country = iso3, year = g$year,
                                   gdp = g$value, stringsAsFactors = FALSE)
  }

  e <- wdi_fetch(iso3, "EG.USE.PCAP.KG.OE")
  if (!is.null(e)) {
    eng_list[[iso3]] <- data.frame(country = iso3, year = e$year,
                                   E = e$value, stringsAsFactors = FALSE)
  }

  iso2 <- ISO3_TO_ISO2[[iso3]]
  r <- fred_fetch_annual(sprintf("RB%sBIS", iso2))
  if (!is.null(r)) {
    rer_list[[iso3]] <- data.frame(country = iso3, year = r$year,
                                   reer = r$value, stringsAsFactors = FALSE)
  }

  cat(sprintf("  %s  gdp:%s  energy:%s  reer:%s\n", iso3,
              ifelse(is.null(g), "-", "y"),
              ifelse(is.null(e), "-", "y"),
              ifelse(is.null(r), "-", "y")))
}

gdp_all <- do.call(rbind, gdp_list)
eng_all <- do.call(rbind, eng_list)
rer_all <- do.call(rbind, rer_list)

## ---- 5. Panel 1: asymmetric oil-price effect on real GDP (Section 5.1) ------
# GDP per capita explained by the real oil price and world GDP per capita.
# Major oil exporters excluded so oil enters as a cost shock.

oil_panel <- gdp_all[!(gdp_all$country %in% OIL_EXPORTERS), ]
oil_panel <- merge(oil_panel, common_oil, by = "year")
oil_panel <- merge(oil_panel, wld,        by = "year")
names(oil_panel)[names(oil_panel) == "oil_real"] <- "oil"
oil_panel <- oil_panel[, c("country", "year", "gdp", "oil", "gdp_world")]
oil_panel <- balance_panel(oil_panel)

## ---- 6. Panel 2: aggregate energy demand (Section 5.2) ---------------------
# Energy use per capita explained by income and the real energy price. The
# real energy price is the real Brent series, common across economies.

eng_panel <- merge(eng_all, gdp_all, by = c("country", "year"))
eng_panel <- merge(eng_panel, common_oil, by = "year")
names(eng_panel)[names(eng_panel) == "oil_real"] <- "p"
eng_panel <- eng_panel[, c("country", "year", "E", "p", "gdp")]
eng_panel <- balance_panel(eng_panel)

## ---- 7. Panel 3: real effective exchange rate and output (Section 5.3) ------
# GDP per capita explained by the real broad effective exchange rate.
# BIS broad REER indices begin in 1994, so this panel starts one year later
# than the other two.

reer_panel <- merge(gdp_all, rer_all, by = c("country", "year"))
reer_panel <- reer_panel[, c("country", "year", "gdp", "reer")]
reer_panel <- balance_panel(reer_panel)

## ---- 8. Write output --------------------------------------------------------

write.csv(oil_panel,  file.path("data", "oil_gdp_panel.csv"),       row.names = FALSE)
write.csv(eng_panel,  file.path("data", "energy_demand_panel.csv"), row.names = FALSE)
write.csv(reer_panel, file.path("data", "reer_gdp_panel.csv"),      row.names = FALSE)

# Country membership, for the appendix table the manuscript currently lacks.
memb <- rbind(
  data.frame(panel = "oil_gdp",       country = sort(unique(oil_panel$country))),
  data.frame(panel = "energy_demand", country = sort(unique(eng_panel$country))),
  data.frame(panel = "reer_gdp",      country = sort(unique(reer_panel$country)))
)
write.csv(memb, file.path("data", "panel_country_lists.csv"), row.names = FALSE)

## ---- 9. Report --------------------------------------------------------------

report <- function(nm, d) {
  cat(sprintf("%-22s N = %3d   T = %2d   %d-%d   obs = %d\n", nm,
              length(unique(d$country)),
              length(unique(d$year)),
              min(d$year), max(d$year), nrow(d)))
}

cat("\n================ PANELS BUILT ================\n")
report("oil_gdp_panel",       oil_panel)
report("energy_demand_panel", eng_panel)
report("reer_gdp_panel",      reer_panel)
cat("=============================================\n")
cat("Panels built. Move the three CSVs into the folder scripts 02/03/05 read\n")
cat("from, then run 02_replicate_oil_gdp.R next.\n")
