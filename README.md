# Replication package

Estimation and inference for long-run relationships in dynamic heterogeneous
panels. The package implements a pooled mean group autoregressive distributed
lag estimator, two finite-sample jackknife bias corrections, an asymmetric
extension based on a partial-sum decomposition of the regressors, and a
Fourier-augmented variant that accommodates smooth structural change of unknown
form. It reproduces every table and figure in the accompanying paper.

All raw data are drawn from open, publicly accessible sources and are rebuilt
from those sources by a single script, so the empirical results are reproducible
end to end without any proprietary or restricted input.

---

## Software requirements

Tested on R 4.3.3 (Linux, Ubuntu 24.04). No commercial software required.

```r
install.packages(c("plm", "ggplot2", "jsonlite", "Westerlund", "glasso"))
```

| Package | Used for |
|---|---|
| `plm` | Cross-sectional dependence and panel unit-root tests (Table 1) |
| `Westerlund` | Error-correction panel cointegration tests (Table 1, Panel C) |
| `glasso` | Gaussian graphical model of the dependence structure |
| `ggplot2` | Figures 1 to 6 |
| `jsonlite` | World Bank API access, needed only to rebuild the panels |

The estimators themselves are implemented in base R in
`code/estimator_functions.R` and require no additional packages.

---

## Repository structure

```
.
├── README.md
├── LICENSE
├── code/
│   ├── 00_run_all.R              master runner
│   ├── 01_packages_data.R        packages, estimator library, panel loading
│   ├── 02_build_panels.R         rebuilds the three panels from public sources
│   ├── 03_prelim_tests.R         Table 1, Panels A, B, D
│   ├── 03b_cointegration_westerlund.R  Table 1, Panel C (slow)
│   ├── 04_oil_gdp.R              Table 2
│   ├── 05_energy_demand.R        Table 3
│   ├── 06_reer_gdp.R             Table 4
│   ├── 07_fourier_sensitivity.R  Fourier frequency sensitivity check
│   ├── 08_monte_carlo.R          Tables B1 to B7 (slow)
│   ├── 11_forecast_evaluation.R  Table B8
│   ├── 12_graphical_dependence.R dependence diagnostic
│   ├── 09_figures.R              Figures 1 to 6
│   ├── 10_full_tables.R          Tables 2 to 4 as one tidy coefficient file
│   └── estimator_functions.R     estimator library
├── data/
│   ├── README_data.md
│   ├── oil_gdp_panel.csv
│   ├── energy_demand_panel.csv
│   ├── reer_gdp_panel.csv
│   └── panel_country_lists.csv
├── output/                       tables and run logs are written here
└── figures/                      figures are written here
```

---

## Samples

| Application | N | T | Period | Dependent variable |
|---|---|---|---|---|
| Oil price and output | 32 | 33 | 1992–2024 | Real GDP per capita |
| Aggregate energy demand | 38 | 33 | 1992–2024 | Energy use per capita |
| Real effective exchange rate and output | 37 | 31 | 1994–2024 | Real GDP per capita |

All three panels are balanced. Economies are OECD members; the oil-price
application excludes major oil exporters so that the oil price enters
unambiguously as a cost shock. Full country lists are in
`data/panel_country_lists.csv`.

The exchange-rate sample begins in 1994 because the Bank for International
Settlements broad real effective exchange rate indices begin in January 1994.

---

## How to replicate

**Set the working directory to the repository root first.** All paths are
relative to it.

### Option 1: run everything

```r
setwd("path/to/this/repository")
source("code/00_run_all.R")
```

Runtime is under a minute. This reproduces Tables 1 to 4, Table B8, Figures 1 to 6, and the dependence diagnostic of Section 5.4.

Two scripts are excluded from the default run and must be invoked deliberately:

```r
source("code/02_build_panels.R")   # rebuilds panels from source; needs internet
source("code/03b_cointegration_westerlund.R")  # Table 1 Panel C; ~30 minutes
source("code/08_monte_carlo.R")    # reproduces Tables B1 to B7; runtime in hours
```

### Option 2: run scripts individually

```r
source("code/01_packages_data.R")   # always first
source("code/03_prelim_tests.R")
source("code/04_oil_gdp.R")
source("code/05_energy_demand.R")
source("code/06_reer_gdp.R")
source("code/10_full_tables.R")
source("code/07_fourier_sensitivity.R")
source("code/09_figures.R")
```

---

## Output map

| Script | Output file | Paper element |
|---|---|---|
| `03_prelim_tests.R` | `output/table2_pretests.csv` | Table 1, Panels A, B and D |
| `03b_cointegration_westerlund.R` | `output/table2_panelC_cointegration.csv` | Table 1, Panel C |
| `04_oil_gdp.R` | `output/log_04_oil_gdp.txt` | Table 2 |
| `05_energy_demand.R` | `output/log_05_energy_demand.txt` | Table 3 |
| `06_reer_gdp.R` | `output/log_06_reer_gdp.txt` | Table 4 |
| `10_full_tables.R` | `output/tables_3to5_coefficients.csv` | Tables 2 to 4, tidy form |
| `07_fourier_sensitivity.R` | `output/log_07_fourier_sensitivity.txt` | Section 5.4 sensitivity discussion |
| `08_monte_carlo.R` | `output/` workbook | Tables B1 to B7 |
| `11_forecast_evaluation.R` | `output/forecast_evaluation.csv` | Table B8 |
| `12_graphical_dependence.R` | `output/graphical_dependence.csv` | Section 5.4 dependence diagnostic |
| `09_figures.R` | `figures/figure_1` … `figure_6` | Figures 1 to 6 |

The master runner also writes a console log per script to
`output/log_<script>.txt`, so the numbers behind each table are recoverable
without re-running.

---

## Estimators

| Code label | Estimator | Reference |
|---|---|---|
| `PMG` | Pooled mean group ARDL | Pesaran, Shin and Smith (1999) |
| `HPJ-PMG` | Half-panel jackknife bias correction | Chudik, Pesaran and Smith (2026) |
| `SPJ-PMG` | Split-panel jackknife bias correction | Dhaene and Jochmans (2015) |
| `PMG-NARDL` | Asymmetric PMG via partial sums | Shin, Yu and Greenwood-Nimmo (2014) |
| `HPJ-NARDL` | Half-panel jackknife applied to PMG-NARDL | this paper |
| `FPMG-NARDL` | Fourier-augmented asymmetric PMG | this paper, building on Enders and Lee (2012) |

Diagnostics use the Pesaran (2021) cross-sectional dependence test, the
Pesaran (2007) CIPS panel unit-root test, the Im, Pesaran and Shin (2003) IPS
test for cross-section-invariant series, and the Pesaran and Yamagata (2008)
slope-homogeneity test.

---

## Notes

- **Partial sums are demeaned before cumulation.** This is required by the
  supporting lemma; raw cumulative sums induce a drift that breaks the assumed
  scaling. `partial_sums()` in `code/estimator_functions.R` implements the
  demeaned construction, and the same construction is used in the figures.
- **Cross-section-invariant regressors.** The oil price, the real energy price
  and world output are common across units. The CIPS test is not defined for
  such series, so the IPS test is applied to them instead. This is why Table 1
  reports two different unit-root tests.
- **Unit exclusion.** The non-Fourier specifications drop units whose estimated
  adjustment speed is non-negative, since these violate the error-correction
  stability requirement. The reported unit counts in each table therefore differ
  from panel N. All excluded units are stable once Fourier terms are added.
- **Cointegration testing.** Table 1 Panel C reports the Westerlund (2007)
  error-correction tests rather than residual-based Pedroni statistics. Pedroni
  assumes cross-sectional independence, which the CD statistics in Panel A
  reject decisively for all three panels, so its asymptotic critical values are
  not valid here. The Westerlund bootstrap p-values are robust to cross-sectional
  dependence. The test is run at one lag and no leads to match the ARDL(1,1)
  specification the paper estimates. Bootstrap replications are random; the
  script sets a seed, so results are reproducible.
- **Runtime.** `03b_cointegration_westerlund.R` bootstraps and can take upwards
  of half an hour. It is excluded from the default run for that reason and must
  be invoked directly when Panel C of Table 1 is needed. Every script in the
  default run finishes in seconds.
- **Seed.** `00_run_all.R` sets `set.seed(20260726)`. The empirical results are
  deterministic and do not depend on it; the Monte Carlo does.
- **Figure format.** Figures are written as PNG at 300 dpi. Journals commonly
  require EPS or TIFF; change the `device` argument in `ggsave()` inside
  `09_figures.R` if needed.
