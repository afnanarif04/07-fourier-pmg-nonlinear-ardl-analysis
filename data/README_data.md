# Data documentation

Three balanced panels, all assembled from open, publicly accessible sources by
`code/02_build_panels.R`. That script downloads every series directly from the
providers listed below and writes the four CSV files in this folder, so the data
can be regenerated from scratch without manual steps and without any account,
licence or API key.

---

## Files

| File | Rows | Panel |
|---|---|---|
| `oil_gdp_panel.csv` | 1,056 | Oil price and output, N = 32, T = 33 |
| `energy_demand_panel.csv` | 1,254 | Aggregate energy demand, N = 38, T = 33 |
| `reer_gdp_panel.csv` | 1,147 | Real effective exchange rate and output, N = 37, T = 31 |
| `panel_country_lists.csv` | 107 | Country membership of each panel |

---

## Variables

### `oil_gdp_panel.csv`

| Column | Description | Unit | Source |
|---|---|---|---|
| `country` | ISO 3166-1 alpha-3 code | — | — |
| `year` | Calendar year | — | — |
| `gdp` | Real GDP per capita | Constant 2015 US$ | World Bank WDI, `NY.GDP.PCAP.KD` |
| `oil` | Real Brent crude price | US$/barrel, 1992 prices | FRED `MCOILBRENTEU`, deflated by `CPIAUCSL` |
| `gdp_world` | Real world GDP per capita | Constant 2015 US$ | World Bank WDI, `NY.GDP.PCAP.KD`, aggregate `WLD` |

### `energy_demand_panel.csv`

| Column | Description | Unit | Source |
|---|---|---|---|
| `country` | ISO 3166-1 alpha-3 code | — | — |
| `year` | Calendar year | — | — |
| `E` | Energy use per capita | kg of oil equivalent | World Bank WDI, `EG.USE.PCAP.KG.OE` |
| `p` | Real energy price | US$/barrel, 1992 prices | FRED `MCOILBRENTEU`, deflated by `CPIAUCSL` |
| `gdp` | Real GDP per capita | Constant 2015 US$ | World Bank WDI, `NY.GDP.PCAP.KD` |

### `reer_gdp_panel.csv`

| Column | Description | Unit | Source |
|---|---|---|---|
| `country` | ISO 3166-1 alpha-3 code | — | — |
| `year` | Calendar year | — | — |
| `gdp` | Real GDP per capita | Constant 2015 US$ | World Bank WDI, `NY.GDP.PCAP.KD` |
| `reer` | Real broad effective exchange rate | Index, 2020 = 100 | BIS, retrieved via FRED as `RB<ISO2>BIS` |

An increase in `reer` denotes real appreciation.

---

## Sources

| Source | URL | Series used | Access |
|---|---|---|---|
| World Bank, World Development Indicators | https://api.worldbank.org/v2 | `NY.GDP.PCAP.KD`, `EG.USE.PCAP.KG.OE` | Public API, no key |
| Federal Reserve Economic Data | https://fred.stlouisfed.org | `MCOILBRENTEU`, `CPIAUCSL` | Public CSV endpoint, no key |
| Bank for International Settlements, via FRED | https://fred.stlouisfed.org | `RB<ISO2>BIS` | Public CSV endpoint, no key |

Data were retrieved in July 2026. Providers revise their series, so figures
regenerated at a later date may differ marginally from the CSVs supplied here.
The supplied CSVs are the exact inputs to the reported results.

---

## Construction

1. Candidate pool: the 38 OECD member economies.
2. Monthly series (Brent, US CPI, the exchange-rate indices) are collapsed to
   calendar-year means.
3. The Brent price is deflated by the US consumer price index, rebased so the
   deflator equals 100 in 1992, giving a real price in 1992 dollars.
4. For the oil-price application, major oil exporters (Norway, Canada, Mexico,
   Colombia, the United States and Australia) are excluded so that the oil price
   enters unambiguously as a cost shock.
5. Each panel is then balanced: only economies observed in every year of the
   longest available span are retained.

---

## Notes

- **Panel balance.** All three panels are balanced by construction. Economies
  with incomplete coverage are dropped at step 5 rather than interpolated. No
  missing values remain in any file.
- **Cross-section-invariant series.** `oil`, `p` and `gdp_world` take the same
  value for every economy in a given year. Panel unit-root tests that require
  cross-sectional variation, such as CIPS, are not defined for them, so the IPS
  test is used instead.
- **Costa Rica** appears in the energy panel but not the exchange-rate panel,
  because the BIS does not publish a broad effective exchange rate index for it.
- **Sample period.** The exchange-rate panel starts in 1994 rather than 1992
  because the BIS broad indices begin in January 1994.
- **Transformations.** The estimation scripts take logarithms and construct the
  demeaned partial sums internally. The CSVs hold untransformed levels.
