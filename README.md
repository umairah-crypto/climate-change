# climate-change
# Interactive MLE for ASEAN Climate Indicators: Korat, Thailand

ShinyR dashboard for STS3409 Computational Statistics, Group Assignment 1.
It fits Normal, Gamma, Weibull and Beta distributions to daily climate data
from Nakhon Ratchasima (Korat), north-eastern Thailand, by maximum likelihood.

**Live app:** <paste your shinyapps.io link here>

## Features
- **Data Explorer:** dataset preview, summary statistics, time series, histograms, seasonal trends
- **MLE Estimation:** log-likelihood, score function roots, parameter estimates
- **Likelihood Surface:** 2D contour and 3D surface with the MLE marked
- **Inference and Diagnostics:** Fisher information, standard errors, Wald and
  profile-likelihood confidence intervals, Q-Q plots, goodness-of-fit tests

## Data
`cleaned_climate_data.csv`: daily records, 1981 to 2026, for
T2M (temperature), RH2M (relative humidity) and WS10M (wind speed).
Source: <add the exact source and download date>.

## Files
| File | Description |
|---|---|
| `app.R` | The complete Shiny app |
| `cleaned_climate_data.csv` | Cleaned dataset used by the app |
| `raw_data/` | Original downloaded data, before cleaning |

## Run locally
```r
install.packages(c("shiny", "bslib", "plotly", "DT", "numDeriv", "nleqslv"))
shiny::runApp("app.R")
```

## Team
<add member names>
