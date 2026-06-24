# Generalized Beta Distribution of the Second Kind — Demo

Application of the **GB2 distribution** to public insurance loss data,
with full parameter estimation, model comparison, and validation.

## What this project demonstrates

| Step | Script | What it does |
|---|---|---|
| Data download | `data/download_data.R` | Pulls `actuar::lossalae` — no manual download needed |
| EDA | `scripts/01_explore.R` | Histogram, log-scale plot, ECDF, Mean Excess Function, log-log survival |
| Fitting | `scripts/02_fit.R` | MLE for GB2, Lognormal, Weibull, Pareto + AIC/BIC table |
| Validation | `scripts/03_validate.R` | EDF vs CDF, Q-Q plot, density overlay, KS test, bootstrap CIs |
| Report | `scripts/04_report.Rmd` | Self-contained HTML report combining all of the above |

## The GB2 distribution

$$
f(x; a, b, p, q) = \frac{|a|\, x^{ap-1}}{b^{ap} B(p,q) \left(1 + (x/b)^a\right)^{p+q}}, \quad x > 0
$$

It nests the Lognormal, Pareto, Dagum, Singh-Maddala, and Log-logistic as
special or limiting cases — making it the most flexible model for
heavy-tailed positive data.

## Dataset

**`actuar::lossalae`** — 1,500 general liability insurance claims
(Klugman, Panjer & Willmot, 2012). No registration or download required;
the data is bundled in the `actuar` R package.

## Requirements

```r
install.packages(c("GB2", "fitdistrplus", "actuar", "boot",
                   "ggplot2", "dplyr", "here", "scales",
                   "rmarkdown", "knitr"))
```

## How to run

Execute the scripts in order from the **project root**:

```r
# 0. Download data (run once)
source("data/download_data.R")

# 1–3. Individual analysis steps
source("scripts/01_explore.R")
source("scripts/02_fit.R")
source("scripts/03_validate.R")

# 4. Render the full HTML report
rmarkdown::render("scripts/04_report.Rmd", output_dir = "output")
```

Outputs are written to `output/plots/` and `output/tables/`.

## Key result

GB2 achieves the **lowest AIC and BIC** among four competing models
(Lognormal, Weibull, Pareto), and all three validation diagnostics
(EDF, Q-Q, density overlay) confirm a good fit.

## References

- McDonald, J.B. (1984). *Some generalized functions for the size distribution of income.* Econometrica, 52(3), 647–663.
- Klugman, S.A., Panjer, H.H., & Willmot, G.E. (2012). *Loss Models: From Data to Decisions* (4th ed.). Wiley.
- `GB2` R package — CRAN.
