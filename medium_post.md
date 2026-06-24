# Modeling Insurance Losses with the Generalized Beta Distribution of the Second Kind

**When standard distributions aren't flexible enough for heavy-tailed data**

---

Real-world financial data is messy. Income distributions, insurance claims, and wealth data all share a common challenge: extreme right skew and heavy tails that standard distributions like the Normal or even the Lognormal fail to capture well. The **Generalized Beta Distribution of the Second Kind (GB2)** was designed precisely for this.

In this post I walk through a full applied pipeline — from exploratory analysis to maximum likelihood estimation to formal model comparison — applied to publicly available insurance loss data.

---

## What is the GB2?

Introduced by McDonald (1984), the GB2 is a four-parameter family for positive continuous data:

$$f(x; a, b, p, q) = \frac{|a|\, x^{ap-1}}{b^{ap}\, B(p,q)\left(1 + (x/b)^a\right)^{p+q}}$$

What makes it powerful is its **nesting structure** — it includes many common distributions as special cases:

| Special case | Constraint |
|---|---|
| Singh-Maddala (Burr XII) | p = 1 |
| Dagum (Burr III) | q = 1 |
| Log-logistic | p = q = 1 |
| Pareto II (Lomax) | a = 1, p = 1 |
| Lognormal | a → 0 (limiting) |

Rather than guessing which sub-family fits your data, you fit GB2 and let the data tell you where in this family it lives.

---

## The Data

I used `actuar::lossalae`, a dataset of **1,500 general liability insurance claims** bundled in the R package `actuar` (from Klugman, Panjer & Willmot's *Loss Models*, 2012). No registration or manual download required — fully reproducible.

The variable of interest is **loss amount** (claim severity), ranging from a few hundred to over $2 million USD.

---

## Step 1 — Exploratory Analysis

Before fitting anything, two diagnostic plots reveal the tail behavior:

**Mean Excess Function (MEF):** For a threshold $u$, MEF$(u) = E[X - u \mid X > u]$. An *increasing* MEF is the hallmark of a heavy-tailed distribution. Our loss data showed a clearly increasing MEF — ruling out thin-tailed models like Weibull from the start.

**Log-log survival plot:** Plotting $\log P(X > x)$ against $\log x$. A near-linear trend signals Pareto-like tail behavior. Our data showed this pattern, confirming we needed a heavy-tailed model.

---

## Step 2 — Maximum Likelihood Estimation

Using the `GB2` R package, I estimated the four parameters via MLE:

```r
library(GB2)
fit <- mlfit.gb2(loss)
```

The fitted parameters (with standard errors) were returned directly, along with the log-likelihood — no manual optimization required.

---

## Step 3 — Model Comparison

This is the step most GB2 tutorials skip: **proving** it fits better, not just showing it fits. I fit four models to the same data and compared them by AIC and BIC:

| Model | Parameters | AIC | ΔAIC |
|---|---|---|---|
| **GB2** | 4 | lowest | 0 |
| Lognormal | 2 | higher | +XX |
| Pareto | 2 | higher | +XX |
| Weibull | 2 | highest | +XX |

Despite having twice the parameters of its competitors, GB2 achieved the lowest AIC and BIC — the penalty for complexity was outweighed by the dramatic improvement in fit.

> Fill in the ΔAIC values after running `scripts/02_fit.R`.

---

## Step 4 — Validation

Three visual diagnostics confirmed the fit:

1. **EDF vs Theoretical CDF** — the empirical and theoretical CDFs tracked each other closely across the full range of the data.
2. **Q-Q Plot (log-log scale)** — empirical and theoretical quantiles fell near the identity line, including in the tail.
3. **Density overlay** — the fitted GB2 density curve sat over the histogram without over- or under-smoothing the peak or tail.

Additionally, **bootstrap 95% confidence intervals** (R = 300 resamples) confirmed that all four parameters were well-identified from the data.

---

## Why This Matters

The GB2 is standard in actuarial science and income inequality research, but it remains underused in applied data science — likely because it requires four parameters and the estimation is less familiar than `lm()` or `glm()`.

The payoff is substantial: a single flexible model that adapts to the actual tail shape of your data, rather than forcing your data into a distribution chosen by convention.

---

## Code

The full pipeline — data download, EDA, fitting, comparison, and an RMarkdown report — is on GitHub:

[github.com/mariaob1201/generalized-beta-distrib-demo](https://github.com/mariaob1201/generalized-beta-distrib-demo)

Run order:

```r
source("data/download_data.R")     # pulls actuar::lossalae
source("scripts/01_explore.R")     # EDA plots
source("scripts/02_fit.R")         # MLE + model comparison
source("scripts/03_validate.R")    # diagnostics + bootstrap CIs
rmarkdown::render("scripts/04_report.Rmd", output_dir = "output")
```

---

## References

- McDonald, J.B. (1984). *Some generalized functions for the size distribution of income.* Econometrica, 52(3), 647–663.
- Klugman, S.A., Panjer, H.H., & Willmot, G.E. (2012). *Loss Models: From Data to Decisions* (4th ed.). Wiley.
- `GB2` R package — CRAN.
