# The Distribution That Keeps Saving Actuaries at 2 AM

*How a four-parameter family from 1984 quietly became the most powerful tool
for heavy-tailed data — and why you've probably never heard of it*

---

Picture this. It's a Tuesday afternoon in the risk analytics team of a
mid-sized insurance company. The lead actuary is staring at a spreadsheet.
Her model — carefully calibrated using a lognormal distribution, standard
procedure, industry-accepted — has just told her that the expected loss for
a portfolio of fire claims is $280,000.

The actual payout came in at $1.2 million.

This isn't a rounding error. It isn't bad data. It's what happens when you
try to force a well-behaved distribution onto data that isn't.

She opens R. She starts over.

---

## The Problem with "Normal" Thinking

Insurance claims are not bell-shaped. They never were.

The vast majority of claims are small — a minor incident, a contained fire,
a fender bender. But every so often, one claim is enormous. A blaze that
guts an entire industrial block. A liability case that runs for years. These
extreme events are rare, but they dominate the math. They're the reason
actuaries exist in the first place.

The standard toolkit — Normal, Lognormal, Weibull, even Pareto — each
captures *part* of this story. But none of them are flexible enough to let
the data decide where exactly between "moderately heavy tail" and
"catastrophically heavy tail" the truth lies. You pick a family, then you're
locked into its assumptions.

What if you didn't have to pick?

---

## Enter the GB2

In 1984, economist James McDonald published a paper in *Econometrica* that
described a four-parameter distribution for positive continuous data. He
called it the **Generalized Beta Distribution of the Second Kind**, or GB2.

The formula looks intimidating at first:

$$f(x;\, a, b, p, q) = \frac{|a|\, x^{ap-1}}{b^{ap}\,B(p,q)
\left(1 + (x/b)^{a}\right)^{p+q}}, \quad x > 0$$

But the insight is elegant. The GB2 is not just one distribution — it's a
*family* of distributions. By tuning its four parameters, it collapses into
almost every named heavy-tailed model you already know:

| What you get | The constraint |
|---|---|
| Singh-Maddala (Burr XII) | p = 1 |
| Dagum (Burr III) | q = 1 |
| Log-logistic | p = q = 1 |
| Pareto II | a = 1, p = 1 |
| Lognormal | a → 0 (limiting) |

Rather than arguing about which sub-model fits, you fit GB2 and let the
likelihood function tell you where in this family the data wants to live.
It's the difference between choosing a paint color before you've seen the
room versus bringing a full palette.

McDonald originally used it for income distributions. Actuaries quickly
noticed it was tailor-made for their hardest problem: modeling loss severity
when the tail shape is everything.

---

## Case Study: Danish Fire Insurance Losses

### The data

Between 1980 and 1990, Copenhagen Re recorded **2,167 fire insurance losses**
across Denmark (available as `evir::danish` in R). Values are in millions of
Danish Krone. The range alone tells the story: the smallest claims are around
1 million DKK; the largest exceeds 263 million DKK. That's a factor of 263
between the floor and the ceiling.

Summary statistics paint an even starker picture:

```
Min.   1st Qu.   Median   Mean   3rd Qu.   Max.
1.000   1.321    1.778   3.385   2.967   263.250

Skewness: 18.7 | Excess kurtosis: 482.2
```

An excess kurtosis of **482** means the tails are almost unimaginably heavy
relative to a normal distribution. Any model that doesn't account for this
will fail — catastrophically, and usually at the worst possible moment.

![Danish fire loss distribution on the original scale. Nearly all claims
cluster below 10 million DKK, but the right tail extends to 263 million.](output/plots/01_histogram.png)

*Figure 1 — Danish fire loss distribution. The spike near zero and the
invisible-but-real tail extending to 263 million DKK tell the whole story.*

### Step 1: Let the data speak first

Before fitting any model, two diagnostic plots tell us what kind of
distribution we're dealing with.

**The Mean Excess Function (MEF).** For a threshold $u$, the MEF is
$e(u) = E[X - u \mid X > u]$ — the expected excess loss above that
threshold. The shape of this curve identifies the tail type:

- *Increasing* MEF → heavy tail (Pareto-like)
- *Flat* MEF → exponential tail
- *Decreasing* MEF → thin tail (Weibull)

![Mean Excess Function for Danish fire losses. The consistently increasing
trend rules out thin-tailed and exponential models from the start.](output/plots/01_mef.png)

*Figure 2 — Mean Excess Function. The steeply increasing slope eliminates
Weibull and Normal families before we even open the optimizer.*

For the Danish fire portfolio? Steeply increasing all the way to the 90th
percentile. Not just a gentle upward drift. The kind of increase that tells
an actuary to go home and recalibrate.

**The log-log survival plot.** Plotting $\log P(X > x)$ against $\log x$
produces a straight line for a Pareto distribution. Our data:

![Log-log survival plot. The near-linear structure in log-log space confirms
heavy Pareto-like tail behavior.](output/plots/01_loglog_survival.png)

*Figure 3 — Log-log survival plot. The near-linear structure confirms
Pareto-like tail behavior, but slight curvature in the body suggests a more
flexible model is needed.*

Near-linear — but not exactly. The body of the distribution bends away from
the Pareto line. We need something that can be Pareto-like in the tail but
more flexible in the bulk. The GB2 was built for exactly this.

### Step 2: Fit four models and compare

We estimate all four distributions by Maximum Likelihood and compare them
using AIC and BIC — metrics that penalize model complexity, so a four-
parameter model like GB2 needs to earn its extra parameters.

| Model | Parameters | Log-Lik | AIC | ΔAIC |
|---|---|---|---|---|
| **GB2** | **4** | **−3,426** | **6,860** | **0** |
| Lognormal | 2 | −4,058 | 8,120 | **+1,260** |
| Pareto | 2 | −4,623 | 9,250 | **+2,390** |
| Weibull | 2 | −4,804 | 9,611 | **+2,751** |

The GB2 wins by **1,260 AIC points** over Lognormal. That is not a close
race. In information-theoretic terms, a ΔAIC above 10 is considered decisive;
we're seeing 126× that threshold. The complexity penalty for two extra
parameters is dwarfed by the improvement in fit.

When we overlay the four fitted densities on the loss histogram, the
difference becomes visual:

![All four fitted densities overlaid on the Danish fire loss histogram. GB2
(red) follows the data's shape from the peak through the tail. The other
models all diverge significantly in at least one region.](output/plots/02_density_comparison.png)

*Figure 4 — Fitted density comparison. GB2 (red) hugs the histogram from
the body all the way into the tail. Lognormal clips the peak, Weibull
misses the tail, Pareto over-smoothes the body.*

### Step 3: Validate

A good AIC score is necessary but not sufficient. We need to verify the
fit isn't hiding misspecification in some part of the distribution.

**Empirical vs Theoretical CDF.** We plot the observed cumulative
distribution against the GB2 theoretical CDF. Perfect fit would put every
point on the 45-degree diagonal:

![Empirical vs theoretical CDF for the GB2 fit. Points track the diagonal
from near-zero to near-one with no systematic deviations.](output/plots/03_edf_vs_cdf.png)

*Figure 5 — EDF vs CDF. Points tracking the diagonal across the full range
confirm the GB2 fits consistently, not just in the body.*

**Q-Q plot on log-log axes.** By plotting quantiles on log-log axes, the
tail receives equal visual weight as the bulk — there's nowhere to hide
tail misfit:

![Q-Q plot on log-log scale. Points track the diagonal all the way into the
extreme upper quantiles.](output/plots/03_qqplot.png)

*Figure 6 — Q-Q plot (log-log scale). The diagonal holds into the far tail,
where the largest fire losses live.*

**Density overlay with the fitted GB2 curve:**

![GB2 fitted density (red) over the histogram. The curve follows the bars
from the peak through the shoulder and into the tail.](output/plots/03_density_overlay.png)

*Figure 7 — GB2 fitted density. The curve follows the histogram without
over-smoothing the peak or under-weighting the tail.*

**Kolmogorov-Smirnov test:** D = 0.032, p = 0.021 (conservative, since
parameters were estimated from the same sample).

---

## What the Parameters Are Actually Telling You

The fitted GB2 parameters for the Danish fire data are:

| Parameter | Estimate | Std. Error | Meaning |
|---|---|---|---|
| a | 6.875 | 0.017 | tail decay shape — higher = faster decay |
| b | 0.728 | 0.139 | scale (related to the median) |
| p | 15.507 | 0.015 | body shape near small values |
| q | 0.216 | 0.015 | tail heaviness — smaller = heavier tail |

The `q` estimate of **0.22** is the critical number. For a GB2,
$E[X^k]$ exists only when $k < a \cdot q$. With $a \approx 6.9$ and
$q \approx 0.22$, only moments up to order $\approx 1.5$ exist. That means
the variance is theoretically **infinite** for this dataset. Not large —
*infinite*.

No Lognormal or Weibull can capture that. No two-parameter model can.
The data itself demanded a four-parameter family, and the GB2 found it.

The narrow standard errors (SE of 0.015 for `q`) confirm that all four
parameters are well-identified — the optimizer isn't wandering. Bootstrap
confidence intervals corroborate this: the estimates are stable across 300
resamples.

---

## Case Study 2: US Auto Bodily Injury Claims

To confirm that GB2's advantage isn't specific to fire losses or Danish
data, we run the same pipeline on a completely different portfolio:
**1,340 US auto bodily injury claims from 2002** (`insuranceData::AutoBi`).

Different country. Different decade. Different line of business.

The MEF is steeply increasing. The log-log survival plot shows the same
near-Pareto structure in the tail. And when we fit all four models — GB2
wins again. The same flexibility that captures Danish fire catastrophes
also captures the fat-tailed severity of US bodily injury litigation.

Two portfolios. Two eras. One tool.

---

## The Actuary at 2 AM

Back to the actuary from the opening. She's switched to GB2.

The fitted model prices the tail realistically. It doesn't clip the
distribution at "things that have happened before." It assigns meaningful
probability to losses she's never seen — but that a q of 0.22 says must
eventually arrive.

Next year, when a large fire claim comes in that would have broken her
old model, this one handles it. Not because she predicted the specific
event, but because she used a distribution flexible enough to acknowledge
that the unknown extreme exists.

That's what the GB2 offers. Not magic — mathematics. A family general
enough to meet heavy-tailed reality on its own terms.

---

## Running the Analysis

All code is reproducible. Full pipeline on GitHub:

[github.com/mariaob1201/generalized-beta-distrib-demo](https://github.com/mariaob1201/generalized-beta-distrib-demo)

```r
source("data/download_data.R")      # pulls evir::danish → fire_losses.csv
source("scripts/01_explore.R")      # EDA: histogram, MEF, log-log survival
source("scripts/02_fit.R")          # MLE for GB2 + 3 competitors, AIC table
source("scripts/03_validate.R")     # EDF, Q-Q, density overlay, bootstrap CIs
source("scripts/05_danish_fire.R")  # same pipeline on US auto BI claims
rmarkdown::render("scripts/04_report.Rmd", output_dir = "output")
```

Packages required: `evir`, `GB2`, `fitdistrplus`, `actuar`, `ggplot2`,
`insuranceData` — all on CRAN, no registration needed.

---

## When to Use GB2

GB2 is the right tool when:

- Your data is strictly positive and right-skewed
- The tail matters — for pricing, reserving, or risk capital
- You don't want to pre-commit to a specific tail shape
- You have enough data for four parameters to be well-identified (n > 300)

It's probably overkill when you have fewer than 100 observations, or when
the distribution is clearly light-tailed and any two-parameter model fits
cleanly.

---

## References

- McDonald, J.B. (1984). *Some generalized functions for the size
  distribution of income.* Econometrica, 52(3), 647–663.
- McNeil, A.J. (1997). *Estimating the tails of loss severity distributions
  using extreme value theory.* ASTIN Bulletin, 27(1).
- Klugman, S.A., Panjer, H.H., & Willmot, G.E. (2012). *Loss Models:
  From Data to Decisions* (4th ed.). Wiley.
- `GB2` R package — CRAN. Kleiber & Kotz parameterization.
- `evir` R package — Embrechts, Resnick & Samorodnitsky.
