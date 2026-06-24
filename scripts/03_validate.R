# Script 3: Model Validation
# Dataset: Danish fire insurance losses (evir::danish, 1980-1990)
# Validates GB2 fit via EDF, Q-Q plot, density overlay, KS test,
# and bootstrap confidence intervals on all four parameters.

rm(list = ls())

pkgs <- c("GB2", "boot", "ggplot2", "dplyr", "here")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}))

# ── Load data and fitted parameters ──────────────────────────────────────────
df   <- read.csv(here("data", "fire_losses.csv"))
loss <- df$loss
n    <- length(loss)

params <- read.csv(here("output", "tables", "02_gb2_params.csv"))
a <- params$estimate[params$param == "a"]
b <- params$estimate[params$param == "b"]
p <- params$estimate[params$param == "p"]
q <- params$estimate[params$param == "q"]

cat(sprintf(
  "Validating GB2(a=%.4f, b=%.4f, p=%.4f, q=%.4f) on n=%d\n",
  a, b, p, q, n
))

dir.create(here("output", "plots"),  showWarnings = FALSE, recursive = TRUE)
dir.create(here("output", "tables"), showWarnings = FALSE, recursive = TRUE)

# ── I. EDF vs Theoretical CDF ────────────────────────────────────────────────
sorted   <- sort(loss)
edf      <- seq_len(n) / n
cdf_theo <- pgb2(sorted, a, b, p, q)

p1 <- ggplot(data.frame(edf = edf, cdf = cdf_theo), aes(cdf, edf)) +
  geom_abline(slope = 1, intercept = 0,
              color = "firebrick", linewidth = 0.8, linetype = "dashed") +
  geom_point(size = 0.6, alpha = 0.4, color = "steelblue") +
  labs(title = "Empirical vs Theoretical CDF",
       subtitle = "Points close to the diagonal indicate good fit",
       x = "Theoretical F(x)  [GB2]",
       y = "Empirical F(x)") +
  coord_equal() +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "03_edf_vs_cdf.png"), p1,
       width = 5.5, height = 5.5, dpi = 300)

# ── II. Q-Q plot ──────────────────────────────────────────────────────────────
probs     <- seq(1 / (n + 1), n / (n + 1), by = 1 / (n + 1))
quantiles <- qgb2(probs, a, b, p, q)

p2 <- ggplot(
  data.frame(empirical = sorted, theoretical = quantiles),
  aes(theoretical, empirical)
) +
  geom_abline(slope = 1, intercept = 0,
              color = "firebrick", linewidth = 0.8, linetype = "dashed") +
  geom_point(size = 0.7, alpha = 0.5, color = "navy") +
  scale_x_log10(labels = scales::label_comma()) +
  scale_y_log10(labels = scales::label_comma()) +
  labs(title = "Q-Q Plot: GB2 vs Empirical Quantiles",
       subtitle = "Both axes on log scale; points near diagonal = good fit",
       x = "Theoretical quantiles [GB2]",
       y = "Empirical quantiles") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "03_qqplot.png"), p2,
       width = 6, height = 6, dpi = 300)

# ── III. Density overlay on histogram ────────────────────────────────────────
x_seq <- seq(quantile(loss, 0.001), quantile(loss, 0.98), length.out = 600)
dens  <- data.frame(x = x_seq, y = dgb2(x_seq, a, b, p, q))

p3 <- ggplot() +
  geom_histogram(data = data.frame(loss = loss),
                 aes(x = loss, y = after_stat(density)),
                 bins = 60, fill = "steelblue", color = "white", alpha = 0.7) +
  geom_line(data = dens, aes(x, y),
            color = "firebrick", linewidth = 1.2) +
  scale_x_continuous(limits = c(0, quantile(loss, 0.98)),
                     labels = scales::label_comma()) +
  labs(title = "GB2 Fitted Density vs Loss Histogram",
       subtitle = "Red curve: GB2 density with MLE parameters",
       x = "Loss (millions DKK)", y = "Density") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "03_density_overlay.png"), p3,
       width = 7, height = 4.5, dpi = 300)

# ── IV. Kolmogorov-Smirnov test ──────────────────────────────────────────────
# p-value is conservative: parameters estimated from the same sample.
ks_result <- ks.test(loss, pgb2, a, b, p, q)
cat("\n== Kolmogorov-Smirnov test (GB2) ==\n")
cat(sprintf("  D statistic = %.4f\n", ks_result$statistic))
cat(sprintf(
  "  p-value     = %.4f  (conservative: params from same data)\n",
  ks_result$p.value
))

ks_row <- data.frame(
  statistic = round(ks_result$statistic, 4),
  p_value   = round(ks_result$p.value, 4),
  note      = "p-value conservative (params estimated from same sample)"
)
write.csv(ks_row,
          here("output", "tables", "03_ks_test.csv"),
          row.names = FALSE)

# ── V. Bootstrap CIs on GB2 parameters ───────────────────────────────────────
cat("\nRunning bootstrap (R=300)... this takes ~1 min.\n")
set.seed(42)

boot_fn <- function(data, i) {
  tryCatch({
    fit <- fitdistrplus::fitdist(
      data[i], "gb2",
      start  = list(shape1 = 0.8, scale = 2.0,
                    shape2 = 0.5, shape3 = 0.5),
      lower  = c(0.01, 0.01, 0.01, 0.01),
      method = "mle"
    )
    c(fit$estimate["shape1"], fit$estimate["scale"],
      fit$estimate["shape2"], fit$estimate["shape3"])
  }, error = function(e) rep(NA, 4))
}

boot_res <- boot(loss, boot_fn, R = 300)

ci_table <- do.call(rbind, lapply(1:4, function(k) {
  ci <- tryCatch(
    boot.ci(boot_res, index = k, type = "perc")$percent[4:5],
    error = function(e) c(NA, NA)
  )
  data.frame(
    param       = c("a", "b", "p", "q")[k],
    estimate    = round(c(a, b, p, q)[k], 4),
    ci_lower_95 = round(ci[1], 4),
    ci_upper_95 = round(ci[2], 4)
  )
}))

cat("\n== Bootstrap 95% CIs on GB2 parameters ==\n")
print(ci_table, row.names = FALSE)

write.csv(ci_table,
          here("output", "tables", "03_bootstrap_ci.csv"),
          row.names = FALSE)

cat("\nValidation outputs saved to output/plots/ and output/tables/\n")
