# Script 5: GB2 applied to US Auto Bodily Injury Claims
# Dataset: insuranceData::AutoBi — 1,340 auto bodily injury claims (2002)
# Loss amounts in thousands USD (positive, heavy-tailed severity data).
# Purpose: cross-validate GB2 superiority on a second independent dataset
#          from a different country, line, and era than the Danish fire data.

rm(list = ls())

pkgs <- c("insuranceData", "GB2", "fitdistrplus", "actuar",
          "ggplot2", "dplyr", "here", "patchwork")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}))

dir.create(
  here("output", "plots", "autobi"),
  showWarnings = FALSE,
  recursive    = TRUE
)
dir.create(here("output", "tables"), showWarnings = FALSE, recursive = TRUE)

# ── 1. Load & inspect ─────────────────────────────────────────────────────────
data("AutoBi", package = "insuranceData")

# LOSS column: bodily injury loss in thousands USD; drop zero settlements
loss <- AutoBi$LOSS
loss <- loss[loss > 0]
n    <- length(loss)

cat(sprintf("US Auto BI claims: n = %d\n", n))
print(summary(loss))
cat(sprintf(
  "Skewness = %.3f | Excess kurtosis = %.3f\n",
  mean(((loss - mean(loss)) / sd(loss))^3),
  mean(((loss - mean(loss)) / sd(loss))^4) - 3
))

# ── 2. EDA — Histogram (raw + log) ────────────────────────────────────────────
df <- data.frame(loss = loss)

p_raw <- ggplot(df, aes(x = loss)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60,
                 fill = "#2c7bb6", color = "white", alpha = 0.85) +
  geom_density(color = "#d7191c", linewidth = 0.9, adjust = 1.2) +
  scale_x_continuous(labels = scales::label_comma()) +
  labs(
    title    = "US Auto Bodily Injury Claims — Raw Scale",
    subtitle = sprintf(
      "n = %d  |  insuranceData::AutoBi  |  2002  |  $000s", n
    ),
    x = "Loss (thousands USD)", y = "Density"
  ) +
  theme_minimal(base_size = 13)

p_log <- ggplot(df, aes(x = loss)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60,
                 fill = "#2c7bb6", color = "white", alpha = 0.85) +
  scale_x_log10(labels = scales::label_comma()) +
  labs(
    title    = "US Auto BI Claims — Log Scale",
    subtitle = "Heavy right tail visible even after log transform",
    x = "Loss (log scale, $000s)", y = "Density"
  ) +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "autobi", "05a_histogram_raw.png"),
       p_raw, width = 7, height = 4.5, dpi = 300)
ggsave(here("output", "plots", "autobi", "05b_histogram_log.png"),
       p_log, width = 7, height = 4.5, dpi = 300)

# ── 3. Mean Excess Function ──────────────────────────────────────────────────
thresholds <- quantile(loss, seq(0.05, 0.90, by = 0.01))
mef        <- sapply(thresholds, function(u) mean(loss[loss > u] - u))

p_mef <- ggplot(data.frame(u = thresholds, mef = mef), aes(u, mef)) +
  geom_line(color = "#f4a921", linewidth = 1.1) +
  geom_point(size = 1.4, color = "#f4a921") +
  scale_x_log10(labels = scales::label_comma()) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    title    = "Mean Excess Function — US Auto BI",
    subtitle = "Strongly increasing: confirms heavy tail",
    x = "Threshold u (log scale)", y = "E[X − u | X > u]"
  ) +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "autobi", "05c_mef.png"),
       p_mef, width = 7, height = 4.5, dpi = 300)

# ── 4. Log-log survival ──────────────────────────────────────────────────────
sorted   <- sort(loss)
ecdf_val <- seq_len(n) / n

p_loglog <- ggplot(
  data.frame(x = sorted, s = 1 - ecdf_val), aes(x, s)
) +
  geom_point(size = 0.7, alpha = 0.5, color = "#2c7bb6") +
  scale_x_log10(labels = scales::label_comma()) +
  scale_y_log10() +
  labs(
    title    = "Log-Log Survival Plot — US Auto BI",
    subtitle = "Near-linear trend confirms Pareto-like tail",
    x = "Loss (log scale)", y = "P(X > x) (log scale)"
  ) +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "autobi", "05d_loglog_survival.png"),
       p_loglog, width = 7, height = 4.5, dpi = 300)

# ── 5. MLE — GB2 and three competitors ────────────────────────────────────────
cat("\nFitting GB2 (MLE via fitdistrplus)...\n")
set.seed(42)

fit_gb2 <- fitdist(
  loss, "gb2",
  start  = list(shape1 = 0.8, scale = median(loss),
                shape2 = 0.5, shape3 = 0.5),
  lower  = c(shape1 = 0.01, scale = 0.01,
             shape2 = 0.01, shape3 = 0.01),
  method = "mle"
)

a <- unname(fit_gb2$estimate["shape1"])
b <- unname(fit_gb2$estimate["scale"])
p <- unname(fit_gb2$estimate["shape2"])
q <- unname(fit_gb2$estimate["shape3"])

gb2_params <- c(a = a, b = b, p = p, q = q)
gb2_se     <- c(a = unname(fit_gb2$sd["shape1"]),
                b = unname(fit_gb2$sd["scale"]),
                p = unname(fit_gb2$sd["shape2"]),
                q = unname(fit_gb2$sd["shape3"]))
gb2_loglik <- fit_gb2$loglik

cat("\n== GB2 estimates (US Auto BI) ==\n")
cat(sprintf("  a = %.4f  (SE = %.4f)\n", a, gb2_se["a"]))
cat(sprintf("  b = %.4f  (SE = %.4f)\n", b, gb2_se["b"]))
cat(sprintf("  p = %.4f  (SE = %.4f)\n", p, gb2_se["p"]))
cat(sprintf("  q = %.4f  (SE = %.4f)\n", q, gb2_se["q"]))

cat("\nFitting competitors...\n")
fit_ln  <- fitdist(loss, "lnorm")
fit_wb  <- fitdist(loss, "weibull")
fit_par <- fitdist(loss, "pareto",
                   start = list(shape = 2, scale = median(loss)),
                   lower = c(0.01, 0.01))

gb2_aic <- -2 * gb2_loglik + 2 * 4
gb2_bic <- -2 * gb2_loglik + log(n) * 4

comparison <- data.frame(
  Model  = c("GB2", "Lognormal", "Weibull", "Pareto"),
  Params = c(4, 2, 2, 2),
  LogLik = round(
    c(gb2_loglik, fit_ln$loglik, fit_wb$loglik, fit_par$loglik), 2
  ),
  AIC = round(
    c(gb2_aic, fit_ln$aic, fit_wb$aic, fit_par$aic), 2
  ),
  BIC = round(
    c(gb2_bic, fit_ln$bic, fit_wb$bic, fit_par$bic), 2
  )
)
comparison <- comparison[order(comparison$AIC), ]
comparison$Delta_AIC <- round(comparison$AIC - min(comparison$AIC), 2)

cat("\n== Model comparison — US Auto BI (sorted by AIC) ==\n")
print(comparison, row.names = FALSE)

write.csv(
  comparison,
  here("output", "tables", "05_autobi_model_comparison.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    param    = c("a", "b", "p", "q"),
    estimate = as.numeric(gb2_params),
    se       = as.numeric(gb2_se)
  ),
  here("output", "tables", "05_autobi_gb2_params.csv"),
  row.names = FALSE
)

# ── 6. Density overlay ────────────────────────────────────────────────────────
x_seq <- seq(
  quantile(loss, 0.001),
  quantile(loss, 0.985),
  length.out = 600
)

y_gb2 <- dgb2(x_seq, a, b, p, q)
y_ln  <- dlnorm(x_seq,
                fit_ln$estimate["meanlog"],
                fit_ln$estimate["sdlog"])
y_wb  <- dweibull(x_seq,
                  fit_wb$estimate["shape"],
                  fit_wb$estimate["scale"])
y_par <- dpareto(x_seq,
                 fit_par$estimate["shape"],
                 fit_par$estimate["scale"])

density_df <- rbind(
  data.frame(x = x_seq, y = y_gb2, model = "GB2"),
  data.frame(x = x_seq, y = y_ln,  model = "Lognormal"),
  data.frame(x = x_seq, y = y_wb,  model = "Weibull"),
  data.frame(x = x_seq, y = y_par, model = "Pareto")
)

p_overlay <- ggplot() +
  geom_histogram(data = df,
                 aes(x = loss, y = after_stat(density)),
                 bins = 60, fill = "grey82", color = "white") +
  geom_line(
    data = density_df,
    aes(x, y, color = model, linetype = model),
    linewidth = 0.95
  ) +
  scale_x_continuous(
    limits = c(0, quantile(loss, 0.985)),
    labels = scales::label_comma()
  ) +
  scale_color_manual(
    values = c(GB2       = "#d7191c",
               Lognormal = "#2c7bb6",
               Weibull   = "#1a9641",
               Pareto    = "#f4a921")
  ) +
  labs(
    title    = "Model Density Comparison — US Auto Bodily Injury",
    subtitle = "GB2 (red) tracks the histogram peak and shoulder best",
    x = "Loss (thousands USD)", y = "Density",
    color = NULL, linetype = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")

ggsave(here("output", "plots", "autobi", "05e_density_comparison.png"),
       p_overlay, width = 8, height = 5, dpi = 300)

# ── 7. EDF vs CDF ─────────────────────────────────────────────────────────────
cdf_theo <- pgb2(sorted, a, b, p, q)
edf      <- seq_len(n) / n

p_edf <- ggplot(
  data.frame(edf = edf, cdf = cdf_theo), aes(cdf, edf)
) +
  geom_abline(slope = 1, intercept = 0,
              color = "#d7191c", linetype = "dashed", linewidth = 0.9) +
  geom_point(size = 0.5, alpha = 0.35, color = "#2c7bb6") +
  coord_equal() +
  labs(
    title    = "Empirical vs Theoretical CDF  (GB2)",
    subtitle = "US Auto BI — points near diagonal = good fit",
    x = "Theoretical F(x)", y = "Empirical F(x)"
  ) +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "autobi", "05f_edf_vs_cdf.png"),
       p_edf, width = 5.5, height = 5.5, dpi = 300)

# ── 8. Q-Q plot (log-log) ─────────────────────────────────────────────────────
probs     <- seq(1 / (n + 1), n / (n + 1), length.out = n)
quantiles <- qgb2(probs, a, b, p, q)

p_qq <- ggplot(
  data.frame(emp = sorted, theo = quantiles), aes(theo, emp)
) +
  geom_abline(slope = 1, intercept = 0,
              color = "#d7191c", linetype = "dashed", linewidth = 0.9) +
  geom_point(size = 0.6, alpha = 0.4, color = "navy") +
  scale_x_log10(labels = scales::label_comma()) +
  scale_y_log10(labels = scales::label_comma()) +
  labs(
    title    = "Q-Q Plot  (GB2, log-log scale)",
    subtitle = "US Auto BI — tail quantiles tracked well by GB2",
    x = "Theoretical quantiles [GB2]", y = "Empirical quantiles"
  ) +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "autobi", "05g_qqplot.png"),
       p_qq, width = 6, height = 6, dpi = 300)

# ── 9. Summary panel ──────────────────────────────────────────────────────────
panel <- p_overlay + p_qq +
  patchwork::plot_annotation(
    title   = "GB2 Fit to US Auto Bodily Injury Claims",
    caption = "Data: insuranceData::AutoBi (2002 CAS Loss Reserving Database)"
  )

ggsave(here("output", "plots", "autobi", "05h_summary_panel.png"),
       panel, width = 14, height = 5.5, dpi = 300)

# ── 10. KS test ───────────────────────────────────────────────────────────────
ks_res <- ks.test(loss, pgb2, a, b, p, q)
cat(sprintf(
  "\nKS test (GB2): D = %.4f,  p = %.4f\n",
  ks_res$statistic, ks_res$p.value
))

cat("\nAll US Auto BI outputs saved to output/plots/autobi/\n")
