# Script 1: Exploratory Data Analysis
# Dataset: Danish fire insurance losses (evir::danish, 1980-1990)
# Variable of interest: loss (claim severity in millions DKK, heavy-tailed)

rm(list = ls())

pkgs <- c("ggplot2", "dplyr", "here")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}))

# ── Load data ─────────────────────────────────────────────────────────────────
data_path <- here("data", "fire_losses.csv")
if (!file.exists(data_path)) stop("Run data/download_data.R first.")

df   <- read.csv(data_path)
loss <- df$loss
n    <- length(loss)

cat("== Danish fire loss summary (millions DKK) ==\n")
print(summary(loss))
cat(sprintf("n = %d | skewness = %.3f | excess kurtosis = %.3f\n",
            n,
            mean(((loss - mean(loss)) / sd(loss))^3),
            mean(((loss - mean(loss)) / sd(loss))^4) - 3))

dir.create(here("output", "plots"), showWarnings = FALSE, recursive = TRUE)

# ── 1. Histogram on original scale ────────────────────────────────────────────
p1 <- ggplot(df, aes(x = loss)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60,
                 fill = "steelblue", color = "white", alpha = 0.85) +
  geom_density(color = "firebrick", linewidth = 0.9, adjust = 1.2) +
  scale_x_continuous(labels = scales::label_comma()) +
  labs(title = "Danish Fire Insurance Loss Distribution",
       subtitle = paste0("n = ", n,
                        "  |  evir::danish  |  1980-1990  |  millions DKK"),
       x = "Loss (millions DKK)", y = "Density") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "01_histogram.png"), p1,
       width = 7, height = 4.5, dpi = 300)

# ── 2. Histogram on log scale (reveals tail shape) ────────────────────────────
p2 <- ggplot(df, aes(x = loss)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60,
                 fill = "steelblue", color = "white", alpha = 0.85) +
  scale_x_log10(labels = scales::label_comma()) +
  labs(title = "Danish Fire Insurance Loss (log scale)",
       subtitle = "Heavy right tail is evident in log space",
       x = "Loss (log scale, millions DKK)", y = "Density") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "01_histogram_log.png"), p2,
       width = 7, height = 4.5, dpi = 300)

# ── 3. Empirical CDF ──────────────────────────────────────────────────────────
sorted   <- sort(loss)
ecdf_val <- seq_len(n) / n

p3 <- ggplot(data.frame(x = sorted, y = ecdf_val), aes(x, y)) +
  geom_step(color = "steelblue", linewidth = 0.8) +
  scale_x_log10(labels = scales::label_comma()) +
  labs(title = "Empirical CDF — Danish Fire Losses",
       x = "Loss (log scale)", y = "F(x)") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "01_ecdf.png"), p3,
       width = 7, height = 4.5, dpi = 300)

# ── 4. Mean Excess Function (MEF) ─────────────────────────────────────────────
# MEF(u) = E[X - u | X > u]. Increasing MEF → heavy tail (Pareto-like).
thresholds <- quantile(loss, seq(0.05, 0.90, by = 0.01))
mef <- sapply(thresholds, function(u) mean(loss[loss > u] - u))

p4 <- ggplot(data.frame(u = thresholds, mef = mef), aes(u, mef)) +
  geom_line(color = "darkorange", linewidth = 1) +
  geom_point(size = 1.2, color = "darkorange") +
  scale_x_log10(labels = scales::label_comma()) +
  labs(title = "Mean Excess Function — Danish Fire",
       subtitle = "Increasing trend confirms heavy right tail",
       x = "Threshold u (log scale)", y = "E[X - u | X > u]") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "01_mef.png"), p4,
       width = 7, height = 4.5, dpi = 300)

# ── 5. Log-log survival plot (Pareto detection) ───────────────────────────────
# Drop s = 0 (last rank) to avoid log(0) = -Inf warning.
surv_df <- data.frame(x = sorted, s = 1 - ecdf_val)
surv_df <- surv_df[surv_df$s > 0, ]
p5 <- ggplot(surv_df, aes(x, s)) +
  geom_point(size = 0.7, alpha = 0.5, color = "steelblue") +
  scale_x_log10(labels = scales::label_comma()) +
  scale_y_log10() +
  labs(title = "Log-Log Survival Plot — Danish Fire",
       subtitle = "Near-linear trend in log-log space signals heavy tail",
       x = "Loss (log scale)", y = "P(X > x) (log scale)") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "01_loglog_survival.png"), p5,
       width = 7, height = 4.5, dpi = 300)

cat("Plots saved to output/plots/\n")
