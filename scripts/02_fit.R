# Script 2: Parameter Estimation & Model Comparison
# Fits GB2 (primary), Lognormal, Weibull, and Pareto to insurance losses.
# Compares models via AIC, BIC, and log-likelihood.

rm(list = ls())

pkgs <- c("GB2", "fitdistrplus", "actuar", "ggplot2", "dplyr", "here")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}))

# ── Load data ──────────────────────────────────────────────────────────────────
df   <- read.csv(here("data", "lossalae.csv"))
loss <- df$loss

dir.create(here("output", "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("output", "plots"),  showWarnings = FALSE, recursive = TRUE)

# ── 1. GB2 via Maximum Likelihood (mlfit.gb2) ─────────────────────────────────
cat("Fitting GB2...\n")
set.seed(42)
fit_gb2 <- mlfit.gb2(loss)

gb2_params <- fit_gb2[[1]]
gb2_se     <- fit_gb2[[2]]

cat("\n== GB2 parameter estimates ==\n")
cat(sprintf("  a = %.4f  (SE = %.4f)\n", gb2_params["a"], gb2_se["a"]))
cat(sprintf("  b = %.4f  (SE = %.4f)\n", gb2_params["b"], gb2_se["b"]))
cat(sprintf("  p = %.4f  (SE = %.4f)\n", gb2_params["p"], gb2_se["p"]))
cat(sprintf("  q = %.4f  (SE = %.4f)\n", gb2_params["q"], gb2_se["q"]))

gb2_loglik <- fit_gb2[[3]]
gb2_aic    <- -2 * gb2_loglik + 2 * 4
gb2_bic    <- -2 * gb2_loglik + log(length(loss)) * 4

# ── 2. Lognormal ──────────────────────────────────────────────────────────────
cat("\nFitting Lognormal...\n")
fit_ln  <- fitdist(loss, "lnorm")
ln_aic  <- fit_ln$aic
ln_bic  <- fit_ln$bic
ln_ll   <- fit_ln$loglik

# ── 3. Weibull ────────────────────────────────────────────────────────────────
cat("Fitting Weibull...\n")
fit_wb  <- fitdist(loss, "weibull")
wb_aic  <- fit_wb$aic
wb_bic  <- fit_wb$bic
wb_ll   <- fit_wb$loglik

# ── 4. Pareto (via actuar) ────────────────────────────────────────────────────
cat("Fitting Pareto...\n")
fit_par <- fitdist(loss, "pareto",
                   start = list(shape = 2, scale = median(loss)),
                   lower = c(0.01, 1))
par_aic <- fit_par$aic
par_bic <- fit_par$bic
par_ll  <- fit_par$loglik

# ── 5. Comparison table ───────────────────────────────────────────────────────
comparison <- data.frame(
  Model  = c("GB2", "Lognormal", "Weibull", "Pareto"),
  Params = c(4, 2, 2, 2),
  LogLik = round(c(gb2_loglik, ln_ll, wb_ll, par_ll), 2),
  AIC    = round(c(gb2_aic, ln_aic, wb_aic, par_aic), 2),
  BIC    = round(c(gb2_bic, ln_bic, wb_bic, par_bic), 2)
)
comparison <- comparison[order(comparison$AIC), ]
comparison$Delta_AIC <- round(comparison$AIC - min(comparison$AIC), 2)

cat("\n== Model comparison (sorted by AIC) ==\n")
print(comparison, row.names = FALSE)

write.csv(comparison, here("output", "tables", "02_model_comparison.csv"),
          row.names = FALSE)

# Save GB2 parameters for use by validation script
gb2_result <- data.frame(
  param = c("a", "b", "p", "q"),
  estimate = as.numeric(gb2_params),
  se       = as.numeric(gb2_se)
)
write.csv(gb2_result, here("output", "tables", "02_gb2_params.csv"),
          row.names = FALSE)

cat("\nGB2 params and model comparison saved to output/tables/\n")

# ── 6. Competitor density overlay ─────────────────────────────────────────────
a <- gb2_params["a"]; b <- gb2_params["b"]
p <- gb2_params["p"]; q <- gb2_params["q"]

x_seq <- seq(quantile(loss, 0.001), quantile(loss, 0.98), length.out = 500)

density_df <- rbind(
  data.frame(x = x_seq, y = dgb2(x_seq, a, b, p, q),       model = "GB2"),
  data.frame(x = x_seq, y = dlnorm(x_seq, fit_ln$estimate["meanlog"],
                                    fit_ln$estimate["sdlog"]),  model = "Lognormal"),
  data.frame(x = x_seq, y = dweibull(x_seq, fit_wb$estimate["shape"],
                                      fit_wb$estimate["scale"]), model = "Weibull"),
  data.frame(x = x_seq, y = dpareto(x_seq, fit_par$estimate["shape"],
                                      fit_par$estimate["scale"]), model = "Pareto")
)

p_overlay <- ggplot() +
  geom_histogram(data = data.frame(loss = loss),
                 aes(x = loss, y = after_stat(density)),
                 bins = 60, fill = "grey80", color = "white") +
  geom_line(data = density_df, aes(x, y, color = model, linetype = model),
            linewidth = 0.9) +
  scale_x_continuous(limits = c(0, quantile(loss, 0.98)),
                     labels = scales::label_comma()) +
  scale_color_manual(values = c(GB2 = "firebrick", Lognormal = "steelblue",
                                Weibull = "darkgreen", Pareto = "darkorange")) +
  labs(title = "Model Density Comparison",
       subtitle = "Fitted densities overlaid on insurance loss histogram",
       x = "Loss amount (USD)", y = "Density",
       color = "Model", linetype = "Model") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "02_density_comparison.png"), p_overlay,
       width = 8, height = 5, dpi = 300)

cat("Density comparison plot saved.\n")
