# Script 2: Parameter Estimation & Model Comparison
# Dataset: Danish fire insurance losses (evir::danish, 1980-1990)
# Fits GB2 (primary), Lognormal, Weibull, and Pareto via MLE.
# Compares models via AIC, BIC, and log-likelihood.
#
# NOTE: fitdistrplus::fitdist is used for GB2 (not mlfit.gb2) because
# mlfit.gb2's internal moment-based starting values fail on this data's
# extreme kurtosis (excess kurtosis ~ 482). fitdist lets us supply
# explicit starting values.

rm(list = ls())

pkgs <- c("GB2", "fitdistrplus", "actuar", "ggplot2", "dplyr", "here")
invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}))

# ── Load data ────────────────────────────────────────────────────────────────
df   <- read.csv(here("data", "fire_losses.csv"))
loss <- df$loss

dir.create(here("output", "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("output", "plots"),  showWarnings = FALSE, recursive = TRUE)

# ── 1. GB2 — MLE via fitdistrplus with explicit starting values ───────────────
cat("Fitting GB2...\n")
set.seed(42)

# dgb2 formals are shape1, scale, shape2, shape3 (not a, b, p, q)
fit_gb2 <- fitdist(
  loss, "gb2",
  start  = list(shape1 = 0.8, scale = 2.0,
                shape2 = 0.5, shape3 = 0.5),
  lower  = c(shape1 = 0.01, scale = 0.01,
             shape2 = 0.01, shape3 = 0.01),
  method = "mle"
)

# Map to conventional a, b, p, q labels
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
gb2_aic    <- fit_gb2$aic
gb2_bic    <- fit_gb2$bic

cat("\n== GB2 parameter estimates ==\n")
cat(sprintf("  a = %.4f  (SE = %.4f)\n", a, gb2_se["a"]))
cat(sprintf("  b = %.4f  (SE = %.4f)\n", b, gb2_se["b"]))
cat(sprintf("  p = %.4f  (SE = %.4f)\n", p, gb2_se["p"]))
cat(sprintf("  q = %.4f  (SE = %.4f)\n", q, gb2_se["q"]))

# ── 2. Lognormal ──────────────────────────────────────────────────────────────
cat("\nFitting Lognormal...\n")
fit_ln <- fitdist(loss, "lnorm")

# ── 3. Weibull ────────────────────────────────────────────────────────────────
cat("Fitting Weibull...\n")
fit_wb <- fitdist(loss, "weibull")

# ── 4. Pareto (via actuar) ────────────────────────────────────────────────────
cat("Fitting Pareto...\n")
fit_par <- fitdist(loss, "pareto",
                   start = list(shape = 2, scale = median(loss)),
                   lower = c(0.01, 0.01))

# ── 5. Comparison table ───────────────────────────────────────────────────────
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

cat("\n== Model comparison (sorted by AIC) ==\n")
print(comparison, row.names = FALSE)

write.csv(comparison,
          here("output", "tables", "02_model_comparison.csv"),
          row.names = FALSE)

# Save GB2 parameters for 03_validate.R
write.csv(
  data.frame(
    param    = c("a", "b", "p", "q"),
    estimate = as.numeric(gb2_params),
    se       = as.numeric(gb2_se)
  ),
  here("output", "tables", "02_gb2_params.csv"),
  row.names = FALSE
)

cat("\nGB2 params and model comparison saved to output/tables/\n")

# ── 6. Density overlay ────────────────────────────────────────────────────────
x_seq <- seq(quantile(loss, 0.001), quantile(loss, 0.98), length.out = 500)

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
  geom_histogram(data = data.frame(loss = loss),
                 aes(x = loss, y = after_stat(density)),
                 bins = 60, fill = "grey80", color = "white") +
  geom_line(data = density_df,
            aes(x, y, color = model, linetype = model),
            linewidth = 0.9) +
  scale_x_continuous(limits = c(0, quantile(loss, 0.98)),
                     labels = scales::label_comma()) +
  scale_color_manual(
    values = c(GB2 = "firebrick", Lognormal = "steelblue",
               Weibull = "darkgreen", Pareto = "darkorange")
  ) +
  labs(title    = "Model Density Comparison — Danish Fire Losses",
       subtitle = "Fitted densities overlaid on fire loss histogram",
       x = "Loss (millions DKK)", y = "Density",
       color = "Model", linetype = "Model") +
  theme_minimal(base_size = 13)

ggsave(here("output", "plots", "02_density_comparison.png"),
       p_overlay, width = 8, height = 5, dpi = 300)

cat("Density comparison plot saved.\n")
