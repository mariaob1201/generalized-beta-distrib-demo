# Reproducible data download — run this once before any other script.
# Source: actuar::lossalae (General Liability Claims, Klugman et al. 2012)
# 1,500 observations: loss amount + allocated loss adjustment expense (ALAE).

if (!requireNamespace("actuar", quietly = TRUE)) install.packages("actuar")
library(actuar)

data("lossalae")

dir.create(here::here("data"), showWarnings = FALSE, recursive = TRUE)
write.csv(lossalae, here::here("data", "lossalae.csv"), row.names = FALSE)

cat(sprintf(
  "Saved %d observations to data/lossalae.csv\n  loss range: [%.0f, %.0f]\n  ALAE range: [%.0f, %.0f]\n",
  nrow(lossalae),
  min(lossalae$loss), max(lossalae$loss),
  min(lossalae$alae), max(lossalae$alae)
))
