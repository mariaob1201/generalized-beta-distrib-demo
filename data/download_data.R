# Reproducible data download — run this once before any other script.
# Source: evir::danish — Danish fire insurance losses, 1980-1990
# (Copenhagen Re; McNeil 1997). 2,492 observations in millions DKK.

if (!requireNamespace("evir", quietly = TRUE))
  install.packages("evir")

library(evir)

data("danish", package = "evir")

# Check structure
str(danish)

if (is.data.frame(danish)) {

  # Version with Date and Loss columns
  df_fire <- data.frame(
    date = as.character(danish$Date),
    loss = as.numeric(danish$Loss)
  )

} else {

  # Version where danish is just a vector of losses
  df_fire <- data.frame(
    date = seq_along(danish),
    loss = as.numeric(danish)
  )

}

df_fire <- subset(df_fire, loss > 0)

dir.create("data", showWarnings = FALSE, recursive = TRUE)

write.csv(
  df_fire,
  file.path("data", "fire_losses.csv"),
  row.names = FALSE
)

cat(sprintf(
  "Saved %d observations\nLoss range: [%.4f, %.2f]\n",
  nrow(df_fire),
  min(df_fire$loss),
  max(df_fire$loss)
))