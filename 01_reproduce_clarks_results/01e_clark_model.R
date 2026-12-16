
fit_clark_model <- function(estimates, error_scale) {
  # Clark uses WLS to fit the model to relative class correlations, but it's not clear
  # whether the weights are based on the standard error of the correlation or the 
  # standard error of the log(correlation), so we allow for both specifications
  model_data <- estimates |>
    mutate(
      standard_error = (1 - correlation^2) / sqrt(pair_count - 3),
      log_standard_error = standard_error / correlation
    )

  if (error_scale == "log_correlation") {
    model_data <- mutate(model_data, standard_error = log_standard_error)
  }

  model <- lm(log(correlation) ~ distance + is_lineal,
              data = model_data, weights = 1 / standard_error^2)
  persistence <- exp(coef(model)[["distance"]])

  tibble(
    standard_error_scale = error_scale,
    persistence = persistence,
    marital_genetic_correlation = 2 * persistence - 1,
    heritability = exp(coef(model)[["(Intercept)"]]),
    lineal_multiplier = exp(coef(model)[["is_linealTRUE"]]),
    r_squared = summary(model)$r.squared
  )
}
