library(readr)
dir.create("results", showWarnings = FALSE)

# Select the outcome of interest and give it a generic name so the rest 
# of the code in the file can be reused across outcomes
select_scores <- function(biological_pairs, outcome_name) {
  biological_pairs |>
    select(
      relationship, distance, is_lineal, lower_person_id, higher_person_id,
      early_cohort, late_cohort,
      score_a = all_of(paste0(outcome_name, "_a")),
      score_b = all_of(paste0(outcome_name, "_b"))
    ) |>
    filter(!is.na(score_a), !is.na(score_b))
}

# Filter to early vs later birth cohorts
select_cohort <- function(pairs, cohort_start) {
  if (cohort_start == 1780) {
    filter(pairs, early_cohort == 1)
  } else {
    # the only valid cohort start years for educational attainment and 
    # occupational status are 1780 and 1860, so throw an error if 
    # a different cohort start year is passed
    stopifnot(cohort_start == 1860)
    filter(pairs, late_cohort == 1)
  }
}

estimate_correlations <- function(outcome_name, cohort_start) {
  biological_pairs |>
    select_scores(outcome_name) |>
    select_cohort(cohort_start) |>
    summarise(
      pair_count = n(),
      correlation = cor(score_a, score_b),
      .by = c(relationship, distance, is_lineal)
    ) |>
    mutate(outcome = outcome_name, cohort_start = .env$cohort_start)
}

source("01e_clark_model.R")

published_counts <- tribble(
  ~outcome_name,          ~cohort_start, ~published_pair_count,
  "occupational_status",  1780,          140616,
  "occupational_status",  1860,          366969,
  "higher_education",     1780,          134664,
  "higher_education",     1860,          368030
)

# Retrieve biological relative correlations published in Table 2 of Clark (2023)
published_correlations <- read_csv("published.csv", show_col_types = FALSE) |>
  tidyr::pivot_longer(
    -relationship, names_to = c("outcome", "cohort_start"),
    names_pattern = "(.+)_(\\d{4})", names_transform = list(cohort_start = as.integer),
    values_to = "published_correlation"
  )

correlations <- published_counts |>
  select(outcome_name, cohort_start) |>
  purrr::pmap(estimate_correlations) |>
  bind_rows() |>
  left_join(published_correlations, by = c("outcome", "cohort_start", "relationship"),
            relationship = "one-to-one") |>
  mutate(difference = correlation - published_correlation) |>
  arrange(match(outcome, published_counts$outcome_name), cohort_start,
          match(relationship, relationship_types$relationship))

stopifnot(nrow(correlations) == 44, all(correlations$correlation > 0),
          !anyNA(correlations$difference))

model_estimates <- correlations |>
  group_by(outcome, cohort_start) |>
  group_modify(function(estimates, group_keys) {
    bind_rows(
      fit_clark_model(estimates, "correlation"),
      fit_clark_model(estimates, "log_correlation")
    )
  }) |>
  ungroup()

# Calculate how closely our correlations and sample sizes match those reported by Clark
replication_summary <- correlations |>
  summarise(
    reconstructed_pair_count = sum(pair_count),
    mean_absolute_error = mean(abs(difference)),
    maximum_absolute_error = max(abs(difference)),
    .by = c(outcome, cohort_start)
  ) |>
  left_join(published_counts, by = join_by(outcome == outcome_name, cohort_start))

write_csv(correlations, "results/correlations.csv")
write_csv(model_estimates, "results/clark_wls.csv")
write_csv(replication_summary, "results/summary.csv")
