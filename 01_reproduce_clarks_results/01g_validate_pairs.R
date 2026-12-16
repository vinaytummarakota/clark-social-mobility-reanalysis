# Audit only. The benchmark workbooks never enter the main estimates.
pair_keys <- c("relationship", "lower_person_id", "higher_person_id")

# Only calculate the correlation between two variables if both have 
# non-zero variance and at least 2 pairs of observations
safe_correlation <- function(score_a, score_b) {
  if (length(score_a) < 2 || sd(score_a) == 0 || sd(score_b) == 0) {
    return(NA_real_)
  }
  cor(score_a, score_b)
}

compare_cohort <- function(cohort_start, reference, reconstructed) {
  cohort <- select_cohort(reference, cohort_start)

  # Calculation correlations in Clark's data
  raw <- cohort |>
    summarise(
      raw_pair_count = n(),
      raw_correlation = cor(reference_score_a, reference_score_b),
      .by = relationship
    )

  # Calculate correlations in the subset of Clark's data that we were able to biologically link
  supported <- cohort |>
    filter(has_pedigree_support) |>
    summarise(
      supported_pair_count = n(),
      supported_correlation = safe_correlation(pedigree_score_a, pedigree_score_b),
      .by = relationship
    )

  # Calculate correlations in our reconstructed dataset
  matched <- reconstructed |>
    semi_join(cohort, by = pair_keys) |>
    summarise(
      matched_pair_count = n(),
      matched_correlation = safe_correlation(score_a, score_b),
      .by = relationship
    )

  raw |>
    left_join(supported, by = "relationship") |>
    left_join(matched, by = "relationship") |>
    mutate(cohort_start = .env$cohort_start)
}

audit_outcome <- function(outcome_name) {
  # Retrieve Clark's genealogical classifications for the outcome in question
  benchmark <- benchmarks[[outcome_name]]
  # Retrieve our reconstructed genealogical classifications for the outcome in question
  reconstructed <- select_scores(biological_pairs, outcome_name)
  pedigree_scores <- people |> select(person_id, pedigree_score = all_of(outcome_name))
  # Recall that `candidate_pairs` is the set of all pairs with some genealogical relation, including 
  # pairs of individuals who are related in more than one way (e.g. first-cousins in one way, second
  # cousins in another)
  supported_keys <- candidate_pairs |>
    select(all_of(pair_keys)) |>
    distinct() |>
    mutate(has_pedigree_support = TRUE)
  # `reconstructed`, on the other hand, only refers to those pairs that survived the final selection
  # process
  retained_keys <- reconstructed |>
    select(all_of(pair_keys)) |>
    mutate(is_retained = TRUE)

  # Join the pairs Clark identified with the pairs we were able to biologically link 
  # and the pairs we ultimately retained in the analytic sample
  reference <- benchmark |>
    left_join(supported_keys, by = pair_keys) |>
    left_join(retained_keys, by = pair_keys) |>
    mutate(
      has_pedigree_support = coalesce(has_pedigree_support, FALSE),
      is_retained = coalesce(is_retained, FALSE)
    ) |>
    left_join(pedigree_scores, by = join_by(person_id_a == person_id)) |>
    left_join(pedigree_scores, by = join_by(person_id_b == person_id),
              suffix = c("_a", "_b"))
  
  # Calculate duplicates in Clark's data
  reference_counts <- reference |>
    summarise(reference_rows = n(), self_pairs = sum(person_id_a == person_id_b),
              .by = relationship)

  # Remove any duplicates in Clark's data
  unique_reference <- reference |>
    filter(lower_person_id < higher_person_id) |>
    distinct(relationship, lower_person_id, higher_person_id, .keep_all = TRUE)

  coverage <- unique_reference |>
    summarise(
      distinct_reference_pairs = n(),
      supported_pairs = sum(has_pedigree_support),
      retained_pairs = sum(is_retained),
      .by = relationship
    )

  # Identify any pairs we identified in our reconstruction that are not matched 
  # in Clark's data
  pair_audit <- reconstructed |>
    count(relationship, name = "reconstructed_pairs") |>
    full_join(reference_counts, by = "relationship") |>
    full_join(coverage, by = "relationship") |>
    mutate(
      outcome = outcome_name,
      repeated_pairs_in_benchmark = reference_rows - self_pairs - distinct_reference_pairs,
      additional_pairs = reconstructed_pairs - retained_pairs,
      # There are two known problems with Clark's data, both tracing back to the same issue
      # - Clark's occupational status data on second cousins is missing
      # - Clark accidentally duplicates sibling occupational status pairs and records them as second cousins
      # 
      # We record both problems below.
      status = case_when(
        is.na(reference_rows) ~ "missing",
        outcome == "higher_education" & relationship == "brothers" ~ "duplicates_second_cousin_ids",
        .default = "available"
      )
    )

  # save the relative pairs that our reconstruction fails to identify, but are present in 
  # Clark's data
  unique_reference |>
    filter(!is_retained) |>
    select(all_of(pair_keys), has_pedigree_support) |>
    write_csv(file.path("cache", paste0(outcome_name, "_exceptions.csv")))

  # compare correlations between Clark's data and our reconstruction
  comparison <- bind_rows(
    compare_cohort(1780, reference, reconstructed),
    compare_cohort(1860, reference, reconstructed)
  ) |>
    mutate(outcome = outcome_name)

  list(pair_audit = pair_audit, comparison = comparison)
}

# Count unordered pairs once, even when they are related in more than one biological way
candidate_pairs |>
  count(lower_person_id, higher_person_id, name = "candidate_count") |>
  count(candidate_count, name = "unordered_pairs") |>
  mutate(excluded_for_multiple_paths = candidate_count > 1) |>
  write_csv("results/path_counts.csv")

audits <- purrr::map(unique(correlations$outcome), audit_outcome)
audits |>
  purrr::map("pair_audit") |>
  bind_rows() |>
  write_csv("results/pair_audit.csv")

comparisons <- audits |> purrr::map("comparison") |> bind_rows()
correlations |>
  left_join(comparisons, by = c("outcome", "cohort_start", "relationship")) |>
  write_csv("results/benchmark.csv")
