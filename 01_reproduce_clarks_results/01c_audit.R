# Start here to inspect the input data before reconstructing any relationships.
if (dir.exists("01_reproduce_clarks_results")) setwd("01_reproduce_clarks_results")
library(dplyr)
source("01a_relationships.R")
source("01b_import.R")

people <- read_pedigree()
people |>
  summarise(
    people = n(),
    known_father = sum(!is.na(father_id)),
    known_mother = sum(!is.na(mother_id)),
    occupational_scores = sum(!is.na(occupational_status)),
    education_scores = sum(!is.na(higher_education))
  ) |>
  print()

inspect_benchmark <- function(outcome_name) {
  # Check whether the higher education sheet lists the same pairs in the
  # same order under both brothers and second cousins.
  benchmark <- read_benchmark(outcome_name)
  if (outcome_name == "higher_education") {
    brother_ids <- benchmark |> filter(relationship == "brothers") |>
      select(person_id_a, person_id_b)
    cousin_ids <- benchmark |> filter(relationship == "second_cousins") |>
      select(person_id_a, person_id_b)
    stopifnot(identical(brother_ids, cousin_ids))
  }

  # Within each relationship class, count rows pairing someone with himself
  # and repeated pairs. Reversing the order of the two IDs still counts
  # as the same pair.
  message("Reference pairs for ", outcome_name)
  benchmark |>
    summarise(
      reference_rows = n(),
      self_pairs = sum(person_id_a == person_id_b),
      repeated_rows = n() - n_distinct(lower_person_id, higher_person_id),
      .by = relationship
    ) |>
    print(n = Inf)

  benchmark
}

# Keep prepared pairs separate from the pedigree throughout the replication.
benchmarks <- list(
  occupational_status = inspect_benchmark("occupational_status"),
  higher_education = inspect_benchmark("higher_education")
)
