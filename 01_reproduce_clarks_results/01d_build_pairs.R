# identify all direct ancestors of a each eligible person and return each 
# (person, ancestor) pair in a new table
trace_ancestors <- function(people, eligible_people) {
  parent_links <- people |>
    select(person_id, father_id, mother_id) |>
    tidyr::pivot_longer(c(father_id, mother_id), values_to = "parent_id",
                        values_drop_na = TRUE)

  # At depth 0, use the reference person's own ID as a placeholder for
  # ancestor_id so the first join looks up that person's parents.
  current_generation <- eligible_people |>
    transmute(reference_person_id = person_id, ancestor_id = person_id, depth = 0)
  generations <- list(current_generation)

  # Think of the `generation`/`depth` variable here as height in the 
  # genealogical tree. Each iteration of the loop moves up one level 
  # in the genealogical tree to identify the next highest set of one's 
  # direct ancestors.  
  for (generation in seq_len(max(relationship_types$depth_b))) {
    current_generation <- current_generation |>
      inner_join(parent_links, by = join_by(ancestor_id == person_id),
                 relationship = "many-to-many") |>
      # To avoid genealogical cycles, remove cases where a person is 
      # recorded to be a direct descendant of themselves
      filter(parent_id != reference_person_id) |>
      # Update ancestor_id to parent_id for the next generation, keeping
      # each ancestor only once per reference person at this depth.
      distinct(reference_person_id, ancestor_id = parent_id) |>
      mutate(depth = generation)
    generations <- append(generations, list(current_generation))
  }
  bind_rows(generations)
}

select_eligible_men <- function(people) {
  # a person is only eligible for inclusion in analysis of correlations
  # when they are at least 21 years old (or age is unknown), they are 
  # male, and they have a recorded educational attainment or occupational 
  # status
  people |>
    mutate(age_at_death = death_year - birth_year) |>
    filter(
      is_male, is.na(age_at_death) | age_at_death >= 21,
      !is.na(occupational_status) | !is.na(higher_education)
    )
}

# Step 2 also traces women and people without scores to identify their spouses.
build_candidate_pairs <- function(people, eligible_people = select_eligible_men(people)) {
  general_lineage <- people |> filter(lineage_id >= 1000)
  ancestry <- trace_ancestors(people, eligible_people)

  direct_pairs <- ancestry |>
    semi_join(eligible_people, by = join_by(ancestor_id == person_id)) |>
    semi_join(general_lineage, by = join_by(ancestor_id == person_id)) |>
    inner_join(filter(relationship_types, is_lineal), by = join_by(depth == depth_b)) |>
    transmute(
      person_id_a = ancestor_id, person_id_b = reference_person_id, relationship,
      common_ancestor_id = ancestor_id, common_mother_id = NA_real_,
      branch_id_a = ancestor_id, branch_id_b = reference_person_id
    )

  # for a given (person, ancestor) pair, add information on the parents of the 
  # ancestor to construct a branch in the genealogical tree
  branches <- ancestry |>
    inner_join(select(people, person_id, father_id, mother_id),
               by = join_by(ancestor_id == person_id)) |>
    filter(father_id != mother_id) |>
    semi_join(general_lineage, by = join_by(father_id == person_id)) |>
    rename(branch_id = ancestor_id)

  # Each relationship type is parameterized by depth on the left-hand side of the 
  # genealogical tree and depth on the right-hand side. To identify pairs 
  # corresponding to a given relationship type, simply identify the branches which 
  # end at the same parents and have the correct depths
  match_branches <- function(relationship, depth_a, depth_b) {
    first_branch <- branches |> filter(depth == depth_a)
    second_branch <- branches |> filter(depth == depth_b)

    first_branch |>
      inner_join(second_branch, by = c("father_id", "mother_id"),
                 suffix = c("_a", "_b"), relationship = "many-to-many") |>
      # The first filter condition excludes direct-descendant pairs (which are already 
      # stored in `direct_pairs`) while the latter conditions ensure uniqueness of pairs
      filter(branch_id_a != branch_id_b,
             depth_a != depth_b | branch_id_a < branch_id_b) |>
      transmute(
        person_id_a = reference_person_id_a, person_id_b = reference_person_id_b,
        relationship = .env$relationship,
        common_ancestor_id = father_id, common_mother_id = mother_id,
        branch_id_a, branch_id_b
      )
  }

  collateral_pairs <- relationship_types |>
    filter(!is_lineal) |>
    select(relationship, depth_a, depth_b) |>
    purrr::pmap(match_branches) |>
    bind_rows()

  bind_rows(direct_pairs, collateral_pairs) |>
    filter(person_id_a != person_id_b) |>
    mutate(
      lower_person_id = pmin(person_id_a, person_id_b),
      higher_person_id = pmax(person_id_a, person_id_b)
    ) |>
    left_join(
      relationship_types |>
        transmute(relationship, distance, is_lineal, same_generation = depth_a == depth_b),
      by = "relationship"
    )
}

select_biological_pairs <- function(candidate_pairs, people) {
  outcomes <- people |>
    select(person_id, birth_year, occupational_status, higher_education, is_male) |>
    mutate(birth_year = floor(birth_year))

  # In cases where a pair of individuals is related in more than one way (e.g. second-cousins 
  # via one branch and first-cousins via another), default to using the more close degree of 
  # relationship
  candidate_pairs |>
    # tabulate how many relationship types a given pair of individuals satisfy
    add_count(lower_person_id, higher_person_id, name = "candidate_count") |>
    arrange(lower_person_id, higher_person_id, distance, desc(is_lineal),
            common_ancestor_id, common_mother_id, branch_id_a, branch_id_b, person_id_a) |>
    distinct(lower_person_id, higher_person_id, .keep_all = TRUE) |>
    left_join(outcomes, by = join_by(person_id_a == person_id)) |>
    left_join(outcomes, by = join_by(person_id_b == person_id), suffix = c("_a", "_b")) |>
    filter(
      between(birth_year_b, 1780, 1919),
      is_lineal | relationship == "uncle_nephew" | between(birth_year_a, 1780, 1919),
      (!is.na(occupational_status_a) & !is.na(occupational_status_b)) |
        (!is.na(higher_education_a) & !is.na(higher_education_b))
    ) |>
    # Same-generation relatives may be split across cohorts, but are still assigned to only one
    mutate(
      early_cohort = birth_year_b < 1860 | (same_generation & birth_year_a < 1860),
      late_cohort = birth_year_b >= 1860 | (same_generation & birth_year_a >= 1860)
    )
}

# Construct and check both pair tables before estimating correlations.
dir.create("cache", showWarnings = FALSE)

candidate_pairs <- build_candidate_pairs(people)
biological_pairs <- select_biological_pairs(candidate_pairs, people)

stopifnot(
  all(biological_pairs$lower_person_id < biological_pairs$higher_person_id),
  !anyDuplicated(select(biological_pairs, lower_person_id, higher_person_id)),
  all(biological_pairs$is_male_a & biological_pairs$is_male_b),
  all(biological_pairs$early_cohort | biological_pairs$late_cohort),
  !anyNA(biological_pairs$distance)
)
saveRDS(biological_pairs, "cache/biological_pairs.rds")
