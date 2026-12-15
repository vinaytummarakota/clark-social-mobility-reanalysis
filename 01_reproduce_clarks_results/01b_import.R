# Read the header first so column order can change without changing the import.
# Both benchmark sheets have two unused "nid" headers. Skip both by name.
read_named_columns <- function(workbook, sheet, column_types) {
  headers <- readxl::read_excel(
    workbook, sheet = sheet, n_max = 0, .name_repair = "minimal"
  ) |> names()

  missing_headers <- setdiff(names(column_types), headers)
  if (length(missing_headers)) {
    stop("Missing columns in ", sheet, ": ", paste(missing_headers, collapse = ", "))
  }

  types <- column_types[headers]
  types[is.na(types)] <- "skip"
  readxl::read_excel(workbook, sheet = sheet, col_types = unname(types))
}

read_pedigree <- function() {
  # readxl treats the malformed father ID in G163881 as missing.
  read_named_columns(
    workbook = "../raw_data/pnas.2300926120.sd01.xlsx",
    sheet = "Data",
    column_types = c(
      nid = "numeric", pid = "numeric", dfem = "numeric",
      byr = "numeric", dyr = "numeric",
      pid_fath = "numeric", pid_moth = "numeric",
      occ = "numeric", ded = "numeric"
    )
  ) |>
    transmute(
      lineage_id = nid,
      person_id = pid,
      is_male = dfem == 0,
      birth_year = byr,
      death_year = dyr,
      father_id = pid_fath,
      mother_id = pid_moth,
      occupational_status = occ,
      higher_education = ded
    ) |>
    distinct() |>
    # Exclude all versions of an ID if the records disagree.
    filter(n() == 1, .by = person_id) |>
    # No person has ID 0. Treat a zero parent ID as unknown.
    mutate(
      father_id = na_if(father_id, 0),
      mother_id = na_if(mother_id, 0)
    ) |>
    # A person cannot be their own parent. Remove only the invalid link
    # so we keep the person's outcomes and any valid link to the other parent.
    mutate(
      father_id = na_if(father_id, person_id),
      mother_id = na_if(mother_id, person_id)
    )
}

read_benchmark <- function(outcome_name) {
  shared_types <- c(
    relationship = "text", pid0 = "numeric", pid1 = "numeric",
    per1780 = "numeric", per1860 = "numeric"
  )

  if (outcome_name == "occupational_status") {
    benchmark <- read_named_columns(
      workbook = "../raw_data/pnas.2300926120.sd02.xlsx",
      sheet = "Table 2 Occ Stat 1780-1919",
      column_types = c(shared_types, occ0 = "numeric", occ1 = "numeric")
    ) |>
      rename(reference_score_a = occ0, reference_score_b = occ1)
  } else {
    stopifnot(outcome_name == "higher_education")
    benchmark <- read_named_columns(
      workbook = "../raw_data/pnas.2300926120.sd03.xlsx",
      sheet = "Table 2 Ded 1780-1919",
      column_types = c(shared_types, ded0 = "numeric", ded1 = "numeric")
    ) |>
      rename(reference_score_a = ded0, reference_score_b = ded1)
  }

  benchmark |>
    filter(relationship != "random") |>
    rename(
      workbook_label = relationship,
      person_id_a = pid0, person_id_b = pid1,
      early_cohort = per1780, late_cohort = per1860
    ) |>
    inner_join(relationship_types, by = "workbook_label", unmatched = c("error", "drop")) |>
    mutate(
      lower_person_id = pmin(person_id_a, person_id_b),
      higher_person_id = pmax(person_id_a, person_id_b)
    )
}
