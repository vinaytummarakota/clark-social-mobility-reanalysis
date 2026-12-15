# Step 1 — Reconstructing Clark’s biological pairs

Run `Rscript 01_reproduce_clarks_results/01i_run.R` from the repository root with R 4.1 or later, dplyr 1.1.1 or later, readxl, readr, tidyr, purrr and ggplot2. The raw workbooks stay unchanged. The first import warns about malformed paternal ID G163881 in sd01, treated as missing. Each run reads the source workbooks directly. The cache folder holds generated pair data and audit exceptions.

[Clark (2023), Table 2 and Eq. 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10319028/) supply the targets and regression specification. The paper's Table 2 is distinct from the numbered Excel datasets. The targets in published.csv are the 11 biological relationships for two outcomes in two periods. Random controls are outside the pedigree analysis.

## Reading the code

Review the files in alphabetical order. Run `01c_audit.R` alone to explore the data or `01i_run.R` for the full replication. The audit loads the import and relationship helpers.

| File | Purpose |
|---|---|
| `01a_relationships.R` | Define relationship names, branch depths and Clark distances. |
| `01b_import.R` | Read named worksheets and columns and clean person IDs. |
| `01c_audit.R` | Inspect parent and outcome coverage, self-pairs, repeated rows and the duplicated education block. |
| `01d_build_pairs.R` | Trace ancestors, join sibling branches, deduplicate, assign cohorts and check pair integrity. |
| `01e_clark_model.R` | Define Clark’s weighted regression model. |
| `01f_estimates.R` | Calculate correlations and fit the regressions. |
| `01g_validate_pairs.R` | Compare reconstructed pairs with the prepared spreadsheets. |
| `01h_plot.R` | Plot published and reconstructed correlations. |
| `01i_run.R` | Run the entire workflow. |

For example, to inspect brothers with occupational scores in the earlier cohort after running the script in R, use

```r
biological_pairs |>
  filter(relationship == "brothers", early_cohort) |>
  select(person_id_a, person_id_b, occupational_status_a, occupational_status_b) |>
  tidyr::drop_na()
```

## Findings

The reconstruction produces 518,940 unique unordered male pairs with at least one complete outcome. Across 44 Pearson correlations the mean absolute difference from the paper is 0.0100. Four round to the published three decimals. The largest gap is 0.0357 for higher education among third cousins once removed in the early period. Differences are substantial relative to some small distant-relative correlations.

| Outcome | Birth years | Rebuilt N | Paper N | Mean absolute difference |
|---|---|---:|---:|---:|
| Occupation | 1780–1859 | 145,818 | 140,616 | .0101 |
| Occupation | 1860–1919 | 391,985 | 366,969 | .0088 |
| Higher education | 1780–1859 | 136,807 | 134,664 | .0123 |
| Higher education | 1860–1919 | 374,855 | 368,030 | .0088 |

![Published and reconstructed correlations](results/comparison.png)

The source labels `sons` and `siblings-rem` become `brothers` and `uncle_nephew` in the outputs.

## Reconstruction

The reconstruction uses only the Data sheet of sd01. It collapses identical analysis records and excludes conflicting person IDs from the person lookup. Zero and self parent links are discarded. Equal nonmissing parental IDs can establish a shared couple even when no separate mother record exists. The common male ancestor must resolve to a general lineage (lineage_id at least 1000). Endpoints must be male with no recorded death before age 21. Unknown lifespans remain eligible. These sample rules are inferred from the prepared data and may differ from Clark's unpublished filters.

For each endpoint, follow both parents for up to four steps. Direct matches at one or two steps identify fathers and grandfathers. For collateral kin, join two distinct full siblings on both parental IDs. Their descendants at equal depths 0 through 4 give brothers through fourth cousins. Depths differing by one give uncle–nephew through third cousins once removed. At equal depth, the smaller sibling branch ID comes first. Otherwise the earlier generation comes first.

The file `cache/biological_pairs.rds` stores `person_id_a` and `person_id_b` in that order. The unique unordered key is `lower_person_id` and `higher_person_id`. For collateral relationships, `common_ancestor_id` and `common_mother_id` identify the shared couple and `branch_id_a` and `branch_id_b` identify their children. For direct descent, the common ancestor is person A and the branches are the endpoints. The field `candidate_count` counts candidate records before deduplication. Keep the shortest Clark distance among the 11 classes, breaking ties by direct descent then IDs. The script checks uniqueness, sex, self-pairs and cohort coverage.

Birth years are floored. For father, grandfather and uncle pairs the younger generation must be born in 1780–1919. For other classes both must fall in that window. Cross-generation pairs use the younger generation's cohort. Equal-generation pairs enter each cohort represented by either member, following the prevailing workbook convention. Thus the two estimates can share pairs. Each pair counts once per outcome within a cohort. The source variables `occ` and `ded` become `occupational_status` and `higher_education`, with suffixes `_a` and `_b` for each person. Higher education is binary.

## Audit and limitations

The initial audit reads sd02 and sd03 into a separate list of benchmarks. Only the sd01 pedigree enters reconstruction. The pipeline writes the independent estimates before comparing pairs in `01g_validate_pairs.R`.

- In results/pair_audit.csv, `distinct_reference_pairs` removes self-pairs and repeated unordered IDs within labels. `supported_pairs` asks whether any independently reconstructed path supports the label. `retained_pairs` also requires the closest label, outcome and birth rules. `additional_pairs` counts rebuilt pairs absent under that label in the reference. Exceptions are in cache/*_exceptions.csv.
- The occupation workbook lacks second cousins. The education workbook repeats the entire ordered vector of 43,560 second-cousin pairs as sons. The script verifies that equality. Only 83 of those distinct pairs also have a full-sibling path. The independent brother estimates are .472 and .326 against .479 and .326 in the paper.
- Excluding the corrupted education sons block, 436,588 of 436,610 occupation and 439,073 of 439,085 education distinct non-self pair-label combinations have pedigree support. After all filters and closest-label selection, 425,301 and 428,169 remain respectively. These are coverage counts across labels, not exact agreement on the analysis sample. The released workbooks do not explain every additional pair. For example, the reconstruction retains all non-self father–son pairs plus 1,966 occupation and 1,625 education pairs.
- In results/benchmark.csv, raw uses the released rows, scores and period flags as supplied. Supported keeps their flags and multiplicities but requires pedigree support and uses sd01 scores. Matched uses the intersection of their flagged IDs and the final unique pairs under the same label. These are diagnostics only. Missing estimates indicate absent classes or zero variation. Even raw reproduces only 34 of 44 published values to three decimals. Some flags contradict dates, including 7,465 occupation third-cousin rows flagged early despite both births being in the later period.
- Eq. 3 regresses log correlation on distance and a direct-descent indicator. Persistence b is the exponentiated slope, m is 2b − 1 and h² is the exponentiated intercept. The two fits use inverse variance weights with approximate SE(r) = (1 − r²)/sqrt(N − 3) or delta-method SE(log r) = SE(r)/r. The paper discusses both scales. Neither accounts for shared relatives. These descriptive fits are sensitive to weighting and do not identify a genetic mechanism. Exact supplementary regression estimates were not verified.
