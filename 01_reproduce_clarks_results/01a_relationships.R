# For relatives such as brothers, uncles and cousins, start with people A and B.
# Trace each person's family tree upward until the two people you reach are
# full siblings (they share both parents). Each step to a parent adds 1 to
# depth_a or depth_b. Stop at the siblings, before going up to their parents.
#
# Brothers (0, 0) are already full siblings.
# Uncle and nephew (0, 1) means the uncle and the nephew's parent are siblings.
# First cousins (1, 1) each go up one generation to parents who are siblings.
#
# For direct descent, A is B's father or grandfather. Keep depth_a at 0 and
# count the steps from B up to A in depth_b.
# 
# Distance is equal to depth_a + depth_b + if(is_lineal, 0, 1). The latter term is 
# needed to account for the extra unit of distance separating people related via 
# siblings (i.e. non-lineal relationship)

relationship_types <- dplyr::tribble(
  ~workbook_label, ~relationship,                 ~depth_a, ~depth_b, ~distance, ~is_lineal, ~axis_label,
  "sons",          "brothers",                          0,        0,         1, FALSE,      "Bro",
  "father-son",    "father_son",                        0,        1,         1, TRUE,       "Son",
  "siblings-rem",  "uncle_nephew",                      0,        1,         2, FALSE,      "Nep",
  "grandson",      "grandfather_grandson",              0,        2,         2, TRUE,       "GS",
  "cousin",        "first_cousins",                     1,        1,         3, FALSE,      "C1",
  "cousin-rem",    "first_cousins_once_removed",        1,        2,         4, FALSE,      "C1R",
  "cousin2",       "second_cousins",                    2,        2,         5, FALSE,      "C2",
  "cousin2-rem",   "second_cousins_once_removed",       2,        3,         6, FALSE,      "C2R",
  "cousin3",       "third_cousins",                     3,        3,         7, FALSE,      "C3",
  "cousin3-rem",   "third_cousins_once_removed",        3,        4,         8, FALSE,      "C3R",
  "cousin4",       "fourth_cousins",                    4,        4,         9, FALSE,      "C4"
)
