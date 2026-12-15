# Run from the repository root or from this directory.
if (dir.exists("01_reproduce_clarks_results")) setwd("01_reproduce_clarks_results")
source("01c_audit.R")
source("01d_build_pairs.R")

source("01f_estimates.R")
print(replication_summary)

# Compare with the prepared sheets only after writing the independent estimates.
source("01g_validate_pairs.R")
source("01h_plot.R")
