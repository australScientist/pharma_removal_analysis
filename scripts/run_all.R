# Runs the full pipeline top to bottom, in dependency order.
# Run from the repository root: source("scripts/run_all.R")
#
# Each stage writes its outputs to cache/ (intermediate .rds objects, not
# tracked in git), plots/, and tables/. Re-running a later stage alone is
# safe as long as the stages it depends on have been run at least once.

stages <- c(
  "01_data_prep.R",
  "02_ordination.R",
  "03_ordinal_model.R",
  "04_quantitative_model.R",
  "05_diagnostics.R",
  "06_final_figure.R",
  "07_censored_model.R"
)

for (s in stages) {
  message("\n=== Running scripts/", s, " ===")
  source(file.path("scripts", s))
}
