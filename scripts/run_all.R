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
  "07_censored_model.R",
  # Integrative analysis: additional blocks (metals, nutrients, microbiology,
  # microplastics). 10 uses tables/S4 from 07; 11-13 need cmdstanr.
  "08_harmonise_blocks.R",
  "09_mfa_exploratory.R",
  "10_removal_other_blocks.R",
  "11_mp_count_model.R",          # ~1 min
  "12_mp_size_models.R",          # ~10 min
  "13_mp_point_process.R"         # ~40 min
)

for (s in stages) {
  message("\n=== Running scripts/", s, " ===")
  source(file.path("scripts", s))
}
