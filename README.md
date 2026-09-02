# Pharmaceutical Apparent Removal — Wastewater Treatment Plant Analysis

Statistical analysis of pharmaceutical compound removal across a wastewater treatment plant, comparing winter and summer sampling campaigns. This repository holds the R analysis pipeline for the data-analysis component of a multi-author research collaboration with CENPAT (Centro Nacional Patagónico). It's shared here to document the statistical methodology and as a portfolio piece.

**Data is not included.** The underlying dataset belongs to the collaboration and isn't mine to publish — see [Data](#data) below for what you'd need to run the script yourself.

## What the pipeline does

The pipeline is split into staged scripts under `scripts/`, run in order (or all at once via `scripts/run_all.R`):

| Script | What it does |
|---|---|
| `00_setup.R` | Libraries, palette, shared paths, the convergence-check helper |
| `01_data_prep.R` | Loads and harmonizes the two campaigns, handles mismatched column types and campaign-specific detection limits, normalizes analyte names, filters ~56 compounds down to those with usable variance |
| `02_ordination.R` | Categorical PCA (CATPCA) ordination and the Dimension-2 evidence table |
| `03_ordinal_model.R` | Influent→effluent transition pairing (Sankey) and the ordinal regression models (hierarchical, no-pooling, null, analytical-shift, harmonised-sensitivity variants), compared by WAIC |
| `04_quantitative_model.R` | Quantitative log-normal model on four fully-quantified tracer compounds |
| `05_diagnostics.R` | Joint diagnostics for the ordinal and quantitative models: convergence, posterior predictive checks, PSIS-LOO, outlier robustness, prior sensitivity |
| `06_final_figure.R` | The combined persistence/removal figure for the manuscript |
| `07_censored_model.R` | The **censored log-normal model** — the primary, recommended analysis, modeling concentrations directly on the log scale with a left/interval-censored likelihood — plus its full diagnostic suite (censoring-aware PPC, PSIS-LOO, prior sensitivity, LOD/2-substitution comparison, leave-one-campaign-out) |

Each stage after `01_data_prep.R` reads the `.rds` objects the earlier stages cached under `cache/` (not tracked in git — see [Data](#data)), so re-running one stage doesn't require refitting every model that came before it. Figures land in `plots/`, summary tables in `tables/`.

## Methodology notes

A few choices in the pipeline are non-obvious and are documented inline where they occur:

- Hierarchical clustering on the ordination was evaluated and dropped — no linkage method supports more than two groups under a valid distance metric, and the surviving structure is a continuous gradient, not discrete clusters
- With only two sampling events, "campaign" is treated as a confounded contrast (season, flow, analytical batch, and detection limits all differ between the two days at once) rather than attributed to any single cause, and PERMANOVA is deliberately not used to avoid pseudoreplication
- The censored likelihood is compared directly against the common LOD/2-substitution approach on this dataset, rather than justified by citation alone
- Every model carries a hard convergence guard and is checked with a prior predictive simulation before its posterior is trusted

## Repository contents

```
scripts/    the pipeline (00_setup.R … 07_censored_model.R, run_all.R)
README.md   this file
LICENSE
```

Running any script creates `plots/`, `tables/`, and `cache/` alongside `scripts/` — none of these are tracked in git (see `.gitignore`).

## Data

To run this yourself, you'd need the source file at `Datos/Fármacos CENPAT- Paper 1.xlsx` in the repository root, matching the sheet layout `01_data_prep.R` expects (see its data-loading section for the exact cell ranges). That file is not included here, since the dataset belongs to the CENPAT collaboration. With it in place, run `source("scripts/run_all.R")` from the repository root.

## Requirements

R packages: `tidyverse`, `readxl`, `Gifi`, `ggrepel`, `ggnewscale`, `ggalluvial`, `rethinking`, `tidybayes`, `patchwork`, `cmdstanr`, `posterior`, `loo`.

`rethinking` requires a working Stan toolchain; `cmdstanr` additionally requires a [CmdStan](https://mc-stan.org/users/interfaces/cmdstan) installation.

## Status

Data-analysis component of a manuscript currently in preparation.

## License

MIT — see [LICENSE](LICENSE).
