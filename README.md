# Pharmaceutical Apparent Removal — Wastewater Treatment Plant Analysis

Statistical analysis of pharmaceutical compound removal across a wastewater treatment plant, comparing winter and summer sampling campaigns. This repository holds the R analysis pipeline for the data-analysis component of a multi-author research collaboration with CENPAT (Centro Nacional Patagónico). It's shared here to document the statistical methodology and as a portfolio piece.

**Data is not included.** The underlying dataset belongs to the collaboration and isn't mine to publish — see [Data](#data) below for what you'd need to run the script yourself.

## What the pipeline does

The script (`def_pipeline.R`) runs end to end and:

- Loads and harmonizes two sampling campaigns (winter/summer) from the raw spreadsheet, handling mismatched column types, campaign-specific detection limits, and inconsistent analyte naming
- Screens ~56 pharmaceutical compounds down to those with usable variance, with a printed audit trail of what was dropped and why
- Runs a categorical PCA (CATPCA) ordination to characterize compound co-occurrence patterns across sites and campaigns
- Fits several Bayesian models of apparent removal (via `rethinking`/`ulam` and `cmdstanr`):
  - An **ordinal regression model** of influent→effluent transition (detected / quantified categories), with hierarchical, no-pooling, and null variants compared by WAIC
  - A **quantitative log-normal model** on four tracer compounds with fully quantified concentrations
  - A **censored log-normal model** — the primary, recommended analysis — that models concentrations directly on the log scale with a left/interval-censored likelihood, avoiding the information loss of collapsing values into ordinal categories
- Runs a full diagnostic suite for every model: convergence (R-hat), posterior predictive checks, PSIS-LOO influence diagnostics, prior sensitivity, and — for the censored model — a leave-one-campaign-out robustness check and a comparison against naive LOD/2 substitution
- Writes all figures to `plots/` and all summary tables to `tables/`

## Methodology notes

A few choices in the pipeline are non-obvious and are documented inline where they occur:

- Hierarchical clustering on the ordination was evaluated and dropped — no linkage method supports more than two groups under a valid distance metric, and the surviving structure is a continuous gradient, not discrete clusters
- With only two sampling events, "campaign" is treated as a confounded contrast (season, flow, analytical batch, and detection limits all differ between the two days at once) rather than attributed to any single cause, and PERMANOVA is deliberately not used to avoid pseudoreplication
- The censored likelihood is compared directly against the common LOD/2-substitution approach on this dataset, rather than justified by citation alone
- Every model carries a hard convergence guard and is checked with a prior predictive simulation before its posterior is trusted

## Repository contents

```
def_pipeline.R   analysis pipeline, run top to bottom
README.md        this file
```

## Data

To run this script yourself, you'd need the source file at `Datos/Fármacos CENPAT- Paper 1.xlsx`, matching the sheet layout the script expects (see the data-loading section for the exact cell ranges). That file is not included here, since the dataset belongs to the CENPAT collaboration.

## Requirements

R packages: `tidyverse`, `readxl`, `Gifi`, `ggrepel`, `ggnewscale`, `ggalluvial`, `rethinking`, `tidybayes`, `patchwork`, `cmdstanr`, `posterior`, `loo`.

`rethinking` requires a working Stan toolchain; `cmdstanr` additionally requires a [CmdStan](https://mc-stan.org/users/interfaces/cmdstan) installation.

## Status

Data-analysis component of a manuscript currently in preparation.

## License

MIT — see [LICENSE](LICENSE).
