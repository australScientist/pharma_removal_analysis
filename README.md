# Pharmaceuticals and Anthropogenic Particles in a Patagonian WWTP: Analysis Pipeline

Statistical analysis of the occurrence and apparent removal of pharmaceuticals, anthropogenic particles (microplastics and other synthetic or modified fibres) and conventional water-quality parameters in a domestic activated-sludge wastewater treatment plant (Rawson, Chubut, Argentina) and in the receiving Chubut River, sampled in a winter and a summer campaign.

This repository holds the R pipeline for the data-analysis component of a multi-author collaboration with CENPAT (Centro Nacional Patagónico). It documents the statistical methodology and serves as a portfolio piece. It contains **more analyses than the published article**: the article uses a subset (the CATPCA ordination, the censored removal model and the multiple factor analysis), while the rest are the supporting diagnostics and the extended models developed along the way.

**Data is not included.** The dataset belongs to the collaboration and is not mine to publish. See [Data](#data) for what you would need to run the scripts.

## What the pipeline does

The scripts under `scripts/` run in order, or all at once with `scripts/run_all.R`.

### Pharmaceuticals

| Script | What it does |
|---|---|
| `00_setup.R` | Libraries, palette, shared paths, the convergence-check helper |
| `01_data_prep.R` | Loads and harmonises the two campaigns, handles mismatched column types and campaign-specific detection limits, normalises analyte names, filters ~56 compounds down to those with usable variance |
| `02_ordination.R` | Categorical PCA (CATPCA) of detection status, and the Dimension 2 evidence table |
| `03_ordinal_model.R` | Influent-to-effluent transition pairing (Sankey) and the ordinal regression models (hierarchical, no-pooling, null, analytical-shift and harmonised-sensitivity variants), compared by WAIC |
| `04_quantitative_model.R` | Quantitative log-normal model on four fully quantified tracer compounds |
| `05_diagnostics.R` | Diagnostics for the ordinal and quantitative models: convergence, posterior predictive checks, PSIS-LOO, outlier robustness, prior sensitivity |
| `06_final_figure.R` | Combined persistence/removal figure |
| `07_censored_model.R` | **Censored log-normal model** (the primary analysis of removal): concentrations modelled on the log scale with a left/interval-censored likelihood, plus censoring-aware posterior predictive checks, PSIS-LOO, prior sensitivity, comparison with LOD/2 substitution, and leave-one-campaign-out |

### Integrative analysis and other contaminant groups

| Script | What it does |
|---|---|
| `08_harmonise_blocks.R` | Puts physico-chemistry, trace elements, microbiology and microplastic data on the same sample identifiers as the pharmaceutical block, with QC of the microplastic summary against the particle-level records |
| `09_mfa_exploratory.R` | **Multiple factor analysis** (MFA) of seven blocks on the 8 site × campaign combinations: consensus map, partial individuals, RV coefficients between blocks, sensitivity to dropping the blocks with data-quality issues, the article's biplot and the full loadings table |
| `10_removal_other_blocks.R` | Apparent removal for solids/organic matter, nutrients, microbiology, trace elements and microplastics on the same scale as the pharmaceuticals, with censored values treated as bounds |
| `11_mp_count_model.R` | Hierarchical negative-binomial model of particle counts by shape, with filtered volume as exposure (removal of fibres and fragments) |
| `12_mp_size_models.R` | Change in particle size through the plant: truncated Student-t model on log size, with an ordinal model on size classes as a sensitivity check |
| `13_mp_point_process.R` | Size-selective removal as an inhomogeneous Poisson point process: tests whether the plant only retains particles (transmission ≤ 1) or also generates them |
| `mp_stan_helpers.R` | Shared data preparation, convergence guard and plotting helpers for scripts 11 to 13 |

Each stage after `01_data_prep.R` reads the `.rds` objects that earlier stages cached under `cache/` (not tracked in git), so re-running one stage does not require refitting every model before it. Figures go to `plots/` and tables to `tables/`.

## Methodology notes

Several choices are not obvious. Each is documented inline where it occurs:

- **No temporal replication.** Each site was sampled once per campaign, with field duplicates collected on the same occasion. Season is therefore confounded with sampling campaign (and with flow, analytical batch and detection limits, which also differed between the two days). Campaign contrasts are treated as descriptive, and PERMANOVA is deliberately not used, to avoid pseudoreplication.
- **Censored data.** The censored likelihood is compared directly with LOD/2 substitution on this dataset, rather than justified by citation alone. In the MFA, non-detects are substituted with the higher LOD of the two campaigns, so a change in analytical sensitivity does not look like a difference between campaigns.
- **Clustering.** Hierarchical clustering of the ordination was evaluated and dropped: no linkage method supports more than two groups under a valid distance metric, and the remaining structure is a continuous gradient, not discrete clusters.
- **MFA variable display.** MFA weights each block by the inverse of its first eigenvalue, so in a block with many correlated variables (21 pharmaceuticals) no single variable ranks among the top contributors overall, although the block is a main driver of Dimension 1. The biplot therefore selects arrows *within* each block by cos² on the Dim 1–2 plane, which does not depend on block weights. Only variables reported in the article are included (VSS, FSS and Fe are excluded).
- **Model checking.** Every Bayesian model carries a hard convergence guard and is checked with a prior predictive simulation before its posterior is used.

## Repository contents

```
scripts/        the pipeline (00_setup.R … 13_mp_point_process.R, helpers, run_all.R)
README.md       this file
CITATION.cff    how to cite this code
LICENSE
```

Running the scripts creates `plots/`, `tables/` and `cache/` next to `scripts/`. None of these are tracked in git (see `.gitignore`).

## Data

Place these files under `Datos/` in the repository root (none are included):

| File | Used by | Content |
|---|---|---|
| `Fármacos CENPAT- Paper 1.xlsx` | 01, 08, 09, 10 | Pharmaceutical concentrations, LOQ and LOD per campaign (cell ranges are given in `01_data_prep.R`) |
| `Metales_y_otros.tsv` | 08 | Physico-chemistry, nutrients, microbiology and trace elements, one value per site × campaign |
| `mp_summary.tsv` | 08 | Microplastic concentration per sample |
| `mp.csv` | 08 | Particle-level microplastic records (shape, colour, size) |

Then run `source("scripts/run_all.R")` from the repository root, with the working directory in UTF-8 (the data file name contains an accent).

## Requirements

R packages: `tidyverse`, `readxl`, `Gifi`, `FactoMineR`, `ggrepel`, `ggnewscale`, `ggalluvial`, `rethinking`, `tidybayes`, `patchwork`, `cmdstanr`, `posterior`, `loo`; optionally `diptest` (script 12).

`rethinking` needs a working Stan toolchain, and `cmdstanr` needs a [CmdStan](https://mc-stan.org/users/interfaces/cmdstan) installation. Scripts 11 to 13 take about 1, 10 and 40 minutes respectively.

## Status and citation

Data-analysis component of a manuscript submitted for publication. If you use this code, please cite it as described in `CITATION.cff` (archived version on Zenodo: DOI to be added).

## License

MIT. See [LICENSE](LICENSE).
