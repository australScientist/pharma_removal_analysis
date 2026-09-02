# ==============================================================================
# 00. SETUP — sourced by every other script in this pipeline
# ==============================================================================
library(tidyverse)
library(readxl)
library(Gifi)       # CATPCA
library(ggrepel)
library(ggnewscale)
library(ggalluvial)
library(rethinking) # Bayesian inference (ulam)
library(tidybayes)
library(patchwork)

set.seed(20240115)

# Campaign palette used across every figure: cold for winter, warm for summer.
pal_campaign <- c(Winter = "#0077b6", Summer = "#e76f51")
pal_cold     <- "#0077b6"
pal_warm     <- "#c1440e"

# Shared ordinal category labels (detection status).
lab3 <- c("<LOD", "<LOQ", "Quantified")

dir.create("plots",  showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)
dir.create("cache",  showWarnings = FALSE)   # intermediate .rds handoffs between scripts

path <- "Datos/Fármacos CENPAT- Paper 1.xlsx"
stopifnot(file.exists(path))

# Hard convergence guard, used after every ulam() fit in this pipeline: never
# let a non-converged fit reach a figure.
check_convergence <- function(m, name) {
  r <- max(precis(m, depth = 2)$rhat, na.rm = TRUE)
  if (r > 1.01) warning(sprintf("%s: max R-hat = %.3f — DO NOT REPORT", name, r),
                        call. = FALSE)
  else message(sprintf("%s: max R-hat = %.3f  OK", name, r))
  invisible(r)
}

