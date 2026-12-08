# whereipm

## Overview

`whereipm` is an R package and reproducible analysis compendium for constructing and analyzing spatial **Integral Projection Models (IPMs)** where the state variable is position in space along one dimension.

The model parameterizes four core vital rates:
* **Survival ($S$)**
* **Reproduction ($R$)**
* **Adult dispersal ($G$)**
* **Natal dispersal ($I$)**

It supports density-dependent vital rates and spatial gradients. Using an individual-based capture-mark-recapture (CMR) dataset collected from Trinidadian guppies, this package constructs the spatial IPM and evaluates how density dependence and parameter variation affect population spread and invasion speed.

---

## Repository Structure

```text
whereipm/
├── R/                  # Core package functions (kernels, vital rates, IPM & stochastic models, plotting)
├── data/               # dataset and scaling attributes (ipmdata.rds)
├── vignettes/          # Numbered analysis workflow (DIPM-000 through DIPM-070)
├── results/            # Summary output tables (emergent_properties.csv, table1_parameters.csv, supp_model_table.csv)
├── results_tokeep/     # Pre-computed model objects (.rds) and summaries from computationally intensive runs
├── tests/              # Unit tests (testthat)
├── DESCRIPTION         # Package metadata and R dependencies
└── NAMESPACE           # Exported package functions
```

---

## Installation & Setup

All steps below are run directly in **R** or **RStudio** with your working directory set to the root folder of this extracted archive.

### 1. Install Required R Packages
```r
install.packages(c(
  "car", "devtools", "distr", "furrr", "glmmTMB", "gridExtra",
  "lme4", "plotly", "plyr", "r2rtf", "RColorBrewer",
  "rmarkdown", "rtf", "sjPlot", "sticky", "tidyverse", "wesanderson"
))
```

### 2. Install `whereipm` Locally
Generate the package documentation and install `whereipm` from the local source directory:
```r
devtools::document()
devtools::install()
```

### 3. Verify the Installation
Load the package and run the unit tests to confirm everything is set up correctly:
```r
library(whereipm)
devtools::test()
```

---

## How to Run the Package

### Using `whereipm` Interactively in R
Once installed, load the package and its dataset to access the modeling functions directly:

```r
library(whereipm)
data(ipmdata)

# Inspect available functions and documentation
help(package = "whereipm")
```

The typical programmatic workflow uses the following core functions in `R/`:
1. **Define vital rates & kernel parameters:** `sx.R` (survival), `rx.R` (reproduction), `gx_intgr.R` / `gx_ln.R` / `gx_rw.R` (dispersal), and `create.kernel.params.R`.
2. **Build the IPM kernel:** `build.kernel.R`.
3. **Initialize and run the model:** `makeInitPop.R`, `runIPM.R` (deterministic spatial IPM), or `stochasticModel.R` (stochastic simulations).
4. **Run perturbation analyses:** `perturb.R`.
5. **Compute spread metrics & plot outputs:** `calculate_front_int.R`, `calculate_nb_density.R`, `calculate_q_spread.R`, `plot_IPM_outputs.R`, `draw.pop.distr.R`, and `draw.pop.dyn.R`.

For worked examples of how these functions are called and parameterized, see `vignettes/DIPM-000_Intro.Rmd` and `vignettes/DIPM-010_Theoretical_IPM.Rmd`.

---

## Reproducing the Analyses

The full analysis pipeline is organized sequentially in `vignettes/`. You can open any `.Rmd` file in RStudio and click **Knit**, or render them from the R console:

```r
# Example: render the introductory vignette
rmarkdown::render("vignettes/DIPM-000_Intro.Rmd")

# Example: generate the supplementary tables
source("vignettes/DIPM-068_Supplement_tables.R")
```

### Recommended Order of Execution

1. **Data Preparation:**
   * `data-raw/prep-ipmdata.Rmd` — Processes `GuppyData_LL.csv`, `Pedigree.csv`, and `reach_key.txt` into `data/ipmdata.rda`.
2. **Introduction & Theoretical Model:**
   * `DIPM-000_Intro.Rmd` — Overview and introduction to the modeling framework.
   * `DIPM-010_Theoretical_IPM.Rmd` — Theoretical spatial IPM formulation.
   * `DIPM-015_Model_diagnostics.Rmd` & `DIPM-018_Correcting_recruitment.Rmd` — Model diagnostics and recruitment correction.
3. **Vital Rate Modeling:**
   * `DIPM-020_Vital_rate_models.Rmd` — Core vital rate models.
   * `DIPM-021_Significant_terms.Rmd` & `DIPM-022_Pooled_density.Rmd` — Term selection and density pooling.
   * `DIPM-025_Model_diagnostics_data.Rmd` — Diagnostics on empirical data.
4. **IPM Construction:**
   * `DIPM-030_IPM_Phases.Rmd` — Phase-specific IPMs.
5. **Perturbation & Sensitivity Analyses:**
   * `DIPM-059_Perturbation_analyses_phases.Rmd` — Phase-specific perturbation analyses.
   * `DIPM-061_Perturbation_analyses_long_run.Rmd` — Long-run perturbation analyses.
   * `DIPM-065_Perturbation_LTRE.Rmd` — Life Table Response Experiment (LTRE).
   * `DIPM-066_Threshold_check.Rmd` & `DIPM-067_Mesh_check.Rmd` — Threshold and mesh-size sensitivity checks.
6. **Tables & Figures:**
   * `DIPM-068_Supplement_tables.R` — Generates supplementary tables.
   * `DIPM-070_Figures.Rmd` — Generates manuscript figures.

### Pre-Computed Results
Because full IPM runs and perturbation analyses are computationally intensive, pre-computed model objects (`.rds`) are archived in `results_tokeep/`, and summary output tables (`table1_parameters.csv`, `emergent_properties.csv`, `supp_model_table.csv`) are provided in `results/`.

---

## Uses

This archive is provided in anonymized form for peer review.