# Honest Adaptive Energy Testing for Equality of Multivariate Distributions: A Partitioned Inference Protocol

Replication code and precomputed outputs for:

> Salehi, M. (2026). *Honest Adaptive Energy Testing for Equality of Multivariate Distributions: A Partitioned Inference Protocol.*

---

## Overview

Distance-components (DISCO) tests compare $k \ge 2$ multivariate distributions using the distance exponent $\alpha \in (0, 2]$. Choosing $\alpha$ adaptively on the pooled sample breaks label exchangeability under $H_0$ and inflates Type I error under non-Gaussian tails (up to `0.119` under Cauchy nulls at nominal `0.05`).

This repository implements:
- **$F_{E,\mathrm{split}}$**: Single stratified split ($\gamma = 0.5$ by default), selecting $\hat{\alpha}$ on $\mathcal{D}_A$ and running the permutation test on $\mathcal{D}_B$. Valid in finite samples under $H_0$, consistent under stated conditions, and invariant under Euclidean isometries.
- **$F_{E,\mathrm{multi}}$**: Multi-split extension combining $B = 50$ split-specific $p$-values via Cauchy combination with truncation $\tilde{p}^{(b)} = \min\{p^{(b)},\, 1 - 1/(R+1)\}$. Across 24 null settings it keeps rejection rates within `[0.029, 0.062]`, while retaining `92.9%`–`100%` of the power of fixed Euclidean DISCO under Gaussian shifts and improving power by `25.8`–`32.7` percentage points under Cauchy shifts ($n \in \{60, 100\}$).
- **Benchmarks included**: Fixed DISCO ($\alpha \in \{2.0, 1.0, 0.5, 0.2\}$), naive full-sample tuning, exact full-sample $T_{\max}$, and the finite-sample valid median rule $p_{\mathrm{med}} = \min\{1,\, 2\,\mathrm{median}(p^{(b)})\}$.

The permutation engine precomputes pairwise distance matrices and powers $D^\alpha$ once per dataset and reuses them across permutations via matrix multiplication (verified against `energy::disco` to `< 1e-10`).

---

## Repository Structure

### Simulation Scripts
- `run_definitive_honest_energy_simulations.R` — Main factorial benchmark over $d \in \{10, 50\}$ and $n \in \{30, 60, 100\}$ ($k = 4$, 1,000 replications, $R = 499$ permutations, $B = 50$ splits). Evaluates four null models (Gaussian, $t_3$, Cauchy, log-normal) and five alternatives (Gaussian shift, $t_3$ shift, Cauchy shift, scale difference, subpopulation shift) on the full grid $\mathcal{S} = \{0.1,\dots,2.0\}$ (`54` scenarios), plus a sensitivity run at $(d,n)=(10,60)$ on the sub-Euclidean grid $\mathcal{S}_{\mathrm{sub}} = \{0.1,\dots,0.9\}$ (`9` scenarios).
- `run_figure1_split_ratio.R` — Split-ratio sensitivity analysis for $F_{E,\mathrm{split}}$ across $\gamma \in \{0.1,\dots,0.9\}$ under Gaussian ($\delta = 0.30$) and Cauchy ($\delta = 0.60$) shifts ($n = 100, d = 10, k = 4, R = 499$, 1,000 replications).

### Case Study Scripts (Table 4)
- `run_real_golub_multisplit.R` — High-dimensional Golub leukemia microarray dataset (`multtest::golub`; $k = 2, N = 38, p = 3{,}051$, $R = 999, B = 50$).
- `run_multisplit_case_study.R` — Synthetic multi-group cohort with concurrent mean and variance heterogeneity ($k = 3, N = 150, p = 100$, $R = 999, B = 50$).
- `run_real_benchmarks_multisplit.R` — Non-saturated real benchmarks with standardized features ($R = 999, B = 50$):
  - Forensic glass (`MASS::fgl`, `WinF` vs. `WinNF`; $k = 2, N = 146, p = 9$),
  - European stock index daily log-returns (`datasets::EuStockMarkets`, 1992–1994; $k = 3, N = 780, p = 4$; illustrative heavy-tailed benchmark),
  - Primary biliary cirrhosis biomarkers (`survival::pbc`, treatment arms `trt=1` vs. `2`; $k = 2, N = 276, p = 10$; and stage comparison).

### Precomputed Outputs
- `definitive_simulation_results_v3.csv` — Full-grid simulation results (`54` scenarios, Table 1 & Table 2).
- `subgrid_sensitivity_results_v3.csv` — Sub-Euclidean grid results (`9` scenarios, Table 3).
- `figure1_split_ratio_results.csv` and `figure1_split_ratio_power.png` — Split-ratio sensitivity data and plot (Figure 1).

---

## Dependencies

Requires R ($\ge 4.2.0$).

**CRAN packages:**
```r
install.packages(c("dplyr", "tidyr", "readr", "ggplot2", "scales",
                   "energy", "mvtnorm", "furrr", "future", "parallel"))
```
(`MASS`, `survival`, and `datasets` ship with standard R installations.)

**Bioconductor package (only needed for `run_real_golub_multisplit.R`):**
```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("multtest")
```

---

## Usage & Reproducibility

Set `TEST_MODE <- FALSE` in the simulation scripts to reproduce the full publication runs (switch to `TRUE` for a quick smoke test). Each script can be run independently:

```r
source("run_definitive_honest_energy_simulations.R")
source("run_figure1_split_ratio.R")
source("run_real_golub_multisplit.R")
source("run_multisplit_case_study.R")
source("run_real_benchmarks_multisplit.R")
```

All scripts use `RNGkind("L'Ecuyer-CMRG")`, `set.seed(110)`, and `furrr_options(seed = TRUE)` for deterministic parallel execution. Note that in `run_definitive_honest_energy_simulations.R`, the internal check `verify_disco_equivalence()` invokes `set.seed(1)` prior to calling `run_suite()`, so keeping the script unmodified reproduces the published CSV files identically.
