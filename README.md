# Fast distance computation of multivariate distributions via nonparanormal transport

This repository contains the code to reproduce the numerical experiments in the following paper.

> Edward Shao*, Junyoung Park*, Naresh Punjabi, Hui Jiang, and Irina Gaynanova (2026).  
> **[Fast distance computation of multivariate distributions via nonparanormal transport](https://arxiv.org/abs/2603.00322).**

The experiments use the R package [NonparaTransport](https://github.com/IrinaStatsLab/NonparaTransport) for the proposed nonparanormal transport (NPT) metric.

## Requirements

- **R** 4.2 or later.
- **Python** 3.10 or later with a compatible version of POT for the full benchmarks and comparator calculations.
- **Build tools** for installing `NonparaTransport` from source
  - **Windows** — [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version.
  - **macOS** — Xcode Command Line Tools and [GNU Fortran](https://mac.r-project.org/tools/) matching your CRAN R version.
  - **Linux** — Standard R development tools, such as `r-base-dev` on Ubuntu or Debian.

## Full installation

For the full experiments, run the following command in R from the repository root.

```r
source("setup.R")
```

The script installs CRAN packages (`reticulate`, `MASS`, `mvtnorm`, `ggplot2`, `ggrastr`, `patchwork`, `haven`, `microbenchmark`, `scales`, and `remotes`), as well as `NonparaTransport` [v1.1.2](https://github.com/IrinaStatsLab/NonparaTransport/) from Github.

It also creates a Python virtual environment in `.venv/` and installs `numpy`, `scipy`, and `POT`. POT provides implementations of Wasserstein, Sinkhorn, and sliced Wasserstein distances.

##### Versions used for the NPT benchmarks

`R` 4.5.1, `NonparaTransport` 1.1.2, `numpy` 2.1.3, and `pot` 0.9.6.post1.

##### (Optional) connecting to existing Python environment
To use an existing Python environment, set `RETICULATE_PYTHON` to its Python executable before starting R. With this setting, setup checks Python without creating `.venv/` or installing Python packages.


## Reproducing the simulation studies in R

From the repository root, source `run.R` to define `run_experiment()`.

```r
source("run.R")
```


| Experiment | R console | Terminal | Est. runtime (default / full) | Output folder |
| --- | --- | --- | --- | --- |
| Main (`d = 2, 5`) | `run_experiment("simulation")` | `Rscript run.R simulation` | ~36 min / ~15 h | `outputs/simulation_main/` |
| High-dim (`d = 20, 50`) | `run_experiment("high-dim")` | `Rscript run.R high-dim` | ~20 min / ~15 h | `outputs/high_dim/` |

- **Default vs. full run including `wass2000`:** Exact Wasserstein with 2,000 observations accounts for ~97% of total runtime, so default runs omit it (`runtime_without_wass2000.tex`) and use precomputed reference matrices in `simulation/wasserstein_reference.rds` for the main figures. Pass `wass2000 = TRUE` (or `--wass2000` in the terminal) to include it and regenerate the complete `runtime.tex`.
- **High-dimensional methods:** `high-dim` excludes `Sinkhorn1` due to numerical instability at $d \in \{20, 50\}$.
- **Checkpoints:** Runs reuse compatible checkpoints (enabling `wass2000` after a default run computes only the missing Wasserstein results) and stop without overwriting if software or settings differ. Set `OUTPUT_ROOT` to a new directory for a clean rerun.

### Supplementary simulation analyses

| Analysis | R console | Terminal | Output folder |
| --- | --- | --- | --- |
| Copula misspecification | `run_experiment("copula")` | `Rscript run.R copula` | `outputs/copula/` |
| Sliced Wasserstein variability | `run_experiment("sliced")` | `Rscript run.R sliced` | `outputs/sliced/` |
| Scaling sensitivity | `run_experiment("scaling")` | `Rscript run.R scaling` | `outputs/scaling/` |

- `copula` runs setting A (quadratic dependence, `d = 2`) and setting B (multivariate `t`, `d = 2, 5`).
  Run `Rscript run.R copula --tablefigures` to regenerate the [correlation table](outputs/copula/tables/copula_correlations.tex) and figures from saved matrices.
  The default run recomputes NPT and reuses the supplied comparator matrices. Set `OUTPUT_ROOT` to an empty directory to recompute all methods.
- `scaling` runs independently using local or supplied Wasserstein matrices; without SHHS checkpoints, it prints simulation correlations and leaves the combined table untouched.

### Regenerate tables and figures

Use `tablefigures = TRUE` in `run_experiment()` or `--tablefigures` in the terminal to regenerate tables and figures from saved results. For example:

```r
run_experiment("simulation", tablefigures = TRUE)
run_experiment("sliced", tablefigures = TRUE)
```

## SHHS real-data study

Sleep Heart Health Study (SHHS) participant data are restricted and are not distributed in this repository. Exported SHHS tables and figures are included under `outputs/real/`. See [real/README.md](real/README.md) for data access, preparation, and execution instructions.
## Repository structure

```text
setup.R           Installs R packages and sets up the Python virtual environment
run.R             Main entrypoint to run individual experiments from R or the terminal
requirements.txt  Python dependencies (numpy, scipy, POT)
R/                Shared library modules (utilities, data inputs, distances, plotting)
scripts/          Cross-study scripts (environment check, timing benchmark, table/figure export)
simulation/       Simulation scripts, precomputed Wasserstein reference, and copula inputs
real/             SHHS preparation, benchmark, and plotting scripts
outputs/          Exported tables (.tex) and figures (.pdf); scripts create checkpoint folders as needed
```


