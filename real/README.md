# SHHS Real-Data Study

This directory contains the scripts for the Sleep Heart Health Study (SHHS) oxygen desaturation analysis. Participant-level SHHS data are restricted and are not distributed in this repository. Exported SHHS tables and figures are provided in `outputs/real/`.

## 1. Data access

Request access to SHHS through the [National Sleep Research Resource (NSRR)](https://sleepdata.org/datasets/shhs).

## 2. Prepare `real/distributions.rds`

Supply detected events and subject metadata in two CSV files.
Use the paths below or set `REAL_EVENTS` and `REAL_METADATA` to external files.

| File | Required columns | Notes |
| --- | --- | --- |
| `real/events.csv` | `id`, `depth`, `duration` | Oxygen desaturation event depth (%) and duration (seconds) |
| `real/subject_metadata.csv` | `id`, `odi` | Per-subject oxygen desaturation index (ODI) |

Optionally place `real/metadata.csv` (or `real/shhs1.sas7bdat`) with subject age for the age-colored MDS figure (`outputs/real/figures/mds_age.pdf`).

Run from the repository root:

```bash
Rscript real/prepare.R
```

The script retains subjects with `ODI >= 30`, applies pooled median/MAD standardization, and saves `real/distributions.rds`.
Git ignores the input filenames listed above and the prepared data. Keep other participant files outside the repository.

## 3. Run the SHHS benchmark

From the repository root, run the following commands in R.

```r
source("run.R")
run_experiment("shhs")
```

Alternatively, run `Rscript run.R shhs` in a terminal.

The command computes distance matrices, times individual pairs, and exports the SHHS table and figures under `outputs/real/`.
It requires no simulation checkpoints.


## 4. Combine the scaling results

Use the same `OUTPUT_ROOT` for both benchmarks and all scaling commands.
Complete the [simulation scaling analysis](../README.md#supplementary-simulation-analyses) and the SHHS benchmark first.

In R, call `run_experiment("shhs-scaling")` after sourcing `run.R`.
Alternatively, run `Rscript run.R shhs-scaling` in a terminal.

The command writes `outputs/scaling/tables/scaling_sweep.tex` and prints the SHHS subsampling stability summary.
