# Mediation with a repeatedly measured mediator and a survival outcome: additive hazards versus joint modeling

Code for the simulation study and the liver cirrhosis example in:

> Kramer L, Twisk J, Bos LDJ, Heymans MW. *Causal time-to-event analysis with a longitudinal mediator measured only early in follow-up: additive hazards versus joint modeling. [in prep]* 

The paper compares two causal mediation approaches for a repeatedly measured mediator and a time-to-event outcome:

- **Additive hazards dynamic path analysis** (Aalen et al., 2020), fitted with [`dpasurv`](https://cran.r-project.org/package=dpasurv). Effects are on the cumulative-hazard scale.
- **Joint model with g-computation** (Zheng and Liu, 2022), fitted with [`JMbayes2`](https://cran.r-project.org/package=JMbayes2). Mediation effects are computed with `jm_mediate()` function. Effects are cumulative risk differences.

## Repository structure

```
R/
  jm_mediate.R           function to compute mediation effects from joint model object

  dgm.R                  data-generating mechanisms: parameters, trajectory shapes,
                         hazards, calibration, true effects, data generation and
                         the observation process (defines functions only)
  simulation.R           the simulation study: estimators, one replication,
                         performance measures, negative control, smoke test, full run
  applied_functions.R    helpers for the applied examples: colour palettes, tidying
                         dpasurv output, joint-model path components, composite figures
analysis/
  cirrhosis_analysis.R   applied example: prednisone vs placebo in liver cirrhosis
output/                  created by the scripts (not tracked)
```

All scripts are run from the repository root.

## Requirements

- R with the packages `MASS`, `survival`, `splines`, `nlme`, `JMbayes2`, `dpasurv`, `dplyr`, `purrr`, `tidyr`, `readr`, `ggplot2`, `ggh4x`, `patchwork` (≥ 1.3.0), `survminer`, and, for the parallel full run, `future`, `furrr` and `progressr`.

The exact package versions used are written to `sessionInfo` files in `output/` when the scripts are run.

## Reproducing the results

### Simulation study

```sh
Rscript R/simulation.R
```

Switches at the top of `R/simulation.R`:

| Switch | Default | What it does |
|---|---|---|
| `RUN_NEG_CONTROL` | `TRUE` | Checks that dpasurv recovers the analytic additive-hazards truth (n = 4000, full window). Takes minutes. |
| `RUN_SMOKE` | `TRUE` | Runs 2 replications end to end. Takes a few minutes. |
| `RUN_FULL` | `FALSE` | Runs the full study: 3 shapes × 2 windows × 500 replications, n = 400, in parallel. Takes a few hours. |

The calibration of the data-generating mechanisms is cached in `output/simulation/dgm_calibration.rds`. Delete that file, or change any setting, to recalibrate.

The full run writes the following to `output/simulation/`:
- `simulation_raw.csv`: one row per replication, method and effect.
- `simulation_summary.csv`: bias, relative bias, Monte Carlo SE, empirical SE, RMSE, coverage and number of converged fits.
- `simulation_results.rds`: everything, including the calibration and `sessionInfo()`.

It also prints two checks:
- A Kaplan–Meier check of the total effect for both data-generating mechanisms. Relative bias should be within about 2 Monte Carlo SEs of zero.
- The number of distinct simulated datasets per cell, which should equal the number of replications.

### Liver cirrhosis example

```sh
Rscript analysis/cirrhosis_analysis.R
```

The data are the `prothro` and `prothros` datasets in JMbayes2. Fitted models are cached in `output/cirrhosis/`; set `REFIT <- TRUE` to refit. The script writes:
- the estimated effects and path components (CSV);
- effects at years 3, 6, 9 and 12;
- the descriptive plots and both composite figure layouts (PDF).

### ARMA example

The ARMA trial data are not included and cannot be redistributed here. [Request possible via NHLBI BioLINCC.]

## Implementation notes

- **Estimands.** Both methods use a sequential decomposition, so direct + indirect = total:
  - Direct = F(A_D = 1, A_M = 0) − F(0, 0)
  - Indirect = F(1, 1) − F(A_D = 1, A_M = 0)

  Each method is evaluated on its native scale. In the simulation, each method is fitted to data generated under its own outcome mechanism.
- **Calibration.** Both data-generating mechanisms are calibrated on the cumulative risk-difference scale at day 28: a total effect of 0.15, of which the mediator pathway accounts for 60%.
- **Random-number streams.** All data of a simulation replication are generated before any model is fitted. `fit_ah()` and `jm_mediate()` call `set.seed()` internally, so generating data after a fit would reset the stream. The joint model is fitted before the additive hazards model.
- **Counting-process data in the cirrhosis example.** In `prothro`, `death` is the patient-level indicator repeated on every row. The interval-level `event` column must be used for dpasurv, and the script checks this.

