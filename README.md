# Real-time Item Parameter Drift (IPD) Monitoring in CD-CAT — Code Supplement

## Overview

This supplement implements a real-time framework for detecting **item parameter
drift (IPD)** in cognitive-diagnostic computerized adaptive testing (CD-CAT)
under the DINA model. As examinees are administered an adaptive test
(attribute-targeted first items, **PWKL** item selection, and **MPI** exposure
control), item parameters are re-calibrated in sequential batches by conditional
maximum likelihood with a **Laplace `(x+1)/(n+2)` correction**. Standardized
residuals of the slipping (`s`) and guessing (`g`) parameters are then fed to a
bank of control charts that flag drifting items online: an **EWLS** drift
estimate and an **EWMA** drift estimate (each ridge-regularized, with a
`1e-4` ridge term), combined with **CUSUM** statistics, plus **fixed-k CUSUM**
charts (`k = 1` and `k = 2.5`). Each drift estimator drives both **univariate**
charts (separate `s` and `g` channels) and a **multivariate** chart (joint
`s`,`g` monitoring). A **likelihood-ratio test (LRT, df = 2)** serves as a
benchmark. Alarm thresholds are calibrated by **Monte Carlo** simulation so that
the family-wise error rate is controlled at `alpha_FWER = .05`.

## Files

| File | What it does |
|------|--------------|
| `control_limits.R` | Runs the pipeline fully **in-control** (no drift) and calibrates the **12 control limits** (`h`) as the 95th percentile of per-replication maxima of the 12 monitoring statistics. Run this first. |
| `simulation.R` | Runs the full **out-of-control** simulation: generates data, injects drift, administers the CD-CAT, monitors every item, and reports **Type I error (FWER)**, **detection power**, and **average detection delay (ADD)**, plus the LRT benchmark. |

Both scripts are **fully self-contained**: all examinee profiles, the Q-matrix,
the item bank, and (for `simulation.R`) the drifted item bank are generated in
memory. No external data files are read, and no `setwd()` or absolute paths are
used.

## Dependencies

CRAN packages only:

```r
install.packages(c("MASS", "gtools", "Hotelling", "tidyr", "dplyr", "reshape2"))
```

All model-specific functions (`ETA`, `P_DINA`, `LCprob`, `PWKLest`,
`EAP_estimation`, `LRT`, etc.) are defined locally inside each script, so no
non-CRAN package is required.

## How to run

1. **Calibrate the control limits.** Open `control_limits.R`, set the
   `PARAMETERS` block to your target configuration, and run it. It prints the 12
   `h` values.
2. **Paste the `h` values** into the control-limit block near the top of
   `simulation.R` (the defaults already correspond to `K = 4, lambda = 0.5,
   n_batches = 150`).
3. **Run the simulation.** Open `simulation.R`, choose `IPD_size` and
   `drift_pattern`, and run it. It prints the FWER, power, ADD, and LRT
   summaries and writes them to `./output/`.

From a shell you can also run:

```sh
Rscript control_limits.R
Rscript simulation.R
```

### Expected outputs

- `control_limits.R` prints the 12 named control limits to the console.
- `simulation.R` prints four summary tables (FWER, power, ADD, LRT) and writes
  `FWER_summary.csv`, `Power_summary.csv`, `ADD_summary.csv`, and
  `LRT_summary.csv` to a `./output/` directory (created automatically). The
  large per-step recordings used during development are intentionally **not**
  written.

### Runtime

The full default configuration (`N = 8000`, `M = 120`, `sim_number = 100`) is
computationally heavy — expect on the order of several hours to about a day per
configuration on a typical workstation, since the CD-CAT inner loop is written
in interpreted R. Each script therefore includes a commented **SMOKE-TEST
preset** near the top (small `N`, `M`, and `sim_number = 2`) that exercises every
code path — including batch re-calibration and drift detection — in a few
minutes. Uncomment it to verify the scripts run before launching a full study.

## Parameter reference

Set these in the `PARAMETERS` block at the top of each script.

| Parameter | Meaning |
|-----------|---------|
| `K` | Number of attributes. |
| `N` | Number of examinees per replication. |
| `M` | Number of items in the bank. |
| `D` | Number of drifted items (`D/3` each get s-drift, g-drift, sg-drift). `simulation.R` only. |
| `L` | Test length (items administered per examinee). |
| `lambda` | Decay parameter for the EWLS/EWMA weights `(1 - lambda)^t`. |
| `sim_number` | Number of Monte Carlo replications. |
| `n_re` | Minimum exposures on an item before its first re-calibration. |
| `n_batches` | Re-calibrate an item every `n_batches` exposures after `n_re`. |
| `n_ts` | Evaluate the charts every `n_ts` points in the monitoring series. |
| `IPD_size` | Drift magnitude: `"small"` = .05, `"medium"` = .10, `"large"` = .15. `simulation.R` only. |
| `drift_pattern` | `"abrupt"` (step change), `"gradual"` (linear ramp to full drift), or `"decelerating"` (fast onset then saturation). `simulation.R` only. |
| `drift_start` | Examinee index after which drift is present (paper uses 1000). `simulation.R` only. |
| `alpha_fwer` | Target family-wise error rate for the control limits. `control_limits.R` only. |

**Reconfiguring.** To change the drift scenario, edit `IPD_size` and
`drift_pattern` in `simulation.R`. If you change any parameter that affects the
in-control distribution of the statistics — `K`, `lambda`, `n_batches`, `N`,
`M`, or `L` — you must **re-run `control_limits.R`** and update the `h` values in
`simulation.R`, because the control limits are calibrated for a specific
configuration.

**On the number of attributes `K`.** The scripts are written generally: the
examinee generator (mastery level `~ Binomial(K, 0.5)`, equal probability within
a level), the Q-matrix generator (items spanning 1..(K-1) measured attributes),
and all indexing use the `(K+3)`-column-per-replication item-bank layout
`[id, s, g, q_1..q_K]`. Changing `K` in the `PARAMETERS` block regenerates the
data accordingly; remember to recalibrate the control limits afterward.

## Data note

The simulation study is **fully self-contained** and requires no external data.
The empirical illustration reported in the paper (a Force Concept Inventory
analysis) is **not** included here because that data is governed by the terms of
the online assessment platform from which it was obtained and cannot be
redistributed.

## License

*(placeholder — to be completed upon publication)*

## Citation

*(placeholder — to be completed upon publication)*
