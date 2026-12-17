# Profile Graphical Models

R code with the EM algorithm implementation for the paper 
Avalos-Pacheco A., Lupparelli M., Stingo F. C. (2026+)
Profile Graphical Models
arXiv:2603.28423

For a step-by-step illustration of BPUGM, including
simulation design, model estimation, graph recovery
and comparison with competing methods, see our
[Getting started with BPUGM vignette](BPUGM_example.md).

The corresponding
[R script](BPUGM_example.R)
is also available.

# Paper simulation replication
## Recreate the simulation figures and Supplementary Tables 2–5

Start R in the repository root. No compiler or model fitting is needed for this step.

```r
setwd("revision")
install.packages(c("ggplot2", "xtable")) # once
source("report.R")
paper <- make_report()
paper$directory
paper$tables$scenario_1_performance
```

The function checks the 18,000 pooled rows in [pooled_metrics.csv](revision/data/pooled_metrics.csv) and compares 1,260 means and Monte Carlo standard errors with the rounded entries in [table_check.csv](revision/data/table_check.csv). It writes six violin plots (balanced accuracy and ROC AUC, PDF and PNG), four tables (CSV and LaTeX), unrounded summaries and xtable objects under paper_outputs/. The LaTeX tables use graphicx, booktabs and xcolor with the table option.

Each row represents one method and replicate, pooling four profiles before computing the metrics. AP is average precision with tied scores grouped. Times are elapsed seconds including tuning and fitting. MCSE is the sample standard deviation over 100 replicates divided by 10. The Version column identifies retained designs (Original) and replacement designs (Option B), not two versions of the estimator.

## Refit from simulated data

Run the following from **inside revision/**. Use a recent R installation (the study used R 4.5.1) with a C++ toolchain for Rcpp. The source checks rely on unchanged file contents.

```r
install.packages(c("Rcpp", "RcppArmadillo", "MASS", "plyr", "JGL",
                   "igraph", "glasso", "psych")) # once
source("simulate.R")
designs <- make_designs()  # checks all 36 graph patterns and pooled edge counts
print(designs$plan)
out <- run_setting()       # first replicate only, Scenario 1, p = 20, s = 0.010
status <- read.csv(file.path(out, "fit_status.csv"))
print(status[, c("Method", "Status", "Seconds")])
stopifnot(nrow(status) == 5L, all(status$Status == "accepted"))
```

For one full setting use `run_setting("s1_p20_d0p010", pilot = FALSE)`. The full benchmark below can take weeks on one machine. It uses BPUGM, GemBag, FGL, GGL and independent graphical lasso. Each setting has its own output directory, so different settings can be assigned to different sessions. Never run two copies of the same setting concurrently.

```r
for (id in designs$plan$Setting) run_setting(id, pilot = FALSE)
source("report.R")
refit <- make_report(refit = TRUE)
```

Rerunning a setting reuses recorded fits under the same configuration. Inspect results/SETTING/fit_status.csv for failures; these are retained and not silently retried. The refit report requires all 18,000 fits to be accepted. Timing depends on hardware and concurrent workloads. Numeric results may depend on R, package versions and linear algebra libraries.

[settings.csv](revision/settings.csv) gives graph seeds, density parameters and the design checks. Equal digits in Target indicate identical precision edge sets. Edges is the total across profiles. For s1_p50_d0p001 the generator permutes coordinates in two profiles as described in Supplementary Section C.3. Data seeds are the replicate numbers 1–100. Method seeds are 100000 + 100 times the replicate number + offsets 1, 2, 3, 4 and 6 in the method order above. Each profile has 50 observations.

## Supplementary Section B.3 — scalability

From revision/ in a separate idle R session with the fitting dependencies installed:

```r
source("scaling.R")
timings <- run_scaling()
print(timings)
```

This experiment uses fixed tuning parameters and Scenario 4 designs for p = 20 and 100. It measures EM time in milliseconds over 100 datasets per cell, separately from the benchmark timings above. This repository update covers the simulation study only.
