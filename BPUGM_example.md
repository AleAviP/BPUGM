
- [Getting started with BPUGM](#getting-started-with-bpugm)
  - [1. Installation and requirements](#1-installation-and-requirements)
  - [2. Simulation design](#2-simulation-design)
  - [3. Inspecting the underlying
    graphs](#3-inspecting-the-underlying-graphs)
  - [4. Fitting BPUGM](#4-fitting-bpugm)
  - [5. Checking convergence](#5-checking-convergence)
  - [6. Evaluating graph recovery](#6-evaluating-graph-recovery)
  - [7. Inspecting the estimated graph
    structure](#7-inspecting-the-estimated-graph-structure)
  - [8. Comparison with alternative
    methods](#8-comparison-with-alternative-methods)
  - [9. Reproducing the complete simulation
    study](#9-reproducing-the-complete-simulation-study)

# Getting started with BPUGM

This vignette illustrates the estimation of Bayesian Profile Undirected
Graphical Models (BPUGM) using a simulated dataset.

BPUGM jointly estimates the conditional dependence structure and mean
response levels across different profiles of an external categorical
variable.

The example follows Scenario 1 of the simulation study presented in the
accompanying manuscript, *Profile Graphical Models*.

## 1. Installation and requirements

The implementation requires R and a C++ compiler compatible with Rcpp.

Install the following packages if necessary:

``` r
install.packages(c(
  "Rcpp", "RcppArmadillo", "MASS", "plyr",
  "JGL", "igraph", "glasso", "psych"
))
```

Load the simulation functions.

``` r
source("simulate.R")
```

## 2. Simulation design

We consider four profiles with different underlying conditional
dependence structures.

| Parameter  | Description                  | Value |
|------------|------------------------------|-------|
| p          | Number of response variables | 20    |
| q          | Number of profiles           | 4     |
| n          | Observations per profile     | 50    |
| s          | Sparsity parameter           | 0.010 |
| Scenario   | Distinct graph structures    | 1     |
| Replicates | Illustrative example         | 1     |

Within each profile, observations are generated from a multivariate
Gaussian distribution with a profile-specific mean vector and covariance
matrix.

The conditional dependence structure is determined by the nonzero
off-diagonal entries of the corresponding precision matrix.

``` r
designs <- make_designs()

setting <- "s1_p20_d0p010"

design <- designs$designs[[setting]]
```

Inspect the selected simulation setting.

``` r
subset(designs$plan, Setting == setting)
```

    ##         Setting Scenario  P Q  N DensityLabel GraphSeed
    ## 1 s1_p20_d0p010        1 20 4 50        0.010       129
    ##   Target Edges
    ## 1   1234     8

## 3. Inspecting the underlying graphs

The simulation design contains the mean vectors, covariance matrices,
precision matrices and true edge sets for each profile.

``` r
names(design)
```

    ## [1] "Sigma.s"              "m"                   
    ## [3] "Omega.s"              "edge_support"        
    ## [5] "realized_edge_counts" "realized_density"    
    ## [7] "canonical.effects"

The number of edges in each profile is obtained as follows.

``` r
data.frame(
  Profile = 0:3,
  Edges = design$realized_edge_counts
)
```

    ##   Profile Edges
    ## 1       0     3
    ## 2       1     1
    ## 3       2     2
    ## 4       3     2

For this particular example, the four graphs contain 3, 1, 2 and 2
edges, respectively.

We can also visualize the underlying conditional dependence structures.

``` r
library(igraph)

graphs <- lapply(
  design$edge_support,
  function(A) {
    graph_from_adjacency_matrix(
      A * 1,
      mode = "undirected",
      diag = FALSE
    )
  }
)
```

Use the same vertex positions across profiles to facilitate comparison.

``` r
positions <- layout_in_circle(graphs[[1]])

old_par <- par(mfrow = c(2, 2), mar = c(1, 1, 3, 1))

for (g in seq_along(graphs)) {
  
  plot(
    graphs[[g]],
    layout = positions,
    vertex.size = 13,
    vertex.color = "#DCEAF5",
    vertex.frame.color = "#0072B2",
    vertex.label.color = "black",
    vertex.label.cex = 0.8,
    edge.color = "#0072B2",
    edge.width = 2,
    main = paste("Profile", g - 1)
  )
}
```

![](BPUGM_example_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

``` r
par(old_par)
```

## 4. Fitting BPUGM

We fit BPUGM using the initialization, hyperparameter selection
procedure and convergence criteria described in the manuscript.

For reproducibility, we use the simulation driver supplied with the
repository. This also fits the four competing methods used in the
simulation study.

Setting `pilot = TRUE` restricts the analysis to the first replicate.

``` r
out <- run_setting(
  setting = setting,
  pilot = TRUE
)
```

    ## PASS: tied-minimum indexing, preservation of valid selections, selective reuse and resume

    ## Compiling the unchanged repaired BPUGM...

    ## PASS: original ZIP covariance, score, selected tuple and ties; numerical rejection retained.

    ## PASS: GemBag, FGL and GGL tuning agree with the uploaded ZIP definitions on analytic fixtures

    ## PASS: full native shared-edge fits for 2, 3 and 4 profiles

    ## PASS: repaired native fits and original tuning checks

    ## Worker s1_p20_d0p010 s1_p20_d0p010 assigned 1 to 1

    ## Requested run finished. Inspect fit_status.csv; failed fits are retained, not silently retried.

The implementation automatically saves the results and checks the
numerical stability of the fitted models.

## 5. Checking convergence

The fitting status and elapsed time are available in `fit_status.csv`.

``` r
status <- read.csv(
  file.path(out, "fit_status.csv")
)

bpugm_status <- subset(
  status,
  Method == "BPUGM" & Replicate == 1
)

print(
  bpugm_status[, c(
    "Method", "Status", "Seconds"
  )],
  row.names = FALSE
)
```

    ##  Method   Status Seconds
    ##   BPUGM accepted   1.099

``` r
stopifnot(
  nrow(bpugm_status) == 1L,
  bpugm_status$Status == "accepted"
)
```

## 6. Evaluating graph recovery

Since the underlying graphs are known in this example, we can evaluate
the ability of BPUGM to recover their conditional dependence structures.

We consider sensitivity, specificity, balanced accuracy, ROC AUC and
average precision (AP).

``` r
metrics <- read.csv(
  file.path(out, "replicate_metrics.csv")
)

bpugm <- subset(
  metrics,
  Method == "BPUGM" &
    Replicate == 1 &
    Primary == TRUE
)
```

Performance for each profile and for the pooled graphs:

``` r
print(
  bpugm[, c(
    "Profile",
    "Sensitivity",
    "Specificity",
    "BalancedAccuracy",
    "ROC_AUC",
    "AveragePrecision"
  )],
  digits = 4,
  row.names = FALSE
)
```

    ##  Profile Sensitivity Specificity BalancedAccuracy
    ##        1      0.3333      0.9037           0.6185
    ##        2      0.0000      0.8783           0.4392
    ##        3      1.0000      0.8777           0.9388
    ##        4      0.5000      0.8777           0.6888
    ##   pooled      0.5000      0.8843           0.6922
    ##  ROC_AUC AveragePrecision
    ##   0.9394          0.44074
    ##   0.8148          0.02778
    ##   0.9947          0.58333
    ##   0.9043          0.52632
    ##   0.9284          0.27801

Balanced accuracy is defined as the arithmetic mean of sensitivity and
specificity. It assigns equal importance to the recovery of present and
absent edges.

This measure is particularly useful in sparse graphs, where absent edges
substantially outnumber present edges.

## 7. Inspecting the estimated graph structure

The number of selected edges can be obtained from the true-positive and
false-positive counts.

``` r
edge_summary <- data.frame(
  Profile = bpugm$Profile,
  TrueEdges = bpugm$TP + bpugm$FN,
  EstimatedEdges = bpugm$TP + bpugm$FP,
  TruePositives = bpugm$TP,
  FalsePositives = bpugm$FP,
  FalseNegatives = bpugm$FN
)

print(edge_summary, row.names = FALSE)
```

    ##  Profile TrueEdges EstimatedEdges TruePositives
    ##        1         3             19             1
    ##        2         1             23             0
    ##        3         2             25             2
    ##        4         2             24             1
    ##   pooled         8             91             4
    ##  FalsePositives FalseNegatives
    ##              18              2
    ##              23              1
    ##              23              0
    ##              23              1
    ##              87              4

The fitted model and additional numerical diagnostics are stored in the
corresponding RDS file.

``` r
bpugm_result <- readRDS(
  file.path(out, "rep-001-BPUGM.rds")
)

names(bpugm_result)
```

    ## [1] "Setting"   "Replicate" "Method"    "DataMD5"  
    ## [5] "result"    "status"    "metrics"

## 8. Comparison with alternative methods

The simulation study also considers GemBag, fused graphical lasso (FGL),
group graphical lasso (GGL), and graphical lasso fitted independently
within each profile (GLASSO).

``` r
comparison <- subset(
  metrics,
  Replicate == 1 &
    Primary == TRUE &
    Profile == "pooled"
)

comparison <- merge(
  comparison,
  subset(
    status,
    Replicate == 1,
    select = c(Method, Seconds)
  ),
  by = "Method"
)

print(
  comparison[, c(
    "Method",
    "BalancedAccuracy",
    "ROC_AUC",
    "AveragePrecision",
    "Seconds"
  )],
  digits = 4,
  row.names = FALSE
)
```

    ##  Method BalancedAccuracy ROC_AUC AveragePrecision
    ##   BPUGM           0.6922  0.9284           0.2780
    ##     FGL           0.6868  0.6868           0.2878
    ##  GemBag           0.5618  0.9558           0.2662
    ##     GGL           0.6217  0.6222           0.1954
    ##  GLASSO           0.5605  0.5608           0.1342
    ##  Seconds
    ##    1.099
    ##   29.596
    ##    0.091
    ##    2.791
    ##    0.010

These results are illustrative and correspond to a single simulated
dataset. The manuscript reports averages over 100 independent
replicates.

## 9. Reproducing the complete simulation study

To run all 100 replicates for this setting, use:

``` r
run_setting(
  setting = "s1_p20_d0p010",
  pilot = FALSE
)
```

Alternatively, the figures and tables reported in the manuscript can be
reproduced directly from the archived simulation results:

``` r
source("report.R")
paper <- make_report()
```
