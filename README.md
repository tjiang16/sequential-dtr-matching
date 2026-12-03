# Sequential DTR Matching

R functions for a common matched design, stratification, regime-mean estimation, analytic variances, and covariate-balance diagnostics. The current augmented workflow fits working models on all unmatched individuals and evaluates them on the matched sample.

This is a **source library**, not an installed R package. It contains synthetic examples and method tests; individual-level application data and full simulation result archives are not included. The release candidate is identified in `VERSION`.

## Quick start

Run these commands from the repository root. The first example needs only R and does not call an optimizer:

```sh
Rscript --vanilla examples/external_augmented.R
```

To use the functions in an R session:

```r
source("load.R")
api <- new.env(parent = globalenv())
load_sequential_design(".", api)

source("examples/external_augmented.R")
example <- external_augmented_example()
example$comparison
```

The example fits one shared second-stage OLS regression and one first-stage continuation regression per regime, using separate training and evaluation samples. It returns the inputs, predictions, and Hájek/augmented analytic results for inspection.

## Design, estimation, and diagnostics

| Task | Entry point |
|---|---|
| Sequential matching | `match_longitudinal()` |
| Common stratification | `stratify_longitudinal()` |
| Matching once, then stratifying for one or more choices of S | `run_longitudinal_design()` |
| Hájek point estimates and analytic intervals | `estimate_hajek_longitudinal()` |
| Augmented point estimates from supplied predictions | `estimate_augmented_longitudinal()` |
| Augmented estimates and Section 4.4 analytic intervals | `estimate_augmented_variance_longitudinal()` |
| All-unmatched two-stage OLS and prediction | `fit_external_outcomes_two_stage()`, `predict_external_outcomes_two_stage()` |
| Independently resampled training/evaluation bootstrap | `bootstrap_external_two_stage()` |
| Analysis attached to a saved design | `analyze_longitudinal_design()` |
| SMD, support, and design diagnostics | `diagnose_saved_longitudinal_design()` |

See [API and input conventions](docs/API.md), [working models and inference](docs/METHODS.md), and [dependencies](docs/DEPENDENCIES.md).

The two-stage workflow example first constructs and checks the inputs without optimization. Actual matching and stratification require Matrix, the Gurobi R interface, and a separately configured license:

```sh
Rscript --vanilla examples/two_stage_workflow.R
Rscript --vanilla examples/two_stage_workflow.R --solve
Rscript --vanilla examples/two_stage_workflow.R --solve --bootstrap
```

The last command explicitly requests a small bootstrap demonstration. These synthetic examples are not the paper's simulation results. A solver returning a feasible design within a time limit does not certify global optimality; inspect its saved status and diagnostics.

## Statistical scope

Matching, stratification, supplied-prediction point estimation, and analytic variance interfaces support multiple binary decision stages. The new external OLS fitter and refitted two-sample bootstrap support **exactly two active decisions for every individual**. They use a complete user-supplied predecision basis, no follower filtering, no ridge, and no cross-fitting. Only the current action is replaced when forming each regime's predictions.

Analytic intervals use the fixed-working-function reference-design variance. They do not add uncertainty from estimating working models or constructing the design. Bootstrap resamples both fixed training/evaluation pools and refits the working models; it does not redo matching or stratification. These intervals do not automatically account for the difference between the matched-sample and population regime means.

## Checks

```r
install.packages("Matrix")
```

```sh
Rscript --vanilla scripts/check.R
```

The default checks use synthetic data and controlled solver fixtures, need no Gurobi license, and submit no jobs. Their scope and optional optimizer checks are described in [tests/README.md](tests/README.md).

## Citation and release status

This is a release candidate. The author list in [CITATION.cff](CITATION.cff) follows the accompanying paper. The repository name is `sequential-dtr-matching`. The code is licensed under the [MIT License](LICENSE). The GitHub URL will be added after the repository is created; no DOI is claimed here. For a paper citation, use a tagged release and its completed citation metadata. If that release is archived with a DOI, record the actual assigned DOI rather than an anticipated identifier.

Gurobi is a separate dependency: each user installs it and configures their own valid license. This repository supplies no Gurobi license or binaries. Please cite the software and accompanying paper when using this work; this citation request is separate from the MIT license conditions.

See [release steps](docs/RELEASE.md) for the distinction between the R source license, each user's Gurobi license, the GitHub release and an optional archived DOI.
