# sequentialDTRmatching

R tools for evaluating dynamic treatment regimes with binary actions. Construct a common matched sample and strata, check balance and support, and estimate regime means with analytic or bootstrap uncertainty.

## Install

Use R 4.1 or later with Matrix. From the unpacked source directory, run

```sh
R CMD INSTALL .
```

To install the default branch from GitHub, run the following in R. Private repositories require an authorized GitHub account and credentials.

```r
# install.packages("remotes")
remotes::install_github("tjiang16/sequential-dtr-matching")
```

Solving new matching or stratification problems requires the separately installed Gurobi R interface and your own valid license. You can inspect models, analyze a fixed design and run the example below without Gurobi.

## Try a fixed design

```r
library(sequentialDTRmatching)
source(system.file("examples", "external_augmented.R",
                   package = "sequentialDTRmatching", mustWork = TRUE))
external_augmented_example()$comparison
```

This prints Hájek and augmented estimates and analytic variances for synthetic data.

## Workflow

| Task | Main functions |
| --- | --- |
| Prepare histories, actions and rules | `prepare_longitudinal_design()` |
| Match and stratify | `run_longitudinal_design()`, or `match_longitudinal()` and `stratify_longitudinal()` |
| Check standardized mean differences and support | `diagnose_saved_longitudinal_design()`, `compare_longitudinal_strata()` |
| Analyze a saved design | `analyze_longitudinal_design()` with `method = "hajek"`, `"augmented"` or `"bootstrap"` |

## Estimation on a saved design

For two active decisions, supply the predecision basis matrices for the full cohort in original row order. Include any desired interactions in the bases. The package adds the action main effects.

1. Fit one second-stage OLS regression to all unmatched individuals.
2. Substitute each regime's second action to obtain its continuation outcome. Fit a first-stage OLS regression for that outcome on the same unmatched individuals.
3. Predict on matched individuals and compute the augmented estimates and analytic variances.

Analytic inference treats the design and working functions as fixed. For other stage counts or early stopping, supply independent working predictions and matched row IDs for analytic augmentation.

Given a saved design `fit`, full-cohort outcomes `Y`, and bases `bases`, select a saved partition (here `S = 2`).

```r
analyze_longitudinal_design(fit, Y, S = 2, method = "hajek")
analyze_longitudinal_design(fit, Y, S = 2, method = "augmented",
                            history_bases = bases)

aug <- analyze_longitudinal_design(fit, Y, S = 2, method = "bootstrap",
    history_bases = bases, control = list(B = 1000, seed = 1))
haj <- analyze_longitudinal_design(fit, Y, S = 2, method = "bootstrap",
    control = list(estimator = "hajek", B = 1000, seed = 1))
stopifnot(aug$complete, haj$complete)
aug$summary
haj$summary
```

Both bootstraps hold the design fixed and resample matched individuals within strata and observed treatment paths. The augmented bootstrap also resamples unmatched individuals independently and refits both stages on every draw. Each method uses common draws across regimes. The two methods use separate resampling plans.

Version 0.1.1 runs each bootstrap in memory. Start a fresh run when migrating from a partially completed older analysis. Completed Hájek resampling plans can be reused with the same ordered design.

Save the returned object with `saveRDS()` to retain the estimates, draws and plan. If a draw fails, inspect `B_valid` and `errors`. See `?analyze_longitudinal_design` for options.

## Examples and reference

- [Two-stage workflow](inst/examples/two_stage_workflow.R) builds models by default. Run `Rscript inst/examples/two_stage_workflow.R --solve` with Gurobi to fit a design.
- [External outcome models](inst/examples/external_augmented.R) compares estimators on fixed strata.
- [Three stages](inst/examples/three_stage.R), [early stopping](inst/examples/stopped_design_diagnostics.R) and [strata comparison](inst/examples/compare_strata.R) illustrate other designs.

The examples use synthetic data. Paper-specific simulations, application data and replication scripts are kept separately. For the original replication archive, install its bundled version 0.1.0. That archive uses internal two-stage routines retired in 0.1.1.

Use `help(package = "sequentialDTRmatching")` for function documentation and `citation("sequentialDTRmatching")` for the software citation.

## Source and checks

`R/` contains the implementation. All stage counts use the matching and stratification routines in `R/design.R`. Estimation, external outcome fitting, bootstrap and diagnostics each have their own file. `man/` supplies R help pages. After installation, run `Rscript tests/core.R` from the source directory for a short check using the examples above. It requires no Gurobi license.

From the source directory, run `R CMD build .` followed by `R CMD check --no-manual sequentialDTRmatching_0.1.1.tar.gz`. If Gurobi is unavailable, set the environment variable `_R_CHECK_FORCE_SUGGESTS_=false` for the check.

The package code is available under the [MIT license](LICENSE.md). Gurobi is licensed separately.
