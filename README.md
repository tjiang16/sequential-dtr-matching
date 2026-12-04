# Sequential DTR Matching

`sequentialDTRmatching` is an R package for sequential matching, common stratification, regime-mean estimation, analytic variances, and covariate-balance diagnostics. The current augmented workflow fits working models on all unmatched individuals and evaluates them on the matched sample.

The repository contains synthetic examples and method tests. Individual-level application data and full simulation result archives are maintained separately. The package is distributed from GitHub; no CRAN acceptance, public release tag, or DOI is claimed by this source tree.

## Installation

Install the package from this repository after the package files have been uploaded:

```r
install.packages("remotes")
remotes::install_github("tjiang16/sequential-dtr-matching", upgrade = "never")
library(sequentialDTRmatching)
```

The GitHub repository name contains hyphens; the R package name is `sequentialDTRmatching`. While the repository is private, GitHub installation requires an account with access and a locally configured authentication token. Do not put a token in scripts, issues, or committed files. A downloaded source directory can also be installed locally:

```r
remotes::install_local("/path/to/sequential-dtr-matching", upgrade = "never")
```

R and the declared standard dependencies, including `Matrix`, are required. Installing and loading this package does not require Gurobi. Actual optimization additionally requires the Gurobi R interface and the user's own valid Gurobi license; see [dependencies](docs/DEPENDENCIES.md).

## Quick start

After installation, load the package and run the installed synthetic estimation example:

```r
library(sequentialDTRmatching)
source(system.file("examples", "external_augmented.R",
                   package = "sequentialDTRmatching", mustWork = TRUE))
example <- external_augmented_example()
example$comparison
example$augmented$estimates
```

This example uses separate synthetic training and evaluation samples with fixed strata. It fits one shared second-stage OLS regression and one first-stage continuation regression per regime, then returns predictions and Hájek/augmented analytic results. It does not run matching, call Gurobi, or reproduce a paper simulation.

Use R help to inspect the public interfaces:

```r
?match_longitudinal
?fit_external_outcomes_two_stage
?bootstrap_external_two_stage
citation("sequentialDTRmatching")
```

## Design, estimation, and diagnostics

| Task | Entry point |
|---|---|
| Sequential matching | `match_longitudinal()` |
| Common stratification | `stratify_longitudinal()` |
| Match once, then stratify for one or more choices of S | `run_longitudinal_design()` |
| Hájek point estimates and analytic intervals | `estimate_hajek_longitudinal()` |
| Augmented point estimates from supplied predictions | `estimate_augmented_longitudinal()` |
| Augmented estimates and Section 4.4 analytic intervals | `estimate_augmented_variance_longitudinal()` |
| All-unmatched two-stage OLS and prediction | `fit_external_outcomes_two_stage()`, `predict_external_outcomes_two_stage()` |
| Independently resampled training/evaluation bootstrap | `bootstrap_external_two_stage()` |
| Analysis attached to a saved design | `analyze_longitudinal_design()` |
| SMD, support, and design diagnostics | `diagnose_saved_longitudinal_design()` |
| Compare candidate stratifications | `compare_longitudinal_strata()` |

See [API and input conventions](docs/API.md) and [working models and inference](docs/METHODS.md). Public functions are called directly after `library(sequentialDTRmatching)`; internal implementation helpers are not exported.

The installed two-stage workflow example constructs optimization models by default:

```r
source(system.file("examples", "two_stage_workflow.R",
                   package = "sequentialDTRmatching", mustWork = TRUE))
inspection <- two_stage_workflow_example()
inspection$model_summary

# Requires a separately configured Gurobi installation and license:
full <- two_stage_workflow_example(solve = TRUE, bootstrap = TRUE)
full$diagnostics$balance_summary
full$comparison
full$bootstrap$complete
```

The last call explicitly requests matching, stratification and 20 illustrative bootstrap draws. The returned design's solver status, support and feasibility must be inspected; a feasible time-limited solve does not certify global optimality. Root-level `examples/` scripts mirror the installed examples and also support direct `Rscript` execution after the package has been installed.

## Statistical scope

Matching, stratification, supplied-prediction point estimation, and analytic variance interfaces support multiple binary decision stages. The external OLS fitter and refitted two-sample bootstrap support **exactly two active decisions for every individual**. They use a complete user-supplied predecision basis, no follower filtering, no ridge, and no cross-fitting. Only the current action is replaced when forming each regime's predictions. First-stage pseudo-responses vary by regime, but every first-stage regression uses the same entire unmatched training pool.

Analytic intervals use the fixed-working-function reference-design variance. They do not add uncertainty from estimating working models or constructing the design. Bootstrap resamples both fixed training/evaluation pools and refits the working models; it does not redo matching or stratification. These intervals do not automatically account for the difference between matched-sample and population regime means.

## Checks

From a downloaded repository root, run the checker. It installs the current source into an isolated temporary R library, then checks that installation:

```sh
Rscript --vanilla scripts/check.R
```

The 14 test programs and five installed examples use synthetic data and controlled solver fixtures, require no Gurobi license, and submit no jobs. Install ordinary dependencies first; the checker does not download them. Use `--installed` only to test an existing installation deliberately. The installed package's functions are exercised rather than reloaded from loose R files. Their scope and optional optimizer checks are described in [tests/README.md](tests/README.md); actual verification results are recorded in [validation](docs/VALIDATION.md).

## Citation and license

The software author list in [CITATION.cff](CITATION.cff) and `citation("sequentialDTRmatching")` follows the accompanying paper. Repository: <https://github.com/tjiang16/sequential-dtr-matching>. For a paper citation, identify the software version or commit used; a GitHub release and optional archived DOI can be created after review. No DOI is anticipated or fabricated here.

The project's R source is [MIT licensed](LICENSE.md). Gurobi is a separate dependency: each user installs it and configures their own valid license. This repository supplies no Gurobi license or binaries. Please cite the software and accompanying paper when using this work; this citation request is separate from the MIT license conditions.

See [release steps](docs/RELEASE.md) for package validation, repository updates and creating a citable release.
