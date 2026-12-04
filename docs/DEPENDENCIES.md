# Dependencies and runtime

`sequentialDTRmatching` is an installable R package. The `DESCRIPTION` file records its R version requirement and dependencies. `Matrix` supports sparse optimization model construction; standard R packages supply statistical and utility functions. No optimizer, license file, or study data is installed with this package.

| Operation | Requirements |
|---|---|
| Install and load `sequentialDTRmatching` | R and the declared ordinary package dependencies, including Matrix |
| External two-stage OLS and supplied-prediction inference | Installed sequentialDTRmatching; no solver or Gurobi license |
| Construct optimization models and run default method tests | Installed sequentialDTRmatching; no solver or Gurobi license |
| Solve matching or stratification | The above plus the Gurobi optimizer, its R interface, and the user's own configured license |

## Install the package

```r
install.packages("remotes")
remotes::install_github("tjiang16/sequential-dtr-matching", upgrade = "never")
library(sequentialDTRmatching)
```

These instructions apply once the package version has been uploaded. Installation from a private GitHub repository requires authorized GitHub access; configure authentication locally rather than embedding credentials in shared code. A downloaded source directory can be installed with `remotes::install_local("/path/to/sequential-dtr-matching", upgrade = "never")`, or `R CMD INSTALL` after its ordinary dependencies are available.

`remotes` is an installation tool, not a runtime dependency of the package. A compatible Matrix version is normally installed as a declared dependency. If a newer Matrix release requires a newer R, update R or install a compatible Matrix version. See [validation](VALIDATION.md) for the environments actually checked.

## Configure optimization separately

Gurobi is an optional runtime dependency. It is not needed for `library(sequentialDTRmatching)`, the default examples, or the default numerical tests. A request to solve an optimization model checks for the separately installed interface; a valid solver license is then required by Gurobi.

Install Gurobi and its R interface using the [vendor instructions](https://docs.gurobi.com/projects/optimizer/en/current/reference/r/setup.html) for your platform, and configure your own license. This repository does not distribute the optimizer, its R package, or a license. Do not commit license files, license-server credentials, or environment-specific configuration.

A loadability check is:

```r
stopifnot(requireNamespace("gurobi", quietly = TRUE))
```

This checks the R interface, not license validity. After configuration, run a small explicit solve:

```r
source(system.file("examples", "two_stage_workflow.R",
                   package = "sequentialDTRmatching", mustWork = TRUE))
result <- two_stage_workflow_example(solve = TRUE)
```

Add `bootstrap = TRUE` only to request the small refitted bootstrap demonstration. The default `two_stage_workflow_example()` only constructs and inspects models.

## Reproduce an analysis

Record `sessionInfo()`, package version, solver version and settings, input/basis/regime definitions, reference probabilities, selected IDs, strata, and random seeds with your own results. A newer solver or different resource budget can return a different feasible incumbent; the package does not promise bitwise-identical optimization results across environments. Preserve the saved design if the goal is to compare estimators on the same individuals and strata.

Package loading does not install software, execute a remote task, submit cluster jobs, or access study data.
