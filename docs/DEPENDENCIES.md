# Dependencies and runtime

R >= 4.1.0 is required by the source syntax; the recorded tested version is below. This repository is a source library. No `install.packages()` call is needed for the library itself: source `load.R` and call `load_sequential_design()` with the repository path.

| Operation | Requirements |
|---|---|
| Load definitions | R |
| External two-stage OLS; supplied-prediction point/variance inference; minimal external example | Base R and standard R packages |
| Build matching/stratification models; run the default method checks | R and Matrix |
| Solve matching/stratification | Matrix, the Gurobi optimizer, its R interface, and a valid configured Gurobi license |

The local release checks used R 4.5.2 on macOS and Matrix 1.7.4. These are recorded tested versions, not a claim that all earlier or later versions have been validated. The optimizer integration is separate from the license-free checks; solver status and feasibility are checked for returned incumbents.

## Install Matrix

From R:

```r
install.packages("Matrix")
```

If a Matrix release does not support your installed R version, update R or select a compatible Matrix release. You do not need Gurobi to load the definitions or run the default checks.

## Configure optimization separately

Install Gurobi and its R interface using the [vendor instructions](https://docs.gurobi.com/projects/optimizer/en/current/reference/r/setup.html) for your platform, and configure your own license. This repository does not distribute the optimizer, its R package, or a license. Do not commit license files, license-server credentials, or environment-specific configuration.

A loadability check is:

```r
stopifnot(requireNamespace("Matrix", quietly = TRUE))
stopifnot(requireNamespace("gurobi", quietly = TRUE))
```

This does not test license validity. After configuration, use the explicit small optimization example:

```sh
Rscript --vanilla examples/two_stage_workflow.R --solve
```

Use `--solve --bootstrap` only to request the additional bootstrap demonstration. The default check command and default example modes do not start optimization.

## Reproduce an analysis

Record `sessionInfo()`, solver version and settings, input/basis/regime definitions, reference probabilities, selected IDs, strata, and random seeds with your own results. A newer solver or different resource budget can return a different feasible incumbent; the source library does not promise bitwise-identical optimization results across environments. Preserve the saved design if the goal is to compare estimators on the same individuals and strata.

No automatic package installation, remote execution, or cluster submission occurs when loading this library.
