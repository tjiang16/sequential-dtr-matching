# Installed-package checks

From the source repository root, install Matrix if needed and run:

```sh
Rscript --vanilla scripts/check.R
```

This command installs the current source into a temporary R library and runs all 14 test programs and five installed examples against that installation. It does not install dependencies from the network. Use `--installed` only when deliberately checking an existing installation selected by R's library paths. Add `--release` to check the completed citation/license/version metadata as well.

The test files also run automatically during `R CMD check`. They locate the installed package with `system.file()` and obtain implementation functions from its namespace; they never source production files from the checkout. `tests/run_tests.R` is one historical core suite, not an aggregator of every test.

## What the default checks cover

- Installed public exports, help pages and citation metadata; package loading without a Gurobi namespace, RNG change or working-directory change.
- Input validation, source-row alignment, eligibility, and optimizer-model construction.
- Matching and stratification mechanics using controlled solver fixtures; no licensed optimizer is called.
- Sequential reference weights, Hajek and augmented point estimates, and independent analytic-variance formula checks.
- All-unmatched OLS against independent backward regressions; nonfollowers' participation; no evaluation-outcome leakage; complete supplied bases and current-action substitution.
- Independent training/evaluation resampling with literal model refitting, failed-draw retention, and interval calculations.
- Saved workflow integration, including full-cohort rules, matched indices, and consistency with the saved partition.
- SMD denominators, support diagnostics, candidate-stratum comparisons, and applicable compatibility behavior.

Tests use synthetic data and temporary outputs. They do not read application data, run the full paper simulation, or submit jobs. Tests that compare against optional historical source archives report `SKIP` when those external archives are unavailable; the independent portable formula tests still run.

## Optional real optimization

After separately installing Gurobi's R interface and configuring a valid license, run the installed two-stage example, or use the matching repository example:

```sh
Rscript --vanilla examples/two_stage_workflow.R --solve --bootstrap
```

This explicit small integration demonstration exercises returned optimizer results and downstream estimation. It is not a benchmark or a full paper simulation. Inspect solver status, retention, support and feasibility; a bounded solve need not attain a global optimum. The default mode without `--solve` only constructs and checks optimizer models.

## Scope

Passing numerical tests does not establish causal identification or reference-design assumptions for a new dataset. The public external fitter supports two fully active binary decisions. General K-stage inference tests use supplied working predictions.

Full paper-input parity checks and cluster checkpoints remain outside this public package. Package conversion is also checked against the previous source implementation during release preparation; those original research inputs are not distributed here.
