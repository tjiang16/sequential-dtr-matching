# Method checks

From the repository root, install Matrix if needed and run:

```sh
Rscript --vanilla scripts/check.R
```

This is the public check entry point. `tests/run_tests.R` is one historical core smoke-check file, not an aggregator of every test. The check runner selects the included suites explicitly.

## What the default checks cover

- Input validation, source-row alignment, eligibility, and solver-model construction.
- Matching/stratification mechanics using controlled solver fixtures; no licensed optimizer is called.
- Sequential reference weights, Hájek and augmented point estimates, and independent analytic-variance formula checks.
- All-unmatched OLS against independent backward regressions; nonfollowers' participation; no evaluation-outcome leakage; full basis and action substitution.
- Independent training/evaluation resampling with literal model refitting, failed-draw retention, and interval calculations.
- Saved workflow integration, including full-cohort rules, matched indices, and consistency with the saved partition.
- SMD denominator conventions, support diagnostics, candidate-stratum comparisons, and applicable compatibility behavior.

Tests use synthetic data and temporary test outputs. They do not read application data, run the full paper simulation, or submit jobs. The default external example can also be run by itself:

```sh
Rscript --vanilla examples/external_augmented.R
```

## Optional real optimization

After installing the Gurobi R interface and configuring a valid license:

```sh
Rscript --vanilla examples/two_stage_workflow.R --solve
Rscript --vanilla examples/two_stage_workflow.R --solve --bootstrap
```

These are explicit small integration demonstrations. They test actual returned optimizer results and downstream estimation; they are not benchmarks or full simulation replications. Inspect solver status, retention, support, and feasibility rather than assuming a bounded solve attained a global optimum.

The default `examples/two_stage_workflow.R` mode constructs and checks inputs without optimization. The separate `three_stage.R`, `stopped_design_diagnostics.R`, and `compare_strata.R` examples distinguish their illustrative fixed-design/model-building modes from explicit `--solve` modes.

## Scope

Passing numerical tests does not verify causal identification or reference-design assumptions for a new dataset. The public external fitter is limited to two fully active binary decisions. General K-stage inference tests use supplied working predictions.

Full paper-input parity checks and cluster checkpoints are outside this small public repository. The public functions were compared with the current A.5 implementation on original LL and NL inputs during preparation; those comparisons do not make the private/full reproduction inputs available here.
