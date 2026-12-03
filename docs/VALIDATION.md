# Validation of the release candidate

Checked on 2026-12-02, before any GitHub upload. R 4.5.2, Matrix 1.7.4; the optional real optimizer check used Gurobi 12.0.3. These checks do not claim that a GitHub Actions run has occurred.

## Portable source and method checks

- All 42 R source, example and test files parse. The documented matching, stratification, Hájek, augmented, external OLS, bootstrap and SMD functions load.
- `Rscript --vanilla scripts/check.R` passes all 13 test programs and 5 default examples. The isolated run reports 160 passing test groups. Two optional comparisons with original archival implementations are explicitly skipped when those external sources are absent; independent portable formula tests still run.
- The complete repository was copied to an unrelated temporary directory with spaces and checked from outside the project. The same 18 programs pass without access to project datasets or licensed optimization.
- All 19 files under `R/` are byte-identical to the previously verified December 2 method module. Public-entry path fixes and release documentation do not change statistical algorithms.
- That method module had exact prediction, point-estimate and analytic-variance agreement with the current A.5 engine on one original LL and one original NL input. These archived inputs and the study-specific test are not included in this repository.

The portable suite covers all-unmatched training, shared second-stage OLS, regime-specific first-stage pseudo-responses on the same rows, current-action replacement, explicit complete bases, input/ID alignment, fixed-design point and variance formulas, independent resampling/refitting, failure retention, and SMD definitions. Default checks do not contact Gurobi.

## Optional real optimizer integration

The synthetic two-stage example was also run with real Gurobi using `--solve --bootstrap` and the explicitly bounded solver settings in the example. From 240 individuals it retained 128 matched and 112 unmatched individuals. It completed S=2 stratification, SMD diagnostics, four-regime Hájek and all-unmatched augmented point estimates and analytic intervals, and 20 of 20 illustrative bootstrap draws.

The first restricted-network attempt stopped at license-server DNS lookup before optimization. A subsequent permitted connection completed the bounded check. No license file, token, raw solver log or private input was copied into this repository. Each user must supply their own valid Gurobi setup. Different solver versions or budgets may return different feasible designs; the example checks support/rank instead of silently changing the estimator.

## Distribution checks and limits

The release candidate contains text source, documentation and synthetic examples. A targeted scan found no personal/cluster paths, common token/private-key formats or literal credential assignments, and no individual-level study data, saved fitted objects, Gurobi license files, journal classes or result binaries. This records the scan performed, not a guarantee against every possible disclosure pattern.

`CITATION.cff` has the five confirmed manuscript authors and the candidate version. Its basic YAML structure and the Actions workflow configuration were checked. The source-code license is MIT, selected by the owner. A public repository URL, public tag and DOI have not been created. These metadata steps are distinct from passing the scientific code checks.
