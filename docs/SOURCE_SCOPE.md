# Source scope

This package was prepared from the project's December 2, 2026 method module, after the completed December 1 Appendix A.5 all-unmatched OLS update. The initial source distribution was converted into an installable R package on December 4, 2026. Research data, private-input manifests, internal source hashes, historical cluster paths, and manuscript assets are not part of this repository.

## Project implementation

| Public files | Function and origin |
|---|---|
| `R/matching.R`, `R/stratification.R` | The project's original two-decision matching and stratification algorithms, extracted into reusable functions. |
| `R/features.R`, `R/validation.R`, `R/workflow.R`, `R/diagnostics.R` | Input and basis handling, composition of the two-decision algorithms, and their diagnostics. |
| `R/longitudinal_input.R`, `R/longitudinal_matching.R`, `R/longitudinal_stratification.R`, `R/longitudinal_workflow.R` | The project's general sequential-design interfaces, including explicit eligibility and stage support. |
| `R/longitudinal_estimators.R` | Sequential reference weights and stratified Hájek point and variance calculations. |
| `R/longitudinal_augmentation.R`, `R/longitudinal_augmented_variance.R` | Sequential augmented point estimates from supplied predictions and the Section 4.4 analytic variance. The numerical estimator and variance cores were retained during the external-training update. |
| `R/external_outcomes_two_stage.R` | Current two-stage external-training OLS and independent training/matched-cell bootstrap interfaces. All training rows contribute; one shared second-stage model precedes first-stage regressions with regime-specific pseudo-responses. |
| `R/longitudinal_analysis.R` | Connects saved designs to estimation, using the original cohort's unmatched complement for the current fitted augmentation. |
| `R/longitudinal_diagnostics.R`, `R/longitudinal_comparison.R` | Balance, support, residual, and candidate-stratification diagnostics. |
| `R/longitudinal_bootstrap.R`, `R/longitudinal_bootstrap_checkpoint.R` | Historical within-sample bootstrap/cross-fitting support and reusable utility functions. These do not replace the current external two-pool bootstrap. |
| `simulation/preset.R`, `simulation/adapters.R` and their `inst/simulation/` mirrors | Optional fixed design and basis recipes from the project's simulation, without the study datasets or full execution pipeline. |
| `DESCRIPTION`, `NAMESPACE`, `man/`, `inst/CITATION` | Package installation, public exports, installed help and citation metadata. |
| `inst/examples/`, `examples/`, `tests/` | Installed synthetic demonstrations, source-checkout mirrors and implementation checks. |
| `load.R` | Compatibility loader for an existing source workflow; ordinary package use calls `library(sequentialDTRmatching)`. |

The two-stage external interface was checked against the frozen current Appendix A.5 implementation on one original LL and one original NL input. Predictions, point estimates, and analytic variances agreed exactly in those checks. The original inputs and that study-specific parity test are not needed for the portable synthetic test suite and are not distributed here. The public API's random plan is independent of the archived study's exact bootstrap stream.

## Dependencies and attribution boundary

The files above are the project's method implementation and supporting interfaces. Calls to R, `Matrix`, and `gurobi` use separately installed software; their source or binaries are not copied into this repository. Their own distribution and licensing terms remain separate from the license selected for this project.

The full research archive includes other materials, such as application analyses and third-party journal typesetting files. Those materials are outside this public function repository. In particular, no journal class file is redistributed under this project's code license.

Use the repository's citation metadata for the public software release. Use the manuscript citation for scientific methods and claims; the source map above describes implementation provenance rather than authorship or copyright ownership.
