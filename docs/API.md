# API and input conventions

Install the package as described in the repository README, then load its public functions:

```r
library(sequentialDTRmatching)
```

Loading does not fit models, run Gurobi, attach optional solver packages, or read study data. Public functions can be called directly or with `sequentialDTRmatching::function_name(...)`. Use `?function_name` for the installed help pages. Names beginning with `longitudinal_`, `.long_`, or `external_two_stage_` include internal implementation helpers and are not exported as public interfaces. The repository's `load.R` is retained only for source-workflow compatibility; it is unnecessary after package installation.

## Common design inputs

| Input | Meaning |
|---|---|
| `X` | List of K finite numeric covariate matrices, in decision-time order, with the same n rows. Each element is the stage's covariate block; the default design basis accumulates these blocks through the current stage. Do not duplicate baseline columns in every block unintentionally. |
| `A` | Observed n-by-K binary treatment matrix, in original cohort row order. |
| `rules` | Named list of n-by-K binary regime-action matrices evaluated on the observed histories. Names must identify the same regimes throughout design and estimation. |
| `balance_features` | Optional list of K additional, row-aligned predecision feature matrices. Supply intended rule/covariate terms explicitly; the workflow does not silently select a paper-specific basis. |
| `ratios` | A treated:control pair per stage: `c(1, 1)` is balanced, `c(1, 10)` is one treated per ten controls. A common pair, a K-by-2 matrix, or a K-element list is accepted. |
| `active` | Optional n-by-K eligibility indicator for stopped decisions. Eligibility is constant within each observed treatment-prefix branch and remains false after stopping. Inactive actions and regime entries are padded with zero. |

Outcomes are supplied only after design construction. Missing values, factors, and nonfinite numeric inputs must be handled before calling these functions; no automatic imputation is performed. Preserve row order across all matrices. `matched_index` always indexes the original cohort, while a returned stratum vector follows those selected rows.

## Matching and stratification

```r
fit <- run_longitudinal_design(
  X = X, A = A, rules = rules, S = 3L,
  balance_features = balance_features,
  ratios = c(1, 1),
  matching = list(solver_control = list(TimeLimit = 30, Threads = 1L)),
  stratification = list(time_limit = 30, solver_threads = 1L)
)
```

The budgets above illustrate the interface, not recommended scientific tuning parameters. Set balance penalties, slack caps, support constraints, and solve budgets for the intended design. `TimeLimit` replaces the default matching `WorkLimit`; supplying both is rejected. `S` can be a vector, allowing one common matching followed by several candidate stratifications. Use `on_error="continue"` only when you want unsuccessful S candidates recorded in `candidate_status` while others continue.

Important outputs are `fit$matched_index`, `fit$partitions[[as.character(S)]]$stratum`, `fit$matching$stages`, and `fit$candidate_status`. The full cohort and its rules are retained in `fit$input`. Check feasibility and solver status before interpretation.

For separate operations, `match_longitudinal(X, A, ...)` returns `matched_index`, per-stage results, carried-forward targets, and its design inputs. `stratify_longitudinal(X, A, rules, S, ...)` operates on the rows you pass to it; subset every row-aligned input to the same matched index first. Its `stratum` indexes that supplied sample. `return_model=TRUE` builds the stratification model without optimization. The model-building functions are useful for inspecting the constraints without a solver.

## SMD and support diagnostics

```r
diag <- diagnose_saved_longitudinal_design(fit, S = 3L)
diag$balance_summary
diag$follower_support
diag$checks
```

`balance` contains feature-level before/after/stratum SMDs; `balance_summary` reports `max_abs_smd`, `mean_abs_smd`, and the number of evaluable features. Denominators are pooled SDs from the original eligible treatment groups within each observed prefix branch, reused across the before/after and stratum comparisons. Zero reference variance or absent groups produce `NA` and an explanatory status, not a successful balance check.

The same object includes target preservation, branch support, regime follower support, weights, and homogeneity. These are descriptive checks, not a test that the reference-assignment assumptions hold. `diagnose_longitudinal_design()` accepts aligned inputs and an explicit matched index when no saved workflow object is available. `write_longitudinal_diagnostics(diag, path)` exports the tables to a chosen directory.

## Estimation on a saved design

```r
hajek <- analyze_longitudinal_design(fit, Y, S = 3L, method = "hajek")
aug <- analyze_longitudinal_design(
  fit, Y, S = 3L, method = "augmented", history_bases = history_bases
)
aug$estimates
```

`Y` and both `history_bases` matrices use original cohort row order. The latter must have row names `as.character(seq_along(Y))`. Supply the complete intended outcome basis, including the matching/stratification terms. Exclude the intercept and plain action columns; the fitter adds those once. Stage 1 uses only baseline information, and stage 2 uses pre-second-decision history. No raw-X fallback is used when these bases are missing.

For `method="augmented"`, the workflow trains on the complement of `fit$matched_index`, predicts the matched rows, and returns Section 4.4 analytic inference. There must be unmatched training observations and enough information for full-rank OLS. The wrapper checks cohort, matching, selected rows, and saved regime consistency. `method="bootstrap"` instead refits this same workflow in two resampled pools. The default method, when omitted, is Hájek.

## Direct external fitting and inference

Each `train` and `target` list has `id`, `A`, `rules`, and `history_bases`. Training also requires `Y`; target `Y` is used only by final estimation/bootstrap. The two pools have disjoint source IDs. Every input matrix must have row names equal to `as.character(id)` in order, and basis column names/order must agree across pools. See [the synthetic example](../examples/external_augmented.R) for complete objects. The same script is installed at `system.file("examples", "external_augmented.R", package = "sequentialDTRmatching")`.

```r
work <- fit_external_outcomes_two_stage(train, target)
pred <- work$predictions

aug <- estimate_augmented_variance_longitudinal(
  Y = target$Y, A = target$A, strata = strata,
  rules = target$rules, predictions = pred, q_ref = c(.5, .5)
)
```

`pred` is a named list of n-by-2 matrices in target row order, with columns for first- and second-stage predictions. `predict_external_outcomes_two_stage(work, another_target)` predicts a new disjoint evaluation pool with the same basis and regime definitions.

`estimate_augmented_longitudinal()` returns the point estimate, by-stratum components, and stage corrections. `estimate_augmented_variance_longitudinal()` adds `variance`, `se`, `ci_lower`, and `ci_upper` in `$estimates`, plus cell/stage variance details. `estimate_hajek_longitudinal()` returns analogous estimates and analytic intervals without working predictions. Direct inference functions require the caller to align all evaluation rows.

For general K, supply n-by-K prediction matrices directly, or use the saved-design augmented wrapper with `predictions` and `prediction_ids=fit$matched_index`. This does not invoke the two-stage fitter. `q_ref` is a fixed reference-design treatment probability per stage, not an estimated propensity score. It must agree with `ratios` if both are supplied; the saved-design wrapper uses its stored reference probabilities.

## Two-sample bootstrap

```r
boot <- bootstrap_external_two_stage(
  train, target, strata, B = 1000L, seed = 1L, q_ref = c(.5, .5)
)
boot$complete
boot$summary
boot$errors
```

Original pool IDs must be unique. The bootstrap preserves repeated source IDs in resampled copies, samples training and evaluation pools independently, and preserves evaluation stratum-by-observed-path cell sizes. It refits every working regression in every draw. A failed draw remains recorded; incomplete runs withhold final bootstrap intervals rather than silently dropping failures. Inspect `complete`, `B_valid`, and `errors`.

`summary` contains the original estimate, bootstrap SE, and normal interval; `draws` and the ID-bound sampling `plan` are also returned. A plan can be reused for other outcomes on the same design. This is an in-memory interface without checkpoint/resume or cluster submission. It does not reproduce the paper engine's exact draw stream.

The internal `diagnose_longitudinal_residuals()` helper expects a historical cross-fit object and is not an exported external-OLS diagnostic entry. Use `diagnose_saved_longitudinal_design()` for current design SMDs. Older within-sample cross-fitting helpers remain internal compatibility functions. They require an explicit legacy method choice and are not the current all-unmatched workflow.


## Candidate stratifications and model inspection

`compare_longitudinal_strata(design_fit)` compares saved candidates in terms of size, balance, follower support and within-stratum homogeneity. A homogeneity threshold is optional and must be supplied deliberately; the package does not select a scientific cutoff automatically. `write_longitudinal_comparison()` exports a comparison object, and `print()` and `summary()` methods are registered for comparison and diagnostic results.

For optimizer-free inspection, `build_longitudinal_match_model()` and `build_longitudinal_strata_model()` are exported. Their first argument is a design created by `prepare_longitudinal_design()`; a saved workflow also retains it as `fit$input`, and the installed help describes the structure. `stratify_longitudinal(..., return_model = TRUE)` is a convenient route directly from raw aligned inputs. Inspecting an optimization model does not produce a matched sample or certify feasibility of a particular proposed selection.
