# Reuse the installed examples. These checks do not require an optimizer.
library(sequentialDTRmatching)
examples <- system.file("examples", package = "sequentialDTRmatching", mustWork = TRUE)
for (file in c("two_stage_workflow.R", "stopped_design_diagnostics.R", "external_augmented.R"))
  source(file.path(examples, file))

design <- two_stage_workflow_example()
stopifnot(length(design$matching_models) == 2L, nrow(design$model_summary) == 3L)
diagnostics <- stopped_design_diagnostics_example()$diagnostics
stopifnot(NROW(diagnostics$balance) > 0L)

# Compare fixed-seed estimates and analytic variances with the reference results.
x <- external_augmented_example()
results <- x$comparison[match(c("always", "never", "dynamic"), x$comparison$regime), ]
expected <- cbind(c(4.121094, 2.184645, 2.855929), c(.04290647, .03954023, .05647112),
                  c(3.882136, 1.878574, 2.796288), c(.008423078, .010012256, .010463108))
observed <- as.matrix(results[c("estimate_hajek", "variance_hajek",
                                "estimate_augmented", "variance_augmented")])
stopifnot(max(abs(observed - expected)) < 1e-6)

# Matched outcomes must not affect the fitted working models.
target <- x$target
target$Y <- NULL
fit <- fit_external_outcomes_two_stage(x$train, target)
stopifnot(identical(fit$predictions, x$fit$predictions))

boot <- bootstrap_external_two_stage(x$train, x$target, x$strata, B = 5L, q_ref = c(.5, .5))
stopifnot(boot$complete, boot$B_valid == 5L, all(is.finite(boot$summary$bootstrap_se)))
