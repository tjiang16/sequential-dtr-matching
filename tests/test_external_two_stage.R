#!/usr/bin/env Rscript
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests"); api <- load_module(module)
source(file.path(module, "examples", "external_augmented.R"))
e <- external_augmented_example(); tr <- e$train; ev <- e$target
maxdiff <- function(a, b) max(vapply(names(a), function(g) max(abs(a[[g]] - b[[g]])), 0))
reference <- function(train, target) {
  x1 <- cbind(1, train$history_bases[[1]], train$A[, 1])
  x2 <- cbind(1, train$history_bases[[2]], train$A)
  q2 <- lm.fit(x2, train$Y)$coefficients
  setNames(lapply(names(train$rules), function(g) {
    pol <- x2; pol[, ncol(pol)] <- train$rules[[g]][, 2]
    pseudo <- drop(pol %*% q2)
    q1 <- lm.fit(x1, pseudo)$coefficients
    new1 <- cbind(1, target$history_bases[[1]], target$rules[[g]][, 1])
    new2 <- cbind(1, target$history_bases[[2]], target$A[, 1], target$rules[[g]][, 2])
    cbind(stage1 = drop(new1 %*% q1), stage2 = drop(new2 %*% q2))
  }), names(train$rules))
}
test("External OLS matches independent backward regression on all rows", {
  assert(maxdiff(e$fit$predictions, reference(tr, ev)) < 1e-12, "Independent OLS differs")
  assert(e$fit$shared_model_stage2$n_train == length(tr$id) &&
    all(vapply(e$fit$models_stage1, function(m) m$n_train == length(tr$id), TRUE)), "Filtered training rows")
  changed <- tr; changed$Y[tr$A[, 2] == 0] <- changed$Y[tr$A[, 2] == 0] + 20 * tr$history_bases[[1]][tr$A[, 2] == 0, 1]
  assert(max(abs(api$fit_external_outcomes_two_stage(changed, ev)$predictions$always -
    e$fit$predictions$always)) > .01, "Nonfollowers did not enter the shared Q2")
})
test("Evaluation outcomes and strata do not affect fitting; current action substitution is explicit", {
  changed <- ev; changed$Y <- rev(ev$Y) + 1e5; changed$strata <- 99L
  equal(api$fit_external_outcomes_two_stage(tr, changed)$predictions, e$fit$predictions, "Evaluation leakage")
  changed$A[, 2] <- 1 - changed$A[, 2]
  equal(api$predict_external_outcomes_two_stage(e$fit, changed), e$fit$predictions, "Observed A2 was not replaced")
  changed$history_bases[[2]][, "z"] <- 100 - changed$history_bases[[2]][, "z"]
  pred <- api$predict_external_outcomes_two_stage(e$fit, changed)
  assert(all(vapply(names(pred), function(g) identical(pred[[g]][, 1], e$fit$predictions[[g]][, 1]), TRUE)), "Future information entered stage 1")
})
test("Source and basis alignment, support and explicit two-stage scope are enforced", {
  expect_error(api$fit_external_outcomes_two_stage(tr, tr), "overlap")
  bad <- ev; bad$id <- rev(bad$id)
  expect_error(api$fit_external_outcomes_two_stage(tr, bad), "row names")
  bad <- ev; bad$history_bases[[1]] <- bad$history_bases[[1]][, 2:1]
  expect_error(api$fit_external_outcomes_two_stage(tr, bad), "basis columns")
  bad <- tr; bad$A[, 2] <- 0
  expect_error(api$fit_external_outcomes_two_stage(bad, ev), "Rank-deficient")
  bad <- tr; bad$A <- cbind(bad$A, 0)
  expect_error(api$fit_external_outcomes_two_stage(bad, ev), "exactly two")
})
test("Independent normalized point formula and zero-function Hajek identity", {
  manual <- sapply(names(ev$rules), function(g) {
    r <- ev$rules[[g]]; m <- e$fit$predictions[[g]]
    sum(sapply(unique(e$strata), function(s) {
      ii <- which(e$strata == s); i1 <- ii[ev$A[ii, 1] == r[ii, 1]]
      i2 <- i1[ev$A[i1, 2] == r[i1, 2]]
      length(ii) / nrow(ev$A) * (mean(m[ii, 1]) + mean(m[i1, 2] - m[i1, 1]) + mean(ev$Y[i2] - m[i2, 2]))
    }))
  })
  assert(max(abs(manual - e$augmented$estimates$estimate)) < 1e-12, "Independent point formula differs")
  zero <- lapply(e$fit$predictions, function(m) m * 0)
  z <- api$estimate_augmented_variance_longitudinal(ev$Y, ev$A, e$strata, ev$rules, zero, q_ref = c(.5,.5))
  equal(z$estimates$estimate, e$hajek$estimates$estimate, "Zero point differs")
  equal(z$estimates$variance, e$hajek$estimates$variance, "Zero variance differs")
})
test("Two independent pools are resampled and all OLS models refitted for each draw", {
  set.seed(239); before <- .Random.seed
  b <- api$bootstrap_external_two_stage(tr, ev, e$strata, B = 6L, seed = 93L, q_ref = c(.5,.5))
  assert(b$complete && b$B_valid == 6L, "Bootstrap failed")
  equal(.Random.seed, before, "Bootstrap changed caller RNG")
  for (j in 1:6) {
    ti <- b$plan$training_indices[, j]; ei <- b$plan$target_indices[, j]
    assert(anyDuplicated(ti) > 0 && anyDuplicated(ei) > 0, "Missing resampling")
    t <- api$external_two_stage_subset(tr, ti); v <- api$external_two_stage_subset(ev, ei)
    p <- reference(t, v)
    val <- api$estimate_augmented_longitudinal(v$Y, v$A, e$strata[ei], v$rules, p, q_ref = c(.5,.5))$estimates$estimate
    assert(max(abs(val - b$draws[j, ])) < 1e-12, "Draw did not refit literal resampled OLS")
    equal(e$strata[ei], e$strata, "Strata changed")
    equal(unname(ev$A[ei, ]), unname(ev$A), "Observed paths changed")
  }
  equal(b$summary$bootstrap_se, unname(apply(b$draws, 2, sd)), "Bootstrap SE differs")
  bad <- b$plan; bad$training_indices[, 1] <- 1L
  failed <- api$bootstrap_external_two_stage(tr, ev, e$strata, B = 6L, plan = bad, q_ref = c(.5,.5))
  assert(!failed$complete && failed$B_valid == 5L && all(is.na(failed$summary$bootstrap_se)), "Failed draw was silently dropped")
})
test("Default loader has no GAM adapter", {
  assert(!exists("make_longitudinal_gam", api, inherits = FALSE), "GAM is still public by default")
})
test("Saved-design defaults use the unmatched complement and analytic variance", {
  n <- length(tr$id) + length(ev$id); idx <- length(tr$id) + seq_along(ev$id)
  A <- rbind(tr$A, ev$A); rules <- Map(rbind, tr$rules, ev$rules)
  basis <- Map(rbind, tr$history_bases, ev$history_bases)
  basis <- lapply(basis, function(z) { rownames(z) <- as.character(seq_len(n)); z })
  X <- list(basis[[1]], basis[[2]][, "z", drop = FALSE])
  original <- api$prepare_longitudinal_design(X, A, rules = rules, scale = FALSE)
  d <- api$prepare_longitudinal_design(lapply(X, function(z) z[idx, , drop = FALSE]),
    A[idx, ], rules = lapply(rules, function(z) z[idx, ]), scale = FALSE)
  matching_input <- original; matching_input$rules <- NULL
  # Actual run_longitudinal_design shape: matching receives no rules; input
  # retains the full-cohort rules and partitions contain only matched rules.
  design <- list(input = original, matching = list(design = matching_input, matched_index = idx), matched_index = idx,
    partitions = list(`2` = list(design = d, stratum = e$strata)))
  Y <- c(tr$Y, ev$Y)
  z <- api$analyze_longitudinal_design(design, Y, method = "augmented", history_bases = basis)
  equal(z$estimates, e$augmented$estimates, "External wrapper differs")
  equal(z$outcome_fit$training_ids, as.character(seq_along(tr$id)), "Training is not unmatched complement")
  assert(is.null(design$matching$design$rules), "Fixture concealed workflow's absent matching rules")
  bad <- design; bad$input <- NULL
  expect_error(api$analyze_longitudinal_design(bad, Y, method = "augmented", history_bases = basis), "full-cohort rules")
  bad <- design; bad$input$A[1, 1] <- 1L - bad$input$A[1, 1]
  expect_error(api$analyze_longitudinal_design(bad, Y, method = "augmented", history_bases = basis), "matching cohort")
  bad <- design; bad$input$X[[1]][1, 1] <- bad$input$X[[1]][1, 1] + 1
  expect_error(api$analyze_longitudinal_design(bad, Y, method = "augmented", history_bases = basis), "matching cohort")
  bad <- design; bad$matching$matched_index <- rev(idx)
  expect_error(api$analyze_longitudinal_design(bad, Y, method = "augmented", history_bases = basis), "matched indices")
  bad <- design; names(bad$input$rules)[1] <- "different_regime"
  expect_error(api$analyze_longitudinal_design(bad, Y, method = "augmented", history_bases = basis), "regime names")
  bad <- design; bad$input$rules[[1]][idx[1], 1] <- 1L - bad$input$rules[[1]][idx[1], 1]
  expect_error(api$analyze_longitudinal_design(bad, Y, method = "augmented", history_bases = basis), "regime actions")
  changed <- Y; changed[idx] <- changed[idx] + 1e4
  other <- api$analyze_longitudinal_design(design, changed, method = "augmented", history_bases = basis)
  equal(z$outcome_fit$predictions, other$outcome_fit$predictions, "Matched Y leaked through wrapper")
  supplied <- api$analyze_longitudinal_design(design, Y, method = "augmented",
    predictions = z$outcome_fit$predictions, prediction_ids = idx)
  equal(supplied$estimates, z$estimates, "Supplied predictions changed analytic result")
  expect_error(api$analyze_longitudinal_design(design, Y, method = "augmented",
    predictions = z$outcome_fit$predictions, prediction_ids = rev(idx)), "prediction_ids")
  b <- api$analyze_longitudinal_design(design, Y, method = "bootstrap", history_bases = basis,
    control = list(B = 2L, seed = 17L))
  assert(b$complete && b$B_valid == 2L, "Default wrapper did not run external bootstrap")
  expect_error(api$analyze_longitudinal_design(design, Y, method = "augmented",
    history_bases = basis, control = list(folds = 2L)), "Unknown control fields")
  # Saved designs can contain additional balance features. Requiring a complete
  # basis prevents a raw-X fallback from silently discarding those features.
  original$extra <- list(cbind(balanced_xv = basis[[1]][, "x"] * basis[[1]][, "v"]),
    cbind(balanced_xz = basis[[2]][, "x"] * basis[[2]][, "z"]))
  design$input <- original
  design$matching$design$extra <- original$extra
  expect_error(api$analyze_longitudinal_design(design, Y, method = "augmented"), "Supply complete")
  full_basis <- Map(cbind, basis, original$extra)
  augmented_full <- api$analyze_longitudinal_design(design, Y, method = "augmented", history_bases = full_basis)
  assert("balanced_xv" %in% augmented_full$outcome_fit$models_stage1[[1]]$feature_names &&
    "balanced_xz" %in% augmented_full$outcome_fit$shared_model_stage2$feature_names,
    "Explicit matching/stratification terms were lost")
})
cat("External two-stage checks passed; only small synthetic OLS fits were used.\n")
