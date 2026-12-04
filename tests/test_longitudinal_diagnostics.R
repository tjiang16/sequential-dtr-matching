#!/usr/bin/env Rscript
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests")
api <- load_module(module_dir)
count_tests <- 0L
test <- function(name, code) {
  force(code); count_tests <<- count_tests + 1L; cat("PASS:", name, "\n")
}

test("SMD uses one original-group denominator before/after and in strata", {
  X <- list(cbind(x = 1:8, constant = 1))
  A <- matrix(rep(c(1, 0), each = 4), ncol = 1)
  z <- api$diagnose_longitudinal_design(X, A, matched_index = c(1, 2, 5, 6), strata = c(1, 2, 1, 2))
  b <- z$balance[z$balance$feature == "X1:x", ]
  denom <- sqrt((var(1:4) + var(5:8)) / 2)
  equal(b$reference_sd, rep(denom, 4), "One frozen original denominator")
  equal(b$smd, rep(-4 / denom, 4), "Exact SMD in all comparisons")
  assert(all(z$balance$status[z$balance$feature == "X1:constant"] == "zero_reference_variance"), "Constant explicit")
  assert(all(z$balance_summary$n_features == 2L & z$balance_summary$n_evaluable == 1L), "NA variables counted")
})

test("custom reference rows define denominators without changing matched rows", {
  X <- list(cbind(x = c(0, 1, 10, 30, 2, 4, 5, 6)))
  A <- matrix(rep(c(1, 0), each = 4), ncol = 1)
  z <- api$diagnose_longitudinal_design(X, A, c(3, 4, 7, 8), reference_index = c(1, 2, 5, 6))
  b <- z$balance[z$balance$scope == "matched", ]
  equal(b$reference_sd, sqrt((var(c(0, 1)) + var(c(2, 4))) / 2), "Custom denominator")
  equal(b$mean_difference, mean(c(10, 30)) - mean(c(5, 6)), "Same selected data")
})

fixture <- function() {
  A <- matrix(rep(c(0, 0, 0, 1, 1, 0), each = 8), ncol = 2, byrow = FALSE)
  A <- rbind(matrix(c(0, 0), 8, 2, byrow = TRUE), matrix(c(0, 1), 8, 2, byrow = TRUE), matrix(c(1, 0), 8, 2, byrow = TRUE))
  h <- rep(1:8, 3)
  active <- cbind(TRUE, A[, 1] == 0)
  X <- list(cbind(x = h, z = h^2), cbind(w = h / 2))
  rules <- list(early = cbind(rep(1, 24), rep(0, 24)), late = cbind(rep(0, 24), as.integer(active[, 2])))
  list(X = X, A = A, active = active, rules = rules, strata = rep(rep(1:2, each = 4), 3))
}

test("stopped branches retain descriptive counts and neutral reference weights", {
  f <- fixture()
  z <- api$diagnose_longitudinal_design(f$X, f$A, strata = f$strata, rules = f$rules,
    active = f$active, ratios = list(c(1, 2), c(1, 1)))
  stopped <- z$support$stage == 2 & z$support$branch == "1"
  assert(all(!z$support$eligible[stopped]) && all(is.na(z$support$both_treatments[stopped])), "Stopped support not treated as failed")
  assert(!any(z$balance$stage == 2 & z$balance$branch == "1"), "No stopped treatment SMD")
  w <- z$regime_weights[z$regime_weights$scope == "matched", ]
  equal(w$weight_sum, c(24, 24), "Stopped probabilities neutral")
  equal(w$weighted_ess, c(8, 8), "ESS exact for constant follower weights")
  assert(!any(z$follower_support$stage == 2 & z$follower_support$branch == "1"), "No inactive variance-cell follower requirement")
  assert(all(z$checks$passed[z$checks$assessed]), "All supplied supports pass")
})

test("global prefix relevance detects a stratum with no full followers", {
  f <- fixture()
  rule <- cbind(as.integer(f$strata == 1), rep(0, nrow(f$A)))
  z <- api$diagnose_longitudinal_design(f$X, f$A, strata = f$strata,
    rules = list(g = rule), active = f$active)
  assert(any(!z$follower_support$support_ok[z$follower_support$scope == "stratum"]), "Missing branch-stratum followers diagnosed")
})

test("no regimes and all-stopped treatment checks are unassessed", {
  f <- fixture()
  z <- api$diagnose_longitudinal_design(f$X, f$A, strata = f$strata, active = f$active)
  row <- z$checks[z$checks$check == "regime_followers", ]
  assert(!row$assessed && is.na(row$passed), "Missing regimes not reported passed")
  A <- matrix(0, 8, 3)
  z <- api$diagnose_longitudinal_design(rep(list(matrix(1:8, 8, 1)), 3), A,
    strata = rep(1:2, each = 4), rules = list(stopped = A), active = matrix(FALSE, 8, 3))
  row <- z$checks[z$checks$check == "both_treatments", ]
  assert(!row$assessed && is.na(row$passed), "No random decisions need two arms")
  assert(nrow(z$balance) == 0L && all(z$regime_weights$positive_denominator), "Fully stopped diagnostics valid")
})

test("saved target means and original reference scales are not recomputed after selection", {
  f <- fixture(); idx <- which(rep(1:8, 3) <= 6)
  target <- list(stage1 = list(root = c(10, 20)), stage2 = list(`0` = 99))
  z <- api$diagnose_longitudinal_design(f$X, f$A, idx, target_means = target, active = f$active)
  t <- z$target_preservation
  equal(t$target, c(10, 20, 99), "Frozen benchmarks retained")
  equal(t$matched_mean, c(mean(1:6), mean((1:6)^2), mean(1:6) / 2), "Actual selected means")
  equal(t$reference_sample_sd, c(sd(f$X[[1]][, 1]), sd(f$X[[1]][, 2]), sd(f$X[[2]][, 1])), "Reference scales frozen")
})

test("K-stage homogeneity agrees with direct centered sums of squares", {
  f <- fixture()
  z <- api$diagnose_longitudinal_design(f$X, f$A, strata = f$strata, active = f$active)
  h <- z$homogeneity
  first <- h[h$representation == "cumulative_raw_history" & h$stage == 1, ]
  x <- scale(f$X[[1]])
  total <- sum(x^2)
  within <- sum(vapply(split(seq_len(nrow(x)), f$strata), function(ii)
    sum(sweep(x[ii, , drop = FALSE], 2, colMeans(x[ii, , drop = FALSE]), "-")^2), numeric(1)))
  equal(first$within_total_ratio, within / total, "Direct WSS/TSS")
})

test("disappeared branches are reported without treating them as retained support failures", {
  paths <- as.matrix(expand.grid(0:1, 0:1)); A <- paths[rep(1:4, each = 8), ]
  h <- rep(1:8, 4); X <- list(cbind(x = h), cbind(z = h))
  idx <- which(A[, 1] == 0)
  z <- api$diagnose_longitudinal_design(X, A, idx, rep(rep(1:2, each = 4), 2))
  dead <- z$support$stage == 2 & z$support$branch == "1"
  assert(all(!z$support$retained_branch[dead]), "Dead original branch explicit")
  assert(any(z$balance$status == "missing_treatment_group"), "Unavailable comparisons explicit")
})

test("diagnostic CSV export is complete and refuses accidental overwrite", {
  f <- fixture(); z <- api$diagnose_longitudinal_design(f$X, f$A, strata = f$strata, active = f$active)
  out <- tempfile("diagnostics_")
  paths <- api$write_longitudinal_diagnostics(z, out)
  assert(all(file.exists(paths)), "All tables written")
  actual <- read.csv(file.path(out, "balance_summary.csv"))
  equal(actual$max_abs_smd, z$balance_summary$max_abs_smd, "Export values preserved")
  expect_error(api$write_longitudinal_diagnostics(z, out), "already exist")
  unlink(out, recursive = TRUE)
})

test("residual diagnostics require observed-action predictions and use terminal residuals", {
  f <- fixture(); Y <- seq_len(nrow(f$A)) + sin(seq_len(nrow(f$A)))
  q <- cbind(rep(-999, length(Y)), Y / 2)
  fit <- list(observed_predictions = list(g = q))
  z <- api$diagnose_longitudinal_residuals(Y, f$A, fit, active = f$active)
  b <- z[z$stage == 1 & z$component == "terminal_cross_fitted_residual", ]
  e <- Y / 2
  expected <- (mean(e[f$A[, 1] == 1]) - mean(e[f$A[, 1] == 0])) /
    sqrt((var(e[f$A[, 1] == 1]) + var(e[f$A[, 1] == 0])) / 2)
  equal(b$smd, expected, "Observed-action terminal residual SMD")
  expect_error(api$diagnose_longitudinal_residuals(Y, f$A, list(predictions = list(g = q))), "observed_predictions")
})

test("invalid rows, labels and input alignment fail before summaries", {
  f <- fixture()
  expect_error(api$diagnose_longitudinal_design(f$X, f$A, c(1, 1)), "distinct")
  expect_error(api$diagnose_longitudinal_design(f$X, f$A, 1:4, strata = 1:3), "matched_index order")
  expect_error(api$diagnose_longitudinal_design(f$X, f$A, smd_threshold = NA_real_), "smd_threshold")
})

test("saved stopped workflow produces aligned diagnostics and preserves matching history basis", {
  f <- fixture(); n <- nrow(f$A)
  fit <- api$run_longitudinal_design(f$X, f$A, f$rules, S = 2L,
    ratios = list(c(1, 2), c(1, 1)), active = f$active,
    matching = list(C_bal = 1000, C_tar = 1000, lambda_balance = 0, lambda_target = 0,
                    solver = fake_incumbent(rep(1, n))),
    stratification = list(max_iter = 1L, cumulative_history = FALSE,
      solver = fake_incumbent(as.vector(t(cbind(f$strata == 1L, f$strata == 2L))))))
  z <- api$diagnose_saved_longitudinal_design(fit)
  assert(z$n_matched == n && all(z$checks$passed[z$checks$assessed]), "Complete integration")
  assert(all(c("optimization_balance", "optimization_ratio", "solver_history") %in% names(z)), "Native fitted diagnostics retained")
  assert("X1:x" %in% z$balance$feature[z$balance$stage == 2L], "Matching cumulative basis retained")
  broken <- fit; broken$partitions[["2"]]$design$X[[1]][1, 1] <- 999
  expect_error(api$diagnose_saved_longitudinal_design(broken), "do not match")
})
cat(count_tests, "longitudinal diagnostic groups passed.\n")
