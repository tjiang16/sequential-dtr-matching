#!/usr/bin/env Rscript
# Portable smoke checks: R + Matrix, no canonical tree, Gurobi, or license needed.
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests")
assert(requireNamespace("Matrix", quietly = TRUE), "Matrix is required")
initial_gurobi_loaded <- "gurobi" %in% loadedNamespaces()
set.seed(123)
before <- list(rng = .Random.seed, wd = getwd(), search = search(), files = list.files(module_dir))
output <- capture.output(api <- load_module(module_dir))
test("definitions-only loader has no execution side effects", {
  assert(!length(output), "Loading produced output")
  assert(identical(.Random.seed, before$rng), "Loading changed random state")
  assert(identical(search(), before$search), "Loading attached a package")
  assert(identical(getwd(), before$wd), "Loading changed working directory")
  assert(identical(list.files(module_dir), before$files), "Loading created files")
  assert(all(vapply(unname(rename_map), exists, logical(1), envir = api,
                    inherits = FALSE)), "Missing public core/helper functions")
})
test("generic loader excludes every simulation convenience", {
  assert(!any(grepl("^simulation_|^run_simulation_design$", ls(api))),
         "Generic loader exposes simulation functions")
  assert(!exists("simulation_design_config", api, inherits = FALSE), "Simulation preset leaked")
})
sim <- load_module(module_dir, simulation = TRUE)
f <- fixture()
features <- sim$simulation_balance_features(f$data, f$rules)
test("final feature recipe is exactly 12/44 named columns", {
  expected1 <- expected2 <- list()
  for (g in c("dynamic1", "dynamic2")) {
    d1 <- f$rules[[g]]$A1
    r1 <- as.integer(f$data$A1 == d1)
    expected1[[paste0(g, "__d1")]] <- d1
    for (v in paste0("X", 1:5)) expected1[[paste0(g, "__d1__", v)]] <- d1 * f$data[[v]]
    for (term in c("r1", "r1d2")) {
      multiplier <- if (term == "r1") r1 else r1 * f$rules[[g]]$A2
      expected2[[paste0(g, "__", term)]] <- multiplier
      for (v in c(paste0("X", 1:5), paste0("Z", 1:5)))
        expected2[[paste0(g, "__", term, "__", v)]] <- multiplier * f$data[[v]]
    }
  }
  equal(features$stage1, do.call(cbind, expected1), "Stage-one features differ")
  equal(features$stage2, do.call(cbind, expected2), "Stage-two features differ")
  assert(ncol(features$stage1) == 12L && ncol(features$stage2) == 44L, "Wrong feature count")
  assert(!any(grepl("__d2", colnames(features$stage2), fixed = TRUE)), "Standalone d2 introduced")
  zero_rules <- f$rules
  zero_rules$dynamic1$A1[] <- 0L
  zero_rules$dynamic1$A2[] <- 0L
  zeros <- sim$simulation_balance_features(f$data, zero_rules)
  assert(all(zeros$stage1[, 1:6] == 0) && all(zeros$stage2[, 12:22] == 0),
         "Structural zero columns must be retained")
})
test("feature scaling handles constants and rejects nonfinite data", {
  z <- api$standardize_balance_features(cbind(constant = rep(2, 4), varying = 1:4), 4)
  assert(all(z[, 1] == 0), "Constant column did not become zero")
  equal(mean(z[, 2]), 0, "Not centered")
  equal(sd(z[, 2]), 1, "Not scaled")
  assert(identical(dim(api$standardize_balance_features(NULL, 4)), c(4L, 0L)), "Bad empty feature shape")
  expect_error(api$standardize_balance_features(matrix(Inf, 4, 1), 4))
})
test("feasibility checker rejects rows, bounds, integrality, and missing incumbents", {
  m <- list(A = Matrix::Matrix(rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)), sparse = TRUE),
            obj = rep(1, 3), rhs = c(1, 1, 0), sense = c("=", "<", ">"),
            lb = c(0, 0, 0), ub = c(1, 1, 2), vtype = c("B", "B", "C"))
  assert(api$check_matching_solution(m, list(x = c(1, 1, 0)), 2)$valid, "Valid incumbent rejected")
  for (v in list(NULL, c(1, 1), c(1, NA, 0), c(0, 1, 0), c(1, 2, 0),
                 c(1, 1, -1), c(1, .5, 0), c(1, 1, 3)))
    assert(!api$check_matching_solution(m, list(x = v), 2)$valid, "Invalid incumbent accepted")
})
test("solver controls separate work budgets from time budgets", {
  equal(api$matching_solver_control(100, 50),
        list(Threads = 1L, Seed = 0L, MIPFocus = 0L, OutputFlag = 1L, WorkLimit = 50),
        "Wrong work parameters")
  assert(is.null(api$matching_solver_control(100, 50)$TimeLimit), "Both budget types set")
  log <- api$matching_solver_control(10, log_file = "example.log")
  assert(log$TimeLimit == 10 && log$LogToConsole == 0L && log$LogFile == "example.log", "Wrong log parameters")
  expect_error(api$matching_solver_control(0))
})
a1 <- stage_one_args(f, features$stage1)
a2 <- stage_two_args(f, features$stage1, features$stage2)
as <- stratification_args(f, features$stage1, features$stage2)
m1 <- do.call(api$match_stage_one, c(a1, list(return_model = TRUE)))
m2 <- do.call(api$match_stage_two, c(a2, list(return_model = TRUE)))
test("matching models preserve ratios, nesting, and bounded extra slacks", {
  assert(sum(m1$vtype == "B") == 64 && nrow(m1$A) == 45 && length(m1$obj) == 86,
         "Unexpected stage-one model layout")
  assert(sum(m2$vtype == "B") == 64 && length(m2$obj) == 204,
         "Unexpected stage-two model layout")
  assert(identical(which(m2$ub[1:64] > 0), f$selected), "Stage two can reintroduce removed rows")
  z <- as.numeric(seq_len(64) %in% f$selected)
  assert_feasible(m1, complete_slacks(m1, rep(1, 64)))
  assert_feasible(m2, complete_slacks(m2, z))
  assert(all(m1$ub[75:86] == 1000) && all(m2$ub[105:204] == 1000), "Extra slack caps differ")
})
test("matching accepts feasible limited incumbents and rejects invalid/missing results", {
  fit1 <- do.call(with_fake_solver(api$match_stage_one, fake_incumbent(rep(1, 64))), a1)
  fit2 <- do.call(with_fake_solver(api$match_stage_two,
                    fake_incumbent(as.numeric(seq_len(64) %in% f$selected))), a2)
  assert(fit1$result$status == "TIME_LIMIT" && length(fit1$matched_index) == 64L,
         "Feasible limited stage-one incumbent was not retained")
  assert(identical(fit2$matched_index, f$selected) && fit2$nesting_ok, "Nesting failed")
  for (pair in list(list(api$match_stage_one, a1), list(api$match_stage_two, a2))) {
    expect_error(do.call(with_fake_solver(pair[[1]], function(...) list(status = "TIME_LIMIT")), pair[[2]]))
    expect_error(do.call(with_fake_solver(pair[[1]], function(model, params)
      list(status = "OPTIMAL", x = rep(.5, length(model$obj)))), pair[[2]]), "feasibility check")
  }
  diagnostics <- api$extract_matching_diagnostics(fit2)
  assert(diagnostics$retained == length(f$selected) && diagnostics$feasibility_check$valid,
         "Matching diagnostics dropped feasibility or size")
})
test("stratification support, limited incumbents, convergence, and warm starts", {
  # vapply returns strata-by-observation; flatten directly for observation-major layout.
  binary <- as.numeric(vapply(f$strata, function(s) as.numeric(seq_len(2) == s), numeric(2)))
  calls <- list()
  solver <- function(model, params) {
    calls[[length(calls) + 1L]] <<- model
    fake_incumbent(binary)(model, params)
  }
  fit <- do.call(with_fake_solver(api$stratify_sample, solver), as)
  assert(identical(fit$stratum, f$strata), "Stratum assignment changed")
  assert(length(calls) == 2L && length(fit$history_shift) == 2L && tail(fit$history_shift, 1) == 0,
         "Repeated assignment should stabilize after two iterations")
  equal(calls[[2]]$start, complete_slacks(calls[[1]], binary), "Warm start is missing")
  assert(fit$status == "TIME_LIMIT" && fit$follower_support_ok && all(fit$follower_cell_count$support_ok),
         "Feasible limited stratification incumbent or follower support lost")
  assert(ncol(fit$centers) == 15L, "Extra balance features changed clustering distance")
  cells <- api$follower_support_requirements(f$data, f$rules, 2L, .25)
  equal(cells$minimum, fit$follower_cell_count$minimum, "Follower minimum formula differs")
  equal(cells$total, fit$follower_cell_count$total, "Follower totals differ")
  assert(all(cells$minimum == pmax(2L, floor(.25 * cells$total / 2L))), "Wrong floor-two support rule")
  empty <- do.call(with_fake_solver(api$stratify_sample, function(...) list(status = "TIME_LIMIT")),
                   c(as, list(return_model = TRUE)))
  assert_feasible(empty, complete_slacks(empty, binary))
  fail_args <- as
  fail_args$S <- 5L
  failure <- expect_error(do.call(with_fake_solver(api$stratify_sample), fail_args), "follower-count constraints are infeasible")
  assert(api$classify_design_error(failure) == "support_infeasible", "Wrong support error classification")
})
test("stratification reports no incumbent by solver status", {
  for (status in c("TIME_LIMIT", "INFEASIBLE", "INTERRUPTED")) {
    failure <- expect_error(do.call(with_fake_solver(api$stratify_sample,
      function(...) list(status = status)), as), "no feasible incumbent")
    assert(inherits(failure, "design_no_incumbent"), "Wrong public error class")
    expected <- switch(status, TIME_LIMIT = "time_limit_no_incumbent", INFEASIBLE = "solver_infeasible",
                       "solver_no_incumbent")
    assert(api$classify_design_error(failure) == expected, "Wrong no-incumbent status")
  }
})
test("homogeneity diagnostic agrees with hand calculation", {
  equal(api$within_total_ss_ratio(matrix(c(0, 2, 10, 12), ncol = 1), c(1, 1, 2, 2)),
        4 / 104, "Wrong within/total sum of squares")
  assert(is.na(api$within_total_ss_ratio(matrix(1, 4, 1), c(1, 1, 2, 2))), "Constant total should be undefined")
  assert(length(api$stratification_diagnostics(f$X, f$Z, f$data$A1, f$strata)) == 4L, "Missing homogeneity diagnostics")
})
test("simulation preset and strict rule thresholds match the final design", {
  cfg <- sim$simulation_design_config()
  equal(cfg$S, c(3L, 5L, 10L, 15L, 20L), "Wrong stratum grid")
  equal(cfg$matching$stage2_lambda, c(X_a1 = 3, X_a0 = .1, Z_a1 = 1.5, Z_a0 = .1), "Wrong matching penalties")
  equal(cfg$matching$solver, list(stage1 = 50, stage2 = 200), "Wrong work budgets")
  assert(cfg$matching$C_bal == 8 && cfg$matching$C_tar == 5, "Wrong matching caps")
  assert(cfg$stratification$lambda_tc2a == 80 && cfg$stratification$lambda_tc2b == 30 &&
         cfg$stratification$lambda_regime == 50 && cfg$stratification$time_limit == 120 &&
         cfg$stratification$size_bounds == .75, "Wrong production stratification settings")
  d <- data.frame(X1 = c(.59, .6, .59, .59), X2 = c(.59, .59, .6, .59),
                  X3 = c(.24, .25, .26, .1), Z3 = c(.19, .2, .29, .3))
  r <- sim$simulation_regime_rules(d)
  equal(r$static1, list(A1 = rep(1L, 4), A2 = rep(1L, 4)), "Wrong static1 rule")
  equal(r$static4, list(A1 = rep(0L, 4), A2 = rep(0L, 4)), "Wrong static4 rule")
  equal(r$dynamic1, list(A1 = c(1L, 0L, 0L, 1L), A2 = c(1L, 1L, 1L, 0L)), "Wrong dynamic1 thresholds")
  equal(r$dynamic2, list(A1 = c(1L, 0L, 0L, 1L), A2 = c(1L, 0L, 0L, 0L)), "Wrong dynamic2 thresholds")
})
g <- generic_fixture()
test("recipe supports arbitrary bases, regime names, and explicit regime order", {
  H2 <- cbind(g$X1, g$X2)
  built <- api$build_regime_balance_features(g$X1, H2, g$A1, g$rules)
  expected1 <- expected2 <- list()
  for (name in names(g$rules)) {
    d1 <- g$rules[[name]]$A1
    r1 <- as.integer(g$A1 == d1)
    expected1[[paste0(name, "__d1")]] <- d1
    for (v in colnames(g$X1)) expected1[[paste0(name, "__d1__", v)]] <- d1 * g$X1[, v]
    for (term in c("r1", "r1d2")) {
      multiplier <- if (term == "r1") r1 else r1 * g$rules[[name]]$A2
      expected2[[paste0(name, "__", term)]] <- multiplier
      for (v in colnames(H2)) expected2[[paste0(name, "__", term, "__", v)]] <- multiplier * H2[, v]
    }
  }
  equal(built$stage1, do.call(cbind, expected1), "Arbitrary baseline recipe differs")
  equal(built$stage2, do.call(cbind, expected2), "Arbitrary history recipe differs")
  assert(identical(dim(built$stage1), c(64L, 6L)) && identical(dim(built$stage2), c(64L, 24L)),
         "Generic recipe still assumes five covariates")
  selected <- api$build_regime_balance_features(g$X1, H2, g$A1, g$rules, regimes = "threshold")
  equal(selected$stage1, built$stage1[, 4:6, drop = FALSE], "Selected regime ignored")
  equal(selected$stage2, built$stage2[, 13:24, drop = FALSE], "Selected regime history ignored")
  reversed <- api$build_regime_balance_features(g$X1, H2, g$A1, g$rules, regimes = rev(names(g$rules)))
  equal(reversed$stage1, built$stage1[, c(4:6, 1:3)], "Selected regime order changed")
  unnamed <- api$build_regime_balance_features(unname(g$X1), unname(H2), g$A1, g$rules)
  assert(!is.null(colnames(unnamed$stage1)) && !anyDuplicated(colnames(unnamed$stage1)),
         "Unnamed numeric bases need deterministic unique output names")
  expect_error(api$build_regime_balance_features(g$X1, H2, g$A1, g$rules, regimes = "absent"))
  expect_error(api$build_regime_balance_features(g$X1, H2, g$A1, g$rules, regimes = c("early", "early")))
})
test("ambiguous generated feature names retain every value in a unique column", {
  X1 <- g$X1
  colnames(X1) <- c("d1", "baseline")
  H2 <- cbind(g$X1, g$X2)
  colnames(H2) <- c("r1", "r1d2", "biomarker", "trend", "response")
  rules <- setNames(c(g$rules, g$rules[1]), c("a", "a__d1", "a__r1"))
  built <- api$build_regime_balance_features(X1, H2, g$A1, rules)
  expected1 <- expected2 <- list()
  for (j in seq_along(rules)) {
    d1 <- rules[[j]]$A1
    r1 <- as.integer(g$A1 == d1)
    r1d2 <- r1 * rules[[j]]$A2
    expected1[[j]] <- cbind(d1, d1 * X1)
    expected2[[j]] <- cbind(r1, r1 * H2, r1d2, r1d2 * H2)
  }
  equal(unname(built$stage1), unname(do.call(cbind, expected1)), "Collision changed baseline values or order")
  equal(unname(built$stage2), unname(do.call(cbind, expected2)), "Collision changed history values or order")
  assert(identical(dim(built$stage1), c(64L, 9L)) && identical(dim(built$stage2), c(64L, 36L)),
         "Collision dropped generated columns")
  assert(!anyDuplicated(colnames(built$stage1)) && !anyDuplicated(colnames(built$stage2)),
         "Generated names collide")
  equal(api$validate_balance_features(built, 64L), built, "Generated features fail public validation")
  equal(api$build_regime_balance_features(X1, H2, g$A1, rules), built, "Collision suffixes are not deterministic")
})
test("weighted homogeneity diagnostics agree with an independent distance calculation", {
  w1 <- c(0, 7)
  w2 <- c(2, 0, 9)
  x <- scale(g$X1)
  z <- scale(g$X2)
  phi <- cbind(x %*% diag(sqrt(w1)),
                (g$A1 == 1L) * z %*% diag(sqrt(w2)),
                (g$A1 == 0L) * z %*% diag(sqrt(w2)))
  total <- sum((phi - matrix(colMeans(phi), nrow(phi), ncol(phi), byrow = TRUE))^2)
  within <- sum(vapply(unique(g$strata), function(stratum) {
    block <- phi[g$strata == stratum, , drop = FALSE]
    sum((block - matrix(colMeans(block), nrow(block), ncol(block), byrow = TRUE))^2)
  }, numeric(1)))
  weighted <- api$stratification_diagnostics(g$X1, g$X2, g$A1, g$strata, w1, w2)
  ordinary <- api$stratification_diagnostics(g$X1, g$X2, g$A1, g$strata)
  equal(unname(weighted[["phi_wss_ratio"]]), within / total, "Weighted Phi discrepancy")
  equal(weighted[-1L], ordinary[-1L], "Distance weights changed descriptive homogeneity ratios")
  assert(!isTRUE(all.equal(weighted[1L], ordinary[1L])), "Fixture does not distinguish weighted distances")
  zeros <- api$stratification_diagnostics(g$X1, g$X2, g$A1, g$strata, c(0, 0), c(0, 0, 0))
  assert(is.na(zeros[["phi_wss_ratio"]]), "Zero distance variance should be undefined")
  for (bad in list(-w1, c(1, 2, 3), c(Inf, 1)))
    expect_error(api$stratification_diagnostics(g$X1, g$X2, g$A1, g$strata, bad, w2))
})
custom <- list(stage1 = cbind(user_weight = seq_len(64), structural_zero = 0),
               stage2 = cbind(spline = g$X2[, 1]^2, duplicate_value = g$X2[, 1]^2,
                              independent_target = seq_len(64) / 64))
good_matching <- list(matched_index = g$selected, feasibility_check = list(valid = TRUE),
                       result = list(status = "TIME_LIMIT"), solver_params = list(WorkLimit = 17))
valid_partition <- list(stratum = g$strata, follower_support_ok = TRUE, path_support_ok = TRUE,
                         follower_cell_count = data.frame(count = 4))
test("generic matching forwards custom features and per-stage core controls", {
  control1 <- list(ratio = c(2, 1), lambda = c(.2, .3), time_limit = 11,
                   work_limit = 17, scale_X = FALSE, cap1 = 77, cap2 = 78, diagnose = FALSE)
  first <- capture_dependency(api$run_stage_one_matching, "match_stage_one",
    list(X1 = g$X1, A1 = g$A1, features = custom$stage1, control = control1), good_matching)
  equal(first$arguments$X, g$X1, "Baseline matrix changed")
  equal(first$arguments$balance_extra, custom$stage1, "User baseline features changed")
  for (name in names(control1)) equal(first$arguments[[name]], control1[[name]], paste("Control lost:", name))
  control2 <- list(ratios = list(stage1 = c(2, 1), stage2_a1 = c(3, 1), stage2_a0 = c(1, 2)),
                   lambda3X = .7, lambda4X = .8, lambda3Z = .9, lambda4Z = 1.1,
                   lambda_extra_a1 = 4, lambda_extra_a0 = 6, C_bal = 77, C_tar = 78,
                   target_X1_mean = c(3, 4), target_X2_a1_mean = c(5, 6, 7),
                   target_X2_a0_mean = c(8, 9, 10), time_limit = 12, work_limit = 18)
  second <- capture_dependency(api$run_stage_two_matching, "match_stage_two",
    list(X1 = g$X1, X2 = g$X2, A1 = g$A1, A2 = g$A2, idx1 = g$selected,
         features = custom, control = control2), good_matching)
  equal(second$output$index, g$selected, "Adapter changed original row indices")
  equal(second$arguments$index1, g$selected[g$A1[g$selected] == 1], "Wrong retained A1=1 branch")
  equal(second$arguments$index3, g$selected[g$A1[g$selected] == 0], "Wrong retained A1=0 branch")
  equal(second$arguments$balance_extra_stage1, custom$stage1, "Baseline features changed")
  equal(second$arguments$balance_extra_stage2, custom$stage2, "Follow-up features changed")
  for (name in names(control2)) equal(second$arguments[[name]], control2[[name]], paste("Control lost:", name))
})
test("generic defaults preserve core defaults without production settings", {
  first <- capture_dependency(api$run_stage_one_matching, "match_stage_one",
    list(g$X1, g$A1), good_matching)$arguments
  second <- capture_dependency(api$run_stage_two_matching, "match_stage_two",
    list(g$X1, g$X2, g$A1, g$A2, g$selected), good_matching)$arguments
  strata <- capture_dependency(api$run_stratification, "stratify_sample",
    list(X1 = g$X1, X2 = g$X2, A1 = g$A1, A2 = g$A2, S = 2L), valid_partition)$arguments
  assert(is.null(first$balance_extra) && is.null(second$balance_extra_stage1) &&
           is.null(second$balance_extra_stage2) && is.null(strata$balance_extra_stage1) &&
           is.null(strata$balance_extra_stage2) && is.null(strata$regime_rules),
         "Default workflow generated regime features or rules")
  for (pair in list(list(first, api$match_stage_one), list(second, api$match_stage_two),
                   list(strata, api$stratify_sample))) {
    for (name in intersect(names(pair[[1]]), c("work_limit", "log_file", "time_limit", "C_bal", "C_tar",
        "cap1", "cap2", "lambda3X", "lambda4X", "lambda3Z", "lambda4Z", "lambda_tc2a", "lambda_tc2b", "lambda_regime")))
      equal(pair[[1]][[name]], eval(formals(pair[[2]])[[name]]), paste("Simulation default leaked:", name))
  }
})
test("stratification forwards arbitrary rules, features, weights, and stopping controls", {
  control <- list(w_X1 = c(2, 3), w_X2 = c(4, 5, 6), ratio_stage1 = c(2, 1),
                   ratio_stage2_a1 = c(3, 1), ratio_stage2_a0 = c(1, 2),
                   max_iter = 7L, tol = .004, time_limit = 19, lambda_tc2a = 13,
                   lambda_tc2b = 14, lambda_regime = 15, cumulative_history = FALSE,
                   size_bounds = c(.6, 1.4), b_fol_min = .2, b_cell_min = .5, verbose = FALSE)
  call <- capture_dependency(api$run_stratification, "stratify_sample",
    list(X1 = g$X1, X2 = g$X2, A1 = g$A1, A2 = g$A2, rules = g$rules,
         features = custom, S = 2L, control = control, seed = 91L), valid_partition)
  equal(call$arguments$regime_rules, g$rules, "Custom regime names changed")
  equal(call$arguments$balance_extra_stage1, custom$stage1, "Stage-one features changed")
  equal(call$arguments$balance_extra_stage2, custom$stage2, "Stage-two features changed")
  for (name in names(control)) equal(call$arguments[[name]], control[[name]], paste("Control lost:", name))
  equal(call$output$homogeneity,
        api$stratification_diagnostics(g$X1, g$X2, g$A1, g$strata, control$w_X1, control$w_X2),
        "Diagnostics ignored configured weights")
})
test("generic adapters reject malformed inputs before reaching their cores", {
  reached <- 0L
  forbidden <- function(...) { reached <<- reached + 1L; stop("Core must not run") }
  first <- with_bindings(api$run_stage_one_matching, list(match_stage_one = forbidden))
  second <- with_bindings(api$run_stage_two_matching, list(match_stage_two = forbidden))
  strata <- with_bindings(api$run_stratification, list(stratify_sample = forbidden))
  for (bad in list(matrix("a", 64, 2), matrix(Inf, 64, 2), g$X1[-1, , drop = FALSE],
                    data.frame(age_basis = 1:64, invalid = letters[rep(1, 64)])))
    expect_error(first(bad, g$A1))
  for (bad in list(c(NA, g$A1[-1]), c(.5, g$A1[-1]), rep("1", 64), g$A1[-1],
                    matrix(g$A1, ncol = 1), factor(g$A1))) expect_error(first(g$X1, bad))
  for (bad in list(matrix(1, 63, 1), matrix(NA_real_, 64, 1), matrix("a", 64, 1), list(x = 1:64)))
    expect_error(first(g$X1, g$A1, features = bad))
  for (bad in list(list(typo = 1), list(time_limit = 1, time_limit = 2), list(1),
                    list(X = g$X1), list(A1 = g$A1), list(balance_extra = custom$stage1)))
    expect_error(first(g$X1, g$A1, control = bad))
  for (bad in list(c(1, 1), c(1, 2.5), c(1, NA), -1L, 65L))
    expect_error(second(g$X1, g$X2, g$A1, g$A2, bad))
  for (bad in list(list(stage1 = matrix(1, 63, 1)), list(unknown = custom$stage1),
                    list(stage1 = custom$stage1, stage1 = custom$stage1), custom$stage1))
    expect_error(second(g$X1, g$X2, g$A1, g$A2, g$selected, features = bad))
  for (bad in list(list(index1 = 1L), list(balance_extra_stage2 = custom$stage2), list(A2 = g$A2)))
    expect_error(second(g$X1, g$X2, g$A1, g$A2, g$selected, control = bad))
  broken <- g$rules
  broken$early$A2 <- broken$early$A2[-1]
  nameless <- unname(g$rules)
  duplicates <- setNames(g$rules, c("same", "same"))
  missing <- g$rules
  missing$early$A2 <- NULL
  for (bad in list(broken, nameless, duplicates, missing))
    expect_error(strata(g$X1, g$X2, g$A1, g$A2, rules = bad, S = 2L))
  for (bad in list(list(S = 3L), list(regime_rules = g$rules), list(X1 = g$X1),
                    list(balance_extra_stage1 = custom$stage1), list(max_iter = 2L, max_iter = 3L),
                    list(typo = 1), list(2)))
    expect_error(strata(g$X1, g$X2, g$A1, g$A2, S = 2L, control = bad))
  assert(reached == 0L, "Malformed inputs reached a core function")
})
test("feature builder rejects ambiguous names and invalid decision vectors", {
  for (names in list(c("", "valid"), c("repeat", "repeat"), c(NA_character_, "valid"))) {
    bad <- g$X1
    colnames(bad) <- names
    expect_error(api$build_regime_balance_features(bad, cbind(g$X1, g$X2), g$A1, g$rules))
  }
  bad <- g$rules
  bad$early$A1[1] <- .5
  expect_error(api$build_regime_balance_features(g$X1, cbind(g$X1, g$X2), g$A1, bad))
  bad <- setNames(g$rules, c("", "threshold"))
  expect_error(api$build_regime_balance_features(g$X1, cbind(g$X1, g$X2), g$A1, bad))
})
test("matching record validation rejects unchecked, invalid, or nonnested selections", {
  valid <- list(index = f$selected, diagnostic = list(feasibility_check = list(valid = TRUE)))
  for (index in list(c(1L, 1L), c(-1L, 2L), c(1, 1.5), c(1, NA), 65L)) {
    invalid <- valid
    invalid$index <- index
    expect_error(api$validate_matching_result(invalid, 64), "Invalid or unchecked incumbent")
  }
  invalid <- valid
  invalid$diagnostic$feasibility_check$valid <- FALSE
  expect_error(api$validate_matching_result(invalid, 64), "Invalid or unchecked incumbent")
  expect_error(api$validate_matching_result(valid, 64, allowed = 1:4), "Invalid or unchecked incumbent")
  empty <- valid
  empty$index <- integer()
  assert(api$matching_result_record(empty, 64, elapsed = 0)$status == "empty_matching", "Empty matching misclassified")
  expect_error(api$run_stage_two_matching(g$X1, g$X2, g$A1, g$A2, which(g$A1 == 1)), "Empty first-stage branch")
})
test("stratification adapter rejects incomplete or unsupported partitions", {
  arguments <- list(g$X1, g$X2, g$A1, g$A2, g$rules, custom, 2L)
  invalid <- rep(list(valid_partition), 6L)
  invalid[[1]]$stratum <- 1L
  invalid[[2]]$stratum[1] <- NA_integer_
  invalid[[3]]$stratum[] <- 1L
  invalid[[4]]$follower_support_ok <- FALSE
  invalid[[5]]$path_support_ok <- FALSE
  invalid[[6]]$follower_cell_count <- NULL
  for (fit in invalid)
    expect_error(capture_dependency(api$run_stratification, "stratify_sample", arguments, fit),
                 "support/assignment validation")
})
test("combined runner preserves custom features and subsets every row-aligned input", {
  kept1 <- c(2L, 5L, 17L, 33L, 40L, 50L, 60L, 64L)
  kept2 <- c(50L, 5L, 60L, 33L)
  recorded <- list()
  controls <- list(stage_one = list(time_limit = 8, ratio = c(1, 1)),
                   stage_two = list(time_limit = 9, ratios = list(stage1 = c(1, 1),
                     stage2_a1 = c(1, 1), stage2_a0 = c(1, 1))))
  strata_control <- list(time_limit = 10, ratio_stage1 = c(1, 1),
                         ratio_stage2_a1 = c(1, 1), ratio_stage2_a0 = c(1, 1))
  run <- with_bindings(api$run_sequential_design, list(
    build_regime_balance_features = function(...) stop("Runner must not generate features"),
    run_stage_one_matching = function(X1, A1, features = NULL, control = list()) {
      equal(X1, g$X1, "Stage-one baseline changed")
      equal(A1, g$A1, "Stage-one treatment changed")
      equal(features, custom$stage1, "Stage-one features changed")
      equal(control, controls$stage_one, "Stage-one settings changed")
      list(index = kept1)
    },
    run_stage_two_matching = function(X1, X2, A1, A2, idx1, features = NULL, control = list()) {
      equal(idx1, kept1, "Stage-one indices were not forwarded")
      equal(features, custom, "Stage-two features changed")
      equal(control, controls$stage_two, "Stage-two settings changed")
      list(index = kept2)
    },
    run_stratification = function(X1, X2, A1, A2, rules = NULL, features = NULL, S, control = list(), seed = 1L) {
      recorded[[length(recorded) + 1L]] <<- list(X1 = X1, X2 = X2, A1 = A1, A2 = A2,
        rules = rules, features = features, S = S, seed = seed, control = control)
      list(stratum = rep_len(seq_len(S), nrow(X1)))
    }))
  result <- run(g$X1, g$X2, g$A1, g$A2, rules = g$rules, S = c(2L, 3L),
                features = custom, matching = controls, stratification = strata_control, seed = 91L)
  equal(result$matched_index, kept2, "Final row order changed")
  assert(identical(names(result$partitions), c("2", "3")) && length(recorded) == 2L, "Wrong strata requested")
  for (record in recorded) {
    equal(record$X1, g$X1[kept2, , drop = FALSE], "Baseline not row-aligned")
    equal(record$X2, g$X2[kept2, , drop = FALSE], "Follow-up not row-aligned")
    equal(record$A1, g$A1[kept2], "A1 not row-aligned")
    equal(record$A2, g$A2[kept2], "A2 not row-aligned")
    equal(record$rules, lapply(g$rules, function(rule) lapply(rule, `[`, kept2)), "Rules not row-aligned")
    equal(record$features, lapply(custom, function(x) x[kept2, , drop = FALSE]), "Features not row-aligned")
    assert(record$seed == 91L && identical(record$control, strata_control), "Stratification settings not forwarded")
  }
  expect_error(run(g$X1, g$X2, g$A1, g$A2, S = c(2L, 2L)))
})
test("combined controls propagate ratios and baseline targets before matching", {
  selected <- list(stage_one = list(ratio = c(2, 1)),
                    stage_two = list(ratios = list(stage1 = c(4, 2), stage2_a1 = c(3, 1), stage2_a0 = c(1, 2))))
  controls <- api$resolve_design_controls(selected, list())
  equal(controls$stratification$ratio_stage1, c(4, 2), "First-stage ratio not inherited")
  equal(controls$stratification$ratio_stage2_a1, c(3, 1), "A1=1 ratio not inherited")
  equal(controls$stratification$ratio_stage2_a0, c(1, 2), "A1=0 ratio not inherited")
  inherited <- api$resolve_design_controls(list(stage_one = list(ratio = c(2, 1))), list())
  equal(inherited$matching$stage_two$ratios$stage1, c(2, 1), "Matching ratios drifted")
  inherited_target <- api$resolve_design_controls(
    list(stage_one = list(target_X1_mean = c(3, 4))), list())
  equal(inherited_target$matching$stage_two$target_X1_mean, c(3, 4), "Baseline target not inherited")
  overridden_target <- api$resolve_design_controls(
    list(stage_one = list(target_X1_mean = c(3, 4)),
         stage_two = list(target_X1_mean = c(5, 6))), list())
  equal(overridden_target$matching$stage_two$target_X1_mean, c(5, 6), "Explicit target override lost")
  null_inherited <- api$resolve_design_controls(list(stage_one = list(target_X1_mean = NULL)), list())
  assert("target_X1_mean" %in% names(null_inherited$matching$stage_two) &&
           is.null(null_inherited$matching$stage_two$target_X1_mean), "Explicit NULL target not inherited")
  null_override <- api$resolve_design_controls(
    list(stage_one = list(target_X1_mean = c(3, 4)), stage_two = list(target_X1_mean = NULL)), list())
  assert("target_X1_mean" %in% names(null_override$matching$stage_two) &&
           is.null(null_override$matching$stage_two$target_X1_mean), "Explicit NULL override lost")
  reached <- 0L
  run <- with_bindings(api$run_sequential_design, list(run_stage_one_matching = function(...) {
    reached <<- reached + 1L
    stop("Matching must not run")
  }))
  mismatch <- selected
  mismatch$stage_two$ratios$stage1 <- c(1, 1)
  expect_error(run(g$X1, g$X2, g$A1, g$A2, S = 2L, matching = mismatch))
  expect_error(run(g$X1, g$X2, g$A1, g$A2, S = 2L, matching = selected,
                   stratification = list(ratio_stage2_a1 = c(1, 1))))
  expect_error(run(g$X1, g$X2, g$A1, g$A2, S = 2L,
                   matching = list(stage_two = list(typo = 1))))
  expect_error(run(g$X1, g$X2, g$A1, g$A2, S = 2L,
                   stratification = list(regime_rules = g$rules)))
  assert(reached == 0L, "Invalid combined controls reached matching")
})
test("combined runner supports rules without generated features and rules=NULL", {
  run <- with_bindings(api$run_sequential_design, list(
    build_regime_balance_features = function(...) stop("Runner must not generate features"),
    run_stage_one_matching = function(X1, A1, features = NULL, control = list()) {
      assert(is.null(features), "Implicit stage-one features")
      list(index = seq_len(nrow(X1)))
    },
    run_stage_two_matching = function(X1, X2, A1, A2, idx1, features = NULL, control = list()) {
      assert(is.null(features) || all(vapply(features, is.null, logical(1))), "Implicit stage-two features")
      list(index = idx1)
    },
    run_stratification = function(X1, X2, A1, A2, rules = NULL, features = NULL, S, control = list(), seed = 1L) {
      assert(is.null(features) || all(vapply(features, is.null, logical(1))), "Implicit stratification features")
      list(stratum = g$strata, rules = rules)
    }))
  for (rules in list(NULL, g$rules)) {
    result <- run(g$X1, g$X2, g$A1, g$A2, rules = rules, S = 2L)
    equal(result$partitions[["2"]]$rules, rules, "Rules were generated or dropped")
  }
})
test("generic workflow executes both matching stages and stratification on a 2/3 basis", {
  scope <- new.env(parent = api)
  for (name in c("run_sequential_design", "run_stage_one_matching", "run_stage_two_matching", "run_stratification")) {
    fn <- api[[name]]
    environment(fn) <- scope
    assign(name, fn, envir = scope)
  }
  scope$match_stage_one <- with_fake_solver(api$match_stage_one, fake_incumbent(rep(1, 64)))
  scope$match_stage_two <- with_fake_solver(api$match_stage_two, fake_incumbent(rep(1, 64)))
  binary <- as.numeric(vapply(g$strata, function(s) as.numeric(seq_len(2) == s), numeric(2)))
  scope$stratify_sample <- with_fake_solver(api$stratify_sample, fake_incumbent(binary))
  controls <- list(stage_one = list(cap1 = 1000, cap2 = 1000, diagnose = FALSE),
                    stage_two = list(C_bal = 1000, C_tar = 1000))
  for (rules in list(NULL, g$rules)) {
    result <- scope$run_sequential_design(g$X1, g$X2, g$A1, g$A2, rules = rules,
      features = custom, S = 2L, matching = controls,
      stratification = list(max_iter = 4L, kmeans_nstart = 2L, verbose = FALSE))
    equal(result$matched_index, seq_len(64), "Generic workflow changed selected rows")
    equal(result$partitions[["2"]]$stratum, g$strata, "Generic workflow changed assignments")
    assert(result$stage_one$diagnostic$feasibility_check$valid &&
             result$stage_two$diagnostic$feasibility_check$valid, "Generic matching did not validate incumbents")
    assert(length(result$partitions[["2"]]$solver$history_shift) == 2L,
           "Generic stratification lost convergence stopping")
  }
})
assert(initial_gurobi_loaded || !"gurobi" %in% loadedNamespaces(),
       "Portable checks unexpectedly loaded the Gurobi namespace")
cat("All portable checks passed. No real Gurobi solve was run.\n")
