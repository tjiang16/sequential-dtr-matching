#!/usr/bin/env Rscript
# Candidate comparisons use real saved-design diagnostics and independently
# calculated expected values. Tiny injected incumbents never call Gurobi.
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests")
api <- load_module(module_dir)
gurobi_before <- "gurobi" %in% loadedNamespaces()
count_tests <- 0L
test <- function(name, code) {
  force(code); count_tests <<- count_tests + 1L; cat("PASS:", name, "\n")
}

# A saved result fixture with legitimate row alignment, observed rules, and
# diagnostic controls. Assignments are supplied directly because these tests
# concern candidate assessment rather than an optimizer's partition search.
saved_design <- function(X, A, labels, rules = list(one = matrix(1L, nrow(A), ncol(A))),
                         idx = seq_len(nrow(A)), extra = NULL, weights = NULL,
                         active = NULL) {
  d <- api$prepare_longitudinal_design(X, A, balance_features = extra,
    rules = rules, scale = FALSE, active = active)
  selected <- api$prepare_longitudinal_design(lapply(X, function(x) x[idx, , drop = FALSE]),
    A[idx, , drop = FALSE], balance_features = lapply(d$extra, function(x) x[idx, , drop = FALSE]),
    rules = if (is.null(d$rules)) NULL else lapply(d$rules, function(x) x[idx, , drop = FALSE]),
    ratios = d$ratios,
    active = d$active[idx, , drop = FALSE], weights = weights)
  partitions <- lapply(labels, function(ss) list(stratum = as.integer(ss), design = selected,
    b_fol_min = .25, b_cell_min = .5, size_bounds = .5, C_rat = 1, C_reg_count = 100,
    status = "TIME_LIMIT", stop_reason = "max_iter", iterations = 1L,
    history = data.frame(iteration = 1L, status = "TIME_LIMIT", objective = 9,
      distance = 8, penalty = 1, center_shift = 1, gap = .05, runtime = .01)))
  list(matched_index = as.integer(idx), matching = list(targets = NULL, stages = list()),
       partitions = partitions, input = d, control = list(S = as.integer(names(labels))))
}

plateau_fixture <- function() {
  x <- rep(c(0, 10, 20), each = 4L)
  A <- matrix(rep(0:1, each = 12L), ncol = 1L)
  labels <- list(`1` = rep(1L, 24L), `2` = rep(c(rep(1L, 4L), rep(2L, 8L)), 2L),
    `3` = rep(rep(1:3, each = 4L), 2L),
    `4` = rep(c(1L, 1L, 2L, 2L, rep(3L, 4L), rep(4L, 4L)), 2L))
  saved_design(list(cbind(x = rep(x, 2L))), A, labels)
}

subset_candidates <- function(fit, S) {
  fit$partitions <- fit$partitions[as.character(S)]
  fit$control$S <- as.integer(S)
  if (!is.null(fit$candidate_status)) fit$candidate_status <- fit$candidate_status[
    fit$candidate_status$S %in% S, , drop = FALSE]
  fit
}

add_failure <- function(fit, S, message = "injected candidate failure") {
  good <- as.integer(names(fit$partitions))
  fit$candidate_status <- data.frame(S = c(good, S), status = c(rep("ok", length(good)), "error"),
    error_class = c(rep(NA_character_, length(good)), "simpleError"),
    error_message = c(rep(NA_character_, length(good)), message),
    warnings = rep("", length(good) + 1L),
    solver_status = c(rep("TIME_LIMIT", length(good)), NA_character_))
  fit$control$S <- c(good, S)
  fit
}

row_for <- function(comparison, S) comparison$summary[comparison$summary$S == S, , drop = FALSE]
no_recommendation <- function(comparison) {
  is.null(comparison$recommendation$S) || length(comparison$recommendation$S) == 0L ||
    all(is.na(comparison$recommendation$S))
}

workflow_fixture <- function() {
  h <- rep(1:16, 2L)
  list(X = list(cbind(x = h)), A = matrix(rep(0:1, each = 16L), ncol = 1L),
       rules = list(one = matrix(1L, 32L, 1L)))
}

workflow_run <- function(fail_S = 3L, candidates = c(2L, 3L, 4L), mode = "continue") {
  f <- workflow_fixture(); calls <- new.env(parent = emptyenv())
  calls$matching <- 0L; calls$stratification <- integer()
  match_solver <- function(model, params) {
    calls$matching <- calls$matching + 1L
    fake_incumbent(rep(1, 32L))(model, params)
  }
  strata_solver <- function(model, params) {
    S <- as.integer(sum(model$vtype == "B") / 32L)
    calls$stratification <- c(calls$stratification, S)
    if (S %in% fail_S) stop("injected candidate failure at S=", S)
    labels <- rep(rep(seq_len(S), each = 16L / S), 2L)
    binary <- as.numeric(vapply(labels, function(s) as.integer(seq_len(S) == s), integer(S)))
    fake_incumbent(binary)(model, params)
  }
  arguments <- list(X = f$X, A = f$A, rules = f$rules, S = candidates,
    matching = list(C_bal = 1000, C_tar = 1000, lambda_balance = 0,
      lambda_target = 0, solver = match_solver),
    stratification = list(max_iter = 1L, size_bounds = .5, solver = strata_solver))
  if (!is.null(mode)) arguments$on_error <- mode
  value <- tryCatch(do.call(api$run_longitudinal_design, arguments), error = identity)
  list(value = value, calls = calls)
}

test("continue mode matches once and retains later successful candidates", {
  z <- workflow_run()
  assert(!inherits(z$value, "error"), "One candidate error aborted continue mode")
  equal(z$calls$matching, 1L, "Matching reran for the candidate grid")
  equal(z$calls$stratification, c(2L, 3L, 4L), "Later candidate was skipped")
  equal(names(z$value$partitions), c("2", "4"), "Successful partitions were not retained")
  equal(z$value$candidate_status$S, c(2L, 3L, 4L), "Requested candidates disappeared")
  equal(z$value$candidate_status$status, c("ok", "error", "ok"), "Candidate statuses are incorrect")
  assert(grepl("injected candidate failure", z$value$candidate_status$error_message[2L]), "Failure reason lost")
  equal(z$value$matched_index, 1:32, "Matched sample changed after a failure")
})

test("the default remains stop-on-error and never attempts later candidates", {
  z <- workflow_run(mode = NULL)
  assert(inherits(z$value, "error"), "Default silently continued after failure")
  assert(grepl("injected candidate failure", conditionMessage(z$value)), "Original failure lost")
  equal(z$calls$matching, 1L, "Matching repeated on failure")
  equal(z$calls$stratification, c(2L, 3L), "Default mode attempted a later candidate")
})

test("an all-failed grid retains original matching and one error per candidate", {
  z <- workflow_run(fail_S = c(2L, 4L), candidates = c(2L, 4L))
  assert(!inherits(z$value, "error") && !length(z$value$partitions), "All-failed grid was lost")
  equal(z$calls$matching, 1L, "Matching repeated for failed grid")
  equal(z$value$candidate_status$S, c(2L, 4L), "Failed candidates disappeared")
  assert(all(z$value$candidate_status$status == "error"), "Failures reported successful")
  comparison <- api$compare_longitudinal_strata(z$value, homogeneity_tolerance = .01)
  equal(comparison$summary$S, c(2L, 4L), "Comparison dropped all-failed grid")
  assert(all(comparison$summary$fit_status == "error") && no_recommendation(comparison),
         "Failed candidates produced a recommendation")
})

f <- plateau_fixture()
test("saved results predating candidate-status metadata remain comparable", {
  tmp <- tempfile(fileext = ".rds")
  saveRDS(f, tmp); restored <- readRDS(tmp); unlink(tmp)
  restored$control$S <- NULL
  z <- api$compare_longitudinal_strata(restored)
  assert(inherits(z, "longitudinal_strata_comparison"), "Comparison class missing")
  equal(z$summary$S, 1:4, "Partition names did not recover the old S grid")
  assert(all(z$summary$fit_status == "ok") && all(z$summary$diagnostic_status == "ok"),
         "Old successful fits were marked failed")
  assert(no_recommendation(z), "NULL tolerance generated an automatic recommendation")
})

test("candidate table agrees with hand-derived homogeneity and follower counts", {
  z <- api$compare_longitudinal_strata(f)
  # The raw total SS is 1600; splitting off the zeros leaves raw WSS 400.
  # Standardization uses all 24 matched observations: total standardized SS=23.
  equal(z$summary$weighted_phi_ratio, c(1, 1 / 4, 0, 0), "Wrong WSS/TSS ratios")
  equal(z$summary$weighted_phi_total_ss, rep(23, 4), "Candidates changed the common geometry")
  equal(z$summary$weighted_phi_within_ss, c(23, 23 / 4, 0, 0), "Wrong WSS values")
  equal(z$summary$min_followers, c(12, 4, 4, 2), "Wrong minimum complete followers")
  equal(z$summary$min_ess, c(12, 4, 4, 2), "Wrong effective sample sizes")
  equal(z$summary$min_stratum_size, c(24, 8, 8, 4), "Wrong smallest stratum size")
  assert(all(z$summary$support_ok) && all(z$summary$admissible), "Supported candidates excluded")
})

test("weighted K-stage Phi ratio agrees with an independent matrix calculation", {
  paths <- as.matrix(expand.grid(0:1, 0:1))
  A <- paths[rep(1:4, each = 12L), , drop = FALSE]
  h <- rep(1:12, 4L); X <- list(cbind(x = h), cbind(z = h^2))
  labels <- rep(rep(1:3, each = 4L), 4L)
  fit <- saved_design(X, A, list(`3` = labels), weights = list(3, .5))
  z <- api$compare_longitudinal_strata(fit)
  x <- (h - mean(h)) / sd(h); v <- (h^2 - mean(h^2)) / sd(h^2)
  phi <- cbind(sqrt(3) * x, sqrt(.5) * v * (A[, 1] == 0L),
               sqrt(.5) * v * (A[, 1] == 1L))
  total <- sum(sweep(phi, 2L, colMeans(phi), "-")^2)
  within <- sum(vapply(split(seq_len(nrow(A)), labels), function(ii)
    sum(sweep(phi[ii, , drop = FALSE], 2L, colMeans(phi[ii, , drop = FALSE]), "-")^2), numeric(1)))
  equal(z$summary$weighted_phi_total_ss, total, "Incorrect weighted total SS")
  equal(z$summary$weighted_phi_within_ss, within, "Incorrect weighted within SS")
  equal(z$summary$weighted_phi_ratio, within / total, "Incorrect aggregate K-stage ratio")
})

test("follower and ESS filters exclude a sparse candidate before plateau assessment", {
  for (setting in list(list(min_followers = 3), list(min_ess = 3))) {
    z <- do.call(api$compare_longitudinal_strata, c(list(f, homogeneity_tolerance = .01), setting))
    assert(all(z$summary$admissible[z$summary$S < 4L]), "Supported larger cells excluded")
    assert(!row_for(z, 4)$admissible, "Sparse regime-stratum cells passed a support filter")
    assert(no_recommendation(z), "Final admissible S was automatically called a plateau")
  }
})

test("a predeclared plateau requires a larger admissible candidate", {
  z <- api$compare_longitudinal_strata(f, homogeneity_tolerance = .01)
  equal(z$recommendation$S, 3L, "Did not choose the smallest demonstrated plateau")
  for (grid in list(3L, 1:3)) {
    z <- api$compare_longitudinal_strata(subset_candidates(f, grid), homogeneity_tolerance = .01)
    assert(no_recommendation(z), "Singleton or largest candidate supplied its own plateau evidence")
  }
})

test("a failed larger candidate leaves the plateau evidence incomplete", {
  z <- api$compare_longitudinal_strata(add_failure(f, 5L), homogeneity_tolerance = .01)
  assert(nrow(z$summary) == 5L && row_for(z, 5)$fit_status == "error", "Failed row disappeared")
  assert(no_recommendation(z), "Failed later S was optimistically ignored")
  assert(any(grepl("incomplete|unavailable|failed", z$summary$plateau_status)), "Incomplete evidence was not labeled")
})

test("candidate diagnostic errors preserve the other results and the failed row", {
  broken <- f
  broken$partitions[["4"]]$design$X[[1L]][1L, 1L] <- 999
  z <- api$compare_longitudinal_strata(broken, homogeneity_tolerance = .01)
  assert(nrow(z$summary) == 4L && row_for(z, 4)$diagnostic_status == "error", "Diagnostic failure aborted or vanished")
  equal(z$summary$weighted_phi_ratio[z$summary$S < 4], c(1, .25, 0), "Good candidates corrupted")
  assert(no_recommendation(z), "Bad diagnostic row was ignored when finding a plateau")
})

test("all-zero Phi total SS is undefined and cannot support a plateau", {
  constant <- saved_design(list(cbind(x = rep(1, 24))), f$input$A,
    lapply(f$partitions, `[[`, "stratum"))
  z <- api$compare_longitudinal_strata(constant, homogeneity_tolerance = .01)
  equal(z$summary$weighted_phi_total_ss, rep(0, 4), "Constant geometry has nonzero TSS")
  assert(all(is.na(z$summary$weighted_phi_ratio)), "Undefined ratios were replaced with zero")
  assert(no_recommendation(z), "Zero-TSS candidates generated a recommendation")
})

test("SMD denominators stay fixed across all candidate strata and extra features", {
  h <- rep(1:16, 2L); A <- matrix(rep(0:1, each = 16L), ncol = 1L)
  X <- list(cbind(x = h + 2 * A[, 1], constant = 1))
  extra <- list(cbind(curved = h^2 + 200 * A[, 1]))
  idx <- which(h <= 12L)
  labels <- list(`1` = rep(1L, 24L), `2` = rep(rep(1:2, each = 6L), 2L))
  fit <- saved_design(X, A, labels, idx = idx, extra = extra)
  z <- api$compare_longitudinal_strata(fit)
  equal(z$summary$max_abs_smd_raw, rep(2 / sd(1:16), 2), "Raw SMD used a post-selection denominator")
  equal(z$summary$max_abs_smd_all, rep(200 / sd((1:16)^2), 2), "Extra-feature maximum was lost")
  assert(all(z$summary$n_smd_undefined > 0), "Constant-feature SMD disappeared")
  for (diagnostic in z$diagnostics) {
    b <- diagnostic$balance
    equal(b$reference_sd[b$feature == "X1:x"], rep(sd(1:16), sum(b$feature == "X1:x")),
      "Different strata used different reference SDs")
  }
  limited <- api$compare_longitudinal_strata(fit, reference_index = which(h <= 4L))
  equal(limited$summary$max_abs_smd_raw, rep(2 / sd(1:4), 2), "Custom reference rows were ignored")
  screened <- api$compare_longitudinal_strata(fit, max_abs_smd = 1)
  assert(all(!screened$summary$admissible), "Explicit balance filter ignored large extra-feature SMD")
})

test("unassessed regime support is explicit and cannot satisfy a follower filter", {
  no_rules <- saved_design(f$input$X, f$input$A,
    lapply(f$partitions, `[[`, "stratum"), rules = NULL)
  z <- api$compare_longitudinal_strata(no_rules, min_followers = 2, homogeneity_tolerance = .01)
  assert(all(!z$summary$follower_support_assessed), "Absent regimes were marked assessed")
  assert(all(is.na(z$summary$follower_support_ok)), "Unassessed follower support reported a pass")
  assert(!any(z$summary$admissible %in% TRUE) && no_recommendation(z), "Unknown follower support passed the filter")
})

test("outcome values and fitted outcome objects never affect comparison", {
  baseline <- api$compare_longitudinal_strata(f, homogeneity_tolerance = .01)
  altered <- f
  altered$Y <- rep(NA_real_, nrow(f$input$A))
  altered$outcome_fit <- list(predictions = "deliberately invalid outcome object")
  altered$estimates <- data.frame(S = 1:4, estimate = c(1e99, -1e99, NA, Inf))
  z <- api$compare_longitudinal_strata(altered, homogeneity_tolerance = .01)
  equal(z$summary, baseline$summary, "Outcome-dependent design assessment")
  equal(z$recommendation, baseline$recommendation, "Outcome-dependent recommendation")
})


test("nonmonotonic larger partitions are explicit and cannot masquerade as a plateau", {
  fit <- f
  # Every S=4 stratum mixes equal numbers at x=0,10,20, so its ratio is 1.
  fit$partitions[["4"]]$stratum <- rep(rep(1:4, 3L), 2L)
  z <- api$compare_longitudinal_strata(fit, homogeneity_tolerance = .3)
  equal(z$summary$weighted_phi_ratio, c(1, .25, 0, 1), "Nonmonotonic fixture was not measured correctly")
  assert(any(z$summary$nonmonotonic), "Nonmonotonic geometry was hidden")
  assert(no_recommendation(z), "Deterioration was treated as a small improvement")
  bad <- z$comparisons[z$comparisons$S == 3L & z$comparisons$larger_S == 4L, ]
  equal(bad$gain, -1, "Deterioration lost its sign")
  assert(bad$deterioration && !bad$within_tolerance, "Negative gain incorrectly passed tolerance")
})

test("irregular S spacing uses absolute ratio reductions and checks every later candidate", {
  x <- rep(0:8, each = 10L)
  A <- matrix(rep(0:1, each = 90L), ncol = 1L)
  labels <- list(`9` = rep(rep(1:9, each = 10L), 2L),
    `2` = rep(ifelse(x < 4L, 1L, 2L), 2L),
    `5` = rep(as.integer(x %/% 2L + 1L), 2L))
  fit <- saved_design(list(cbind(x = rep(x, 2L))), A, labels)
  z <- api$compare_longitudinal_strata(fit, homogeneity_tolerance = .03)
  equal(z$summary$S, c(2L, 5L, 9L), "Irregular candidate grid was not sorted numerically")
  equal(z$summary$weighted_phi_ratio, c(1 / 4, 1 / 30, 0), "Wrong irregular-grid ratios")
  later <- z$comparisons[z$comparisons$S == 5L & z$comparisons$larger_S == 9L, ]
  equal(later$gain, 1 / 30, "Gain was divided by the S increment or previous ratio")
  assert(no_recommendation(z), "Per-added-stratum slope was substituted for absolute gain")
  looser <- api$compare_longitudinal_strata(fit, homogeneity_tolerance = .22)
  # 2 -> 5 is 13/60 < .22, but 2 -> 9 is .25 > .22: checking only
  # neighboring candidates would wrongly recommend S=2.
  equal(looser$recommendation$S, 5L, "Plateau ignored a material nonadjacent improvement")
})

test("different saved Phi weights preclude a common-geometry recommendation", {
  fit <- f; fit$partitions[["4"]]$design$weights <- list(2)
  z <- api$compare_longitudinal_strata(fit, homogeneity_tolerance = .01)
  assert(all(z$summary$diagnostic_status == "ok"), "Different geometry destroyed diagnostics")
  assert(all(!z$summary$homogeneity_comparable), "Different weights were treated as comparable")
  assert(no_recommendation(z), "Incompatible geometry supplied plateau evidence")
})

test("structural constant SMDs stay visible while unknown differences cannot pass a cutoff", {
  labels <- lapply(f$partitions, `[[`, "stratum")
  equal_constant <- saved_design(list(cbind(x = f$input$X[[1]], constant = 1)), f$input$A, labels)
  z <- api$compare_longitudinal_strata(equal_constant, max_abs_smd = 0)
  assert(all(z$summary$n_smd_undefined > 0) && all(z$summary$n_smd_unassessed == 0L),
    "Equal constant features were hidden or confused with unknown imbalance")
  assert(all(z$summary$admissible), "Equal constant features blocked a satisfied balance cutoff")
  unequal_constant <- saved_design(list(cbind(x = f$input$A[, 1])), f$input$A, labels)
  z <- api$compare_longitudinal_strata(unequal_constant, max_abs_smd = 100,
    homogeneity_tolerance = .01)
  assert(all(z$summary$n_smd_unassessed > 0L), "Unstandardizable nonzero differences were treated as equal constants")
  assert(!any(z$summary$admissible %in% TRUE) && no_recommendation(z),
    "Undefined unequal-group SMDs passed an explicit balance screen")
})

test("missing reference arms and missing within-stratum arms remain unassessed or failed", {
  z <- api$compare_longitudinal_strata(f, reference_index = which(f$input$A[, 1] == 0L),
    max_abs_smd = .1, homogeneity_tolerance = .01)
  assert(all(z$summary$n_smd_unassessed > 0L), "Missing reference treatment arm disappeared")
  assert(!any(z$summary$admissible %in% TRUE) && no_recommendation(z), "Missing reference data passed balance cutoff")
  fit <- subset_candidates(f, 2L)
  fit$partitions[["2"]]$stratum <- as.integer(f$input$A[, 1] + 1L)
  z <- api$compare_longitudinal_strata(fit, max_abs_smd = 100)
  assert(z$summary$treatment_support_assessed && !z$summary$treatment_support_ok,
         "Missing stratum treatment arm reported supported")
  assert(!z$summary$admissible && z$summary$n_smd_unassessed > 0L,
         "Unavailable within-stratum SMDs disappeared")
})

test("limited feasible incumbents preserve solver status and iteration stopping", {
  fit <- workflow_run(candidates = c(2L, 4L), fail_S = integer())$value
  z <- api$compare_longitudinal_strata(fit)
  equal(z$summary$solver_status, rep("TIME_LIMIT", 2L), "Limited status was hidden")
  assert(all(z$summary$feasible_incumbent), "Accepted feasible incumbents were discarded")
  equal(z$summary$iterations, c(1L, 1L), "Iteration count was lost")
  assert(all(z$summary$stop_reason == "max_iter") && all(!z$summary$converged),
         "Iteration-budget termination was reported as convergence")
  assert(all(c("S", "status") %in% names(z$solver_history)), "Per-candidate solver history was dropped")
})

test("bad shared controls fail before matching even under continue mode", {
  ff <- workflow_fixture(); calls <- 0L
  solver <- function(model, params) { calls <<- calls + 1L; fake_incumbent(rep(1, 32))(model, params) }
  for (control in list(list(max_iter = 0), list(time_limit = NA_real_), list(b_cell_min = -1)))
    expect_error(api$run_longitudinal_design(ff$X, ff$A, ff$rules, S = c(2L, 4L),
      matching = list(solver = solver), stratification = control, on_error = "continue"))
  equal(calls, 0L, "Shared malformed controls consumed a matching solve")
})

test("shared matching errors remain fatal in continue mode", {
  ff <- workflow_fixture(); matched <- 0L; stratified <- 0L
  expect_error(api$run_longitudinal_design(ff$X, ff$A, ff$rules, S = c(2L, 4L),
    matching = list(solver = function(...) { matched <<- matched + 1L; stop("shared matching failure") }),
    stratification = list(solver = function(...) { stratified <<- stratified + 1L; stop("must not be reached") }),
    on_error = "continue"), "shared matching failure")
  equal(matched, 1L, "Shared matching failure was retried per candidate")
  equal(stratified, 0L, "Partition search ran after matching failed")
})

test("CSV export preserves failed candidates and guards existing files before writing", {
  z <- api$compare_longitudinal_strata(add_failure(f, 5L), homogeneity_tolerance = .01)
  out <- tempfile("comparison_")
  paths <- api$write_longitudinal_comparison(z, out)
  assert(all(file.exists(paths)), "Comparison export omitted a table")
  actual <- read.csv(file.path(out, "summary.csv"), stringsAsFactors = FALSE)
  equal(actual$S, z$summary$S, "CSV dropped a candidate")
  equal(actual$weighted_phi_ratio, z$summary$weighted_phi_ratio, "CSV changed numeric summaries")
  assert(actual$fit_status[actual$S == 5L] == "error", "CSV discarded failure status")
  recommendation <- read.csv(file.path(out, "recommendation.csv"), stringsAsFactors = FALSE)
  assert(is.na(recommendation$S), "CSV invented a recommendation")
  before <- tools::md5sum(paths)
  expect_error(api$write_longitudinal_comparison(z, out), "already exist")
  equal(tools::md5sum(paths), before, "Overwrite refusal changed existing files")
  api$write_longitudinal_comparison(z, out, overwrite = TRUE)
  assert(all(file.exists(paths)), "Explicit overwrite failed")
  unlink(out, recursive = TRUE)
})

test("print and summary preserve the reviewable recommendation and candidate table", {
  z <- api$compare_longitudinal_strata(f, homogeneity_tolerance = .01)
  text <- capture.output(returned <- api$print.longitudinal_strata_comparison(z))
  assert(any(grepl("Recommendation", text)) && any(grepl("3", text)), "Printed comparison hides the recommendation")
  equal(returned, z, "Print changed its input")
  s <- api$summary.longitudinal_strata_comparison(z)
  equal(s$candidates, z$summary, "Summary dropped candidate information")
  equal(s$recommendation, z$recommendation, "Summary changed the recommendation")
  equal(s$settings$homogeneity_tolerance, .01, "Summary lost predeclared tolerance")
})


test("retained-branch penalty resolution stays after selection for backward compatibility", {
  # This is a workflow dependency-boundary fixture, not a feasible matching
  # claim: an actual exact-ratio matcher cannot retain only one first-stage arm.
  # The injected selection isolates when branch-specific controls are resolved;
  # the native stratification builder then resolves their retained branches.
  paths <- as.matrix(expand.grid(0:1, 0:1))
  A <- paths[rep(1:4, each = 8L), , drop = FALSE]
  h <- rep(1:8, 4L)
  X <- list(cbind(x = h), cbind(z = h^2))
  kept <- which(A[, 1L] == 0L)
  matching_calls <- 0L; models <- list()
  match_selected <- function(...) {
    matching_calls <<- matching_calls + 1L
    list(matched_index = kept)
  }
  formals(match_selected) <- formals(api$match_longitudinal)
  build_selected <- function(...) {
    equal(A[, 1L], rep(0L, length(kept)), "Stratification did not receive selected rows")
    selected <- api$prepare_longitudinal_design(X, A, balance_features = balance_features,
      rules = rules, ratios = ratios, weights = weights, active = active)
    labels <- rep(rep(1:2, each = 4L), 2L)
    centers <- do.call(rbind, lapply(1:2, function(s)
      colMeans(selected$Phi[labels == s, , drop = FALSE])))
    model <- api$build_longitudinal_strata_model(selected, S, centers,
      lambda_balance = lambda_balance, lambda_ratio = lambda_ratio,
      C_rat = 100, C_reg_count = 100, size_bounds = .5)
    models[[length(models) + 1L]] <<- model
    list(stratum = labels, design = selected, status = "TEST_ONLY")
  }
  formals(build_selected) <- formals(api$stratify_longitudinal)
  run <- with_bindings(api$run_longitudinal_design, list(
    match_longitudinal = match_selected, stratify_longitudinal = build_selected))
  controls <- list(
    list(lambda_balance = list(2, list(`0` = c(3, 4))),
         lambda_ratio = list(5, list(`0` = 6))),
    list(lambda_balance = list(root = 2, `0` = c(3, 4)),
         lambda_ratio = list(root = 5, `0` = 6)))
  for (control in controls) {
    fit <- run(X, A, S = 2L, stratification = control, on_error = "continue")
    equal(fit$matched_index, kept, "Injected selection was not preserved")
    equal(fit$candidate_status$status, "ok", "Original-only branch was demanded during preflight")
  }
  equal(matching_calls, 2L, "Preflight blocked a retained-branch specification")
  assert(length(models) == 2L, "A retained-branch model was not built")
  for (model in models) {
    cells <- model$metadata$branch_specs
    assert(setequal(vapply(cells, `[[`, character(1), "branch"), c("root", "0")),
           "Removed branch entered the selected-data model")
    for (cell in cells) {
      expected <- if (cell$stage == 1L) 2 else c(3, 4)
      equal(cell$lambda_balance, expected, "Retained-branch balance penalties changed")
      equal(as.numeric(model$model$obj[cell$ratio_index]),
        rep(if (cell$stage == 1L) 5 else 6, 2L), "Retained-branch ratio penalties changed")
    }
  }
})

test("return_model controls cannot become successful candidates or consume matching", {
  ff <- workflow_fixture(); calls <- 0L
  solver <- function(...) { calls <<- calls + 1L; stop("model-only request reached matching") }
  for (mode in c("stop", "continue")) {
    expect_error(api$run_longitudinal_design(ff$X, ff$A, ff$rules, S = c(2L, 4L),
      matching = list(solver = solver), stratification = list(return_model = TRUE),
      on_error = mode), "return_model")
    expect_error(api$run_longitudinal_design(ff$X, ff$A, ff$rules, S = c(2L, 4L),
      matching = list(solver = solver, return_model = TRUE), on_error = mode), "return_model")
  }
  equal(calls, 0L, "Forbidden model-only controls consumed matching")
})

cat(count_tests, "longitudinal comparison groups passed.\n")
assert(gurobi_before || !"gurobi" %in% loadedNamespaces(), "Portable comparison tests loaded Gurobi")
