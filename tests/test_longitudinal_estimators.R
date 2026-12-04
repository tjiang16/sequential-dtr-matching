#!/usr/bin/env Rscript
# Independent equation-level checks. No optimization, cluster jobs or bootstrap
# simulation outputs are read or modified.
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
count_skipped <- 0L
test <- function(name, code) {
  force(code)
  count_tests <<- count_tests + 1L
  cat("PASS:", name, "\n")
}
archive_test <- function(name, path, code) {
  if (!file.exists(path)) {
    count_skipped <<- count_skipped + 1L
    cat("SKIP:", name, "(optional archival source unavailable)\n")
  } else test(name, code)
}

inference_fixture <- function(K = 3L, per_path = 64L) {
  paths <- as.matrix(expand.grid(rep(list(0:1), K)))
  A <- paths[rep(seq_len(nrow(paths)), each = per_path), , drop = FALSE]
  h <- rep(seq_len(per_path), nrow(paths))
  rules <- list(always_one = matrix(1L, nrow(A), K), dynamic =
    sapply(seq_len(K), function(k) ((h - 1L) %/% (2^(k - 1L))) %% 2L))
  if (K == 1L) rules$dynamic <- matrix(rules$dynamic, ncol = 1L)
  Y <- 2 + h / 13 + rowSums(sweep(A, 2, seq_len(K), "*")) + sin(h / 7)
  list(Y = Y, A = A, strata = ifelse(h <= per_path / 2, "low", "high"), rules = rules)
}

# Brute-force observed-cell computation from the displayed manuscript formula.
# Does not use any package weights, branch construction, or preparation helpers.
manual_eq15 <- function(Y, A, strata, rule, q) {
  n <- length(Y); K <- ncol(A)
  prefix <- apply(A == rule, 1, cumprod)
  prefix <- t(prefix)
  e_ref <- sweep(rule, 2, q, "*") + sweep(1 - rule, 2, 1 - q, "*")
  W <- t(apply((A == rule) / e_ref, 1, cumprod))
  by_h <- vapply(sort(unique(strata)), function(h) {
    z <- strata == h
    sum(W[z, K] * Y[z]) / sum(W[z, K])
  }, numeric(1))
  q_str <- matrix(NA_real_, n, K)
  keys <- lapply(seq_len(K), function(k) {
    if (k == 1L) rep("root", n) else apply(A[, seq_len(k - 1L), drop = FALSE], 1, paste0, collapse = "")
  })
  for (k in seq_len(K)) for (a in unique(keys[[k]])) for (h in unique(strata)) {
    z <- keys[[k]] == a & strata == h
    q_str[z, k] <- sum(A[z, k]) / sum(z)
  }
  remaining <- matrix(0, n, K)
  for (i in seq_len(n)) for (k in seq_len(K)) {
    v <- 1
    for (ell in k:K) v <- v * (A[i, ell] == rule[i, ell]) /
      (q_str[i, ell]^rule[i, ell] * (1 - q_str[i, ell])^(1 - rule[i, ell]))
    remaining[i, k] <- v
  }
  rows <- list()
  for (k in seq_len(K)) for (a in sort(unique(keys[[k]]), decreasing = TRUE))
    for (h in sort(unique(strata))) {
      z <- keys[[k]] == a & strata == h
      prev <- if (k == 1L) rep(1, sum(z)) else W[z, k - 1L]
      b <- prev * (Y[z] - by_h[h]) * (rule[z, k] / q[k] - (1 - rule[z, k]) / (1 - q[k]))
      M1 <- sum(remaining[z, k] * b) / sum(z)
      M2 <- sum(remaining[z, k] * b^2) / sum(z)
      V <- sum(z) / (sum(z) - 1) * max(M2 - M1^2, 0)
      contribution <- sum(z) / n * q_str[which(z)[1], k] * (1 - q_str[which(z)[1], k]) * V
      rows[[length(rows) + 1L]] <- data.frame(stage = k, branch = a, stratum = h,
        M1 = unname(M1), M2 = unname(M2), V_cell = unname(V), sigma2_contribution = unname(contribution))
    }
  rows <- do.call(rbind, rows)
  list(estimate = sum(table(strata)[names(by_h)] / n * by_h),
    matched_estimate = sum(W[, K] * Y) / sum(W[, K]),
    variance = sum(rows$sigma2_contribution) / n, cells = rows)
}

test("K=1 exact hand calculation of equations 9, 10, and 15", {
  ans <- api$estimate_hajek_longitudinal(c(1, 3, 5, 10, 20, 30),
    matrix(c(1, 1, 1, 0, 0, 0), ncol = 1), rep(1, 6), list(treat = matrix(1, 6, 1)))
  equal(ans$estimates$estimate, 3, "Follower outcome mean")
  equal(ans$cell_details$M1, 0, "First cell moment")
  equal(ans$cell_details$M2, 32 / 3, "Second cell moment")
  equal(ans$estimates$variance, 8 / 15, "Exact design variance")
  equal(ans$estimates$ci_lower, 3 - qnorm(.975) * sqrt(8 / 15), "Normal interval")
})

test("stratum-size and Hajek-denominator weights give different estimates", {
  A <- matrix(c(rep(1, 4), rep(0, 4), rep(1, 9), rep(0, 3)), ncol = 1)
  Y <- c(rep(2, 8), rep(7, 12))
  ans <- api$estimate_hajek_longitudinal(Y, A, rep(c("a", "b"), c(8, 12)),
    list(treat = matrix(1, 20, 1)), q_ref = .4)
  equal(ans$estimates$estimate, .4 * 2 + .6 * 7, "Stratum weighted mean")
  equal(ans$estimates$matched_estimate, (4 * 2 + 9 * 7) / 13, "Whole matched Hajek")
})

test("K=3 dynamic unequal reference probabilities match independent cell moments", {
  f <- inference_fixture(3)
  q <- c(.3, .6, .4)
  ans <- api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, f$rules, q_ref = q)
  for (g in names(f$rules)) {
    manual <- manual_eq15(f$Y, f$A, f$strata, f$rules[[g]], q)
    row <- ans$estimates[ans$estimates$regime == g, ]
    equal(row$estimate, unname(manual$estimate), "K3 stratified estimate")
    equal(row$matched_estimate, unname(manual$matched_estimate), "K3 matched estimate")
    equal(row$variance, unname(manual$variance), "K3 variance")
    actual <- ans$cell_details[ans$cell_details$regime == g, names(manual$cells)]
    rownames(actual) <- NULL
    equal(actual, manual$cells, "K3 all cell moment contributions")
  }
})

test("reference weights use cumulative adherence and unequal q without clipping", {
  A <- rbind(c(1, 1, 0), c(1, 0, 0), c(0, 1, 0))
  rule <- matrix(rep(c(1, 1, 0), each = 3), 3, 3)
  ans <- api$reference_weights_longitudinal(A, rule, c(.2, .7, .3))
  equal(as.numeric(ans$W[1, ]), c(5, 5 / .7, 5 / .7 / .7), "Adherent weights")
  equal(as.numeric(ans$W[2, ]), c(5, 0, 0), "Once deviated always zero")
  equal(as.numeric(ans$W[3, ]), c(0, 0, 0), "Early nonfollower")
  equal(as.numeric(ans$W_previous[1, ]), c(1, 5, 5 / .7), "Previous-stage weights")
})

legacy_simulation <- file.path(dirname(module_dir),
  "main8_ll_1000_allS_cluster/engine/matching/engine/vendor/main8_ll.R")
archive_test("all-active K=2 agrees with the frozen simulation variance implementation",
  legacy_simulation, {
  legacy_file <- legacy_simulation
  old <- new.env(parent = globalenv())
  load_definitions(legacy_file, "estimate_reference_design_variance", old)
  f <- inference_fixture(2)
  q <- c(.4, .65)
  ans <- api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, f$rules, q_ref = q)
  dat <- data.frame(Y = f$Y, A1 = f$A[, 1], A2 = f$A[, 2])
  for (g in names(f$rules)) {
    original <- old$estimate_reference_design_variance(dat, f$strata,
      f$rules[[g]][, 1], f$rules[[g]][, 2], q_ref = q)
    row <- ans$estimates[ans$estimates$regime == g, ]
    equal(row$estimate, original$EY, "Frozen K2 point estimate")
    equal(row$variance, original$Var, "Frozen K2 variance")
    equal(row$se, original$SE, "Frozen K2 standard error")
  }
})

legacy_realdata <- file.path(dirname(module_dir),
  "realdata_n010_cluster_five_aligned_augboot_20260916/vendor/realdata_v6_helpers.R")
archive_test("stopped K=2 agrees with real-data Hajek and variance implementation",
  legacy_realdata, {
  legacy_file <- legacy_realdata
  old <- new.env(parent = globalenv())
  load_definitions(legacy_file, c("reference_components", "estimate_reference_hajek"), old)
  A <- rbind(cbind(0, 0)[rep(1, 64), ], cbind(0, 1)[rep(1, 64), ], cbind(1, 0)[rep(1, 64), ])
  h <- rep(1:64, 3)
  active <- cbind(TRUE, A[, 1] == 0)
  strata <- ifelse(h <= 32, "a", "b")
  Y <- 2 + h / 13 + 3 * A[, 1] + A[, 2] + sin(h)
  d1 <- (h %% 2)
  d2 <- as.integer(h %% 4 < 2) * active[, 2]
  q <- c(.4, .65)
  rules <- list(early = cbind(1, rep(0, length(h))), dynamic = cbind(d1, d2))
  ans <- api$estimate_hajek_longitudinal(Y, A, strata, rules, q_ref = q, active = active)
  for (g in names(rules)) {
    original <- old$estimate_reference_hajek(Y, A[, 1], A[, 2], strata,
      list(d1 = rules[[g]][, 1], d2 = rules[[g]][, 2]), q)
    row <- ans$estimates[ans$estimates$regime == g, ]
    equal(row$estimate, original$estimate, "Stopped point estimate")
    equal(row$variance, original$variance, "Stopped design variance")
  }
  assert(all(ans$cell_details$branch[ans$cell_details$stage == 2] == "0"),
    "Only eligible second-stage branch has variance terms")
})

test("fully stopped root has unit weights and zero assignment variance", {
  A <- matrix(0, 5, 3)
  ans <- api$estimate_hajek_longitudinal(1:5, A, rep(1, 5),
    list(stopped = A), active = matrix(FALSE, 5, 3))
  equal(ans$estimates$estimate, 3, "All deterministic outcomes averaged")
  equal(ans$estimates$variance, 0, "No assignment randomness")
  assert(nrow(ans$cell_details) == 0, "No eligible variance cells")
})

test("Bonferroni critical value affects intervals but not estimates or variance", {
  f <- inference_fixture(1)
  a <- api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, f$rules)
  b <- api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, f$rules, multiplicity = 7)
  equal(a$estimates$estimate, b$estimates$estimate, "Same estimates")
  equal(a$estimates$variance, b$estimates$variance, "Same variance")
  equal(b$estimates$ci_upper - b$estimates$estimate,
    qnorm(1 - .05 / 14) * b$estimates$se, "Bonferroni family size")
})

test("point estimates remain available when analytic support is inadequate", {
  Y <- 1:6
  A <- matrix(c(1, 1, 1, 0, 0, 0), 6, 1)
  rule <- matrix(c(1, 0, 0, 1, 1, 1), 6, 1)
  point <- api$estimate_hajek_longitudinal(Y, A, rep(1, 6), list(g = rule), variance = FALSE)
  equal(point$estimates$estimate, 1, "Singleton point ratio is well defined")
  assert(is.na(point$estimates$variance), "No unsupported analytic variance supplied")
  expect_error(api$estimate_hajek_longitudinal(Y, A, rep(1, 6), list(g = rule)),
    "at least two full followers")
  expect_error(api$estimate_hajek_longitudinal(Y, A, rep(1, 6), list(g = 1L - A), variance = FALSE),
    "No finite positive full-follower")
})

test("global regime-relevant branches need followers in every stratum", {
  f <- inference_fixture(2)
  rule <- cbind(as.integer(f$strata == "high"), rep(1, length(f$Y)))
  point <- api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, list(g = rule), variance = FALSE)
  assert(is.finite(point$estimates$estimate), "Both stratum ratios exist")
  expect_error(api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, list(g = rule)),
    "at least two full followers")
})

test("unrelated observed branches contribute zero without requiring followers", {
  f <- inference_fixture(2)
  ans <- api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, f$rules["always_one"])
  z <- ans$cell_details$stage == 2 & ans$cell_details$branch == "0"
  assert(all(!ans$cell_details$regime_relevant_branch[z]), "Unrelated branch recognized")
  assert(all(ans$cell_details$n_full_followers[z] == 0), "No followers needed there")
  assert(all(ans$cell_details$sigma2_contribution[z] == 0), "Zero coefficient contribution")
})

test("invalid outcomes, probabilities, treatment cells and stopping masks fail explicitly", {
  f <- inference_fixture(2)
  badY <- f$Y; badY[1] <- NA_real_
  expect_error(api$prepare_longitudinal_inference(badY, f$A, f$strata, f$rules), "finite numeric")
  expect_error(api$prepare_longitudinal_inference(f$Y, f$A, f$strata, f$rules, q_ref = c(0, .5)), "in (0,1)")
  expect_error(api$prepare_longitudinal_inference(f$Y, f$A, f$strata, f$rules,
    q_ref = c(.5, .5), ratios = list(c(1, 2), c(1, 1))), "different reference")
  A <- f$A; A[, 2] <- 0
  rules <- list(g = matrix(0, nrow(A), 2))
  expect_error(api$estimate_hajek_longitudinal(f$Y, A, f$strata, rules), "both treatments")
  active <- matrix(TRUE, nrow(A), 2); active[1, 2] <- FALSE
  expect_error(api$prepare_longitudinal_inference(f$Y, A, f$strata, rules, active = active),
    "constant within each preceding")
  active <- cbind(FALSE, rep(TRUE, nrow(A)))
  expect_error(api$prepare_longitudinal_inference(f$Y, A, f$strata, rules, active = active),
    "remain FALSE")
  active <- cbind(TRUE, A[, 1] == 0)
  expect_error(api$prepare_longitudinal_inference(f$Y, A, f$strata,
    list(g = matrix(1, nrow(A), 2)), active = active), "padded with 0")
})

cat("All", count_tests, "longitudinal estimator test groups passed.\n")
if (count_skipped) cat(count_skipped, "optional archival parity groups skipped.\n")
