#!/usr/bin/env Rscript
# Appendix C.6 design extension: independent stopped-history model audits.
# Controlled feasible incumbents are used; this portable file needs no license.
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
  force(code); count_tests <<- count_tests + 1L
  cat("PASS:", name, "\n")
}

stopped_fixture <- function(K = 3L) {
  stopifnot(K %in% 2:3)
  patterns <- if (K == 2L) rbind(c(1, 0), c(0, 1), c(0, 0)) else
    rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(0, 0, 0))
  counts <- if (K == 2L) c(16L, 8L, 8L) else c(32L, 16L, 8L, 8L)
  A <- patterns[rep(seq_len(nrow(patterns)), counts), , drop = FALSE]
  n <- nrow(A)
  h <- rep(1:8, length.out = n)
  active <- matrix(TRUE, n, K)
  for (k in 2:K) active[, k] <- rowSums(A[, seq_len(k - 1L), drop = FALSE]) == 0L
  X <- lapply(seq_len(K), function(k) {
    z <- cbind(marker = as.numeric(h %% 2L), measurement = h^k)
    if (k > 1L) z[!active[, k], ] <- 0
    z
  })
  early <- matrix(0L, n, K); early[, 1] <- 1L
  tailored <- matrix(0L, n, K)
  tailored[, 1] <- h %% 2L
  tailored[, 2] <- as.integer(active[, 2] & h %% 2L == 0L)
  rules <- list(early = early, never = matrix(0L, n, K), tailored = tailored)
  strata <- 1L + as.integer(h > 4L)
  list(X = X, A = A, active = active, rules = rules, strata = strata,
       Y = 3 + h / 5 + rowSums(A), n = n, K = K)
}

test("C.6 inputs retain all histories and separately identify eligible branches", {
  for (K in 2:3) {
    f <- stopped_fixture(K)
    d <- api$prepare_longitudinal_design(f$X, f$A, rules = f$rules, active = f$active)
    expected <- lapply(seq_len(K), function(k) if (k == 1L) "root" else paste0(rep(0, k - 1L), collapse = ""))
    equal(lapply(d$eligible_branches, names), expected, "Wrong eligible branch tree")
    equal(lengths(d$branches), seq_len(K), "Stopped observed branches were discarded")
    equal(unname(d$active), unname(f$active), "Eligibility changed")
    assert(ncol(d$Phi) == sum(seq_len(K) * 2L), "Geometry lost observed stopped branches")
  }
})

test("stopped matching keeps subjects and targets without inactive assignment constraints", {
  for (K in 2:3) {
    f <- stopped_fixture(K)
    d <- api$prepare_longitudinal_design(f$X, f$A, rules = f$rules, active = f$active)
    targets <- NULL
    for (k in seq_len(K)) {
      b <- api$build_longitudinal_match_model(d, k, seq_len(f$n), targets, C_bal = 0, C_tar = 0)
      targets <- b$targets
      rows <- b$metadata$rows
      assignment_rows <- rows$family %in% c("ratio", "balance")
      for (ell in seq_len(k)) {
        expected_branch <- if (ell == 1L) "root" else paste0(rep(0, ell - 1L), collapse = "")
        assert(all(rows$branch[assignment_rows & rows$stage == ell] == expected_branch),
          "Inactive branch received ratio or treatment-balance constraints")
        equal(sort(names(targets[[ell]])), sort(names(d$branches[[ell]])), "Target branches missing")
        for (branch in names(targets[[ell]])) {
          equal(targets[[ell]][[branch]], colMeans(f$X[[ell]][d$branches[[ell]][[branch]], , drop = FALSE]),
            "Frozen contemporaneous target incorrect")
          assert(any(rows$family == "target" & rows$stage == ell & rows$branch == branch),
            "Stopped branch target preservation missing")
        }
      }
      x <- complete_slacks(b$model, rep(1, f$n))
      assert(all(x[seq_len(f$n)] == 1), "Stopped subjects forced out of selection")
    }
  }
})

test("stopped stratification uses neutral path factors and only eligible comparisons", {
  f <- stopped_fixture(3)
  ratios <- list(c(1, 3), c(2, 3), c(1, 1))
  b <- api$stratify_longitudinal(f$X, f$A, f$rules, S = 2L,
    active = f$active, ratios = ratios, return_model = TRUE, kmeans_nstart = 1L)
  q <- c(.25, .4, .5)
  for (g in names(f$rules)) {
    follows <- apply((f$A == f$rules[[g]]) | !f$active, 1L, all)
    prob <- vapply(seq_len(f$n), function(i) {
      prod(vapply(seq_len(f$K), function(k) if (!f$active[i, k]) 1 else
        if (f$rules[[g]][i, k] == 1L) q[k] else 1 - q[k], numeric(1)))
    }, numeric(1))
    equal(b$metadata$regime_weights[, g], as.numeric(follows) / prob,
      "Stopped reference weights include a spurious factor")
  }
  rows <- b$metadata$constraints
  selected <- rows$type %in% c("ratio", "balance")
  for (k in 1:3) {
    expected <- if (k == 1L) "root" else paste0(rep(0, k - 1L), collapse = "")
    assert(all(rows$branch[selected & rows$stage == k] == expected), "Inactive assignment constraint")
  }
  for (cell in b$metadata$follower_specs) {
    mask <- b$design$branches[[cell$stage]][[cell$branch]]
    assert(cell$stage == 1L || all(f$active[mask, cell$stage]),
      "Inactive nonroot branch has an artificial follower minimum")
  }
  assert(length(b$metadata$branch_specs) == 6L, "Stopped branch-size/geometry support missing")
})

test("controlled K=3 workflow retains stopped rows and propagates eligibility to inference", {
  f <- stopped_fixture(3)
  # vapply is 2 by n; vectorize its columns to obtain row-major assignments.
  binary <- as.numeric(vapply(f$strata, function(s) as.numeric(1:2 == s), numeric(2)))
  fit <- api$run_longitudinal_design(f$X, f$A, rules = f$rules, S = 2L, active = f$active,
    matching = list(C_bal = 0, C_tar = 0, solver = fake_incumbent(rep(1, f$n))),
    stratification = list(max_iter = 3L, kmeans_nstart = 1L, C_rat = 0, C_reg_count = 0,
      solver = fake_incumbent(binary)))
  equal(fit$matched_index, seq_len(f$n), "Workflow lost stopped subjects")
  equal(unname(fit$input$active), unname(f$active), "Original input eligibility not saved")
  partition <- fit$partitions[["2"]]
  assert(any(!partition$branch_count$active), "Inactive branch counts omitted")
  assert(nrow(partition$treatment_counts) == 6L, "Treatment checks include inactive cells")
  assert(partition$path_support_ok && partition$follower_support_ok, "Support diagnostics incorrect")
  a <- api$analyze_longitudinal_design(fit, f$Y, S = 2L)
  b <- api$estimate_hajek_longitudinal(f$Y, f$A, f$strata, f$rules, active = f$active)
  equal(a$estimates, b$estimates, "Saved-design inference lost C.6 eligibility")
})

test("fully stopped designs have no assignment constraints but retain root followers", {
  n <- 8L; K <- 3L
  A <- matrix(0L, n, K); active <- matrix(FALSE, n, K)
  X <- lapply(1:K, function(k) cbind(observed = seq_len(n) / k))
  rules <- list(stopped = A)
  strata <- rep(1:2, each = 4L)
  binary <- as.numeric(vapply(strata, function(s) as.numeric(1:2 == s), numeric(2)))
  fit <- api$run_longitudinal_design(X, A, rules, S = 2L, active = active,
    matching = list(C_tar = 0, solver = fake_incumbent(rep(1, n))),
    stratification = list(max_iter = 2L, kmeans_nstart = 1L, solver = fake_incumbent(binary)))
  p <- fit$partitions[["2"]]
  assert(nrow(p$treatment_counts) == 0 && nrow(p$balance_discrepancies) == 0,
    "Fully stopped design has fictitious treatment comparisons")
  assert(all(p$follower_cells$stage == 1L), "Only root full-follower safeguard is needed")
  assert(p$follower_support_ok && is.na(p$path_support_ok), "Deterministic support mislabeled")
  ans <- api$analyze_longitudinal_design(fit, seq_len(n))
  equal(ans$estimates$estimate, mean(seq_len(n)), "Deterministic mean")
  equal(ans$estimates$variance, 0, "Deterministic assignment variance")
})

test("missing candidate rules report unevaluated follower support", {
  f <- stopped_fixture(2)
  binary <- as.numeric(vapply(f$strata, function(s) as.numeric(1:2 == s), numeric(2)))
  p <- api$stratify_longitudinal(f$X, f$A, rules = NULL, S = 2L, active = f$active,
    max_iter = 2L, kmeans_nstart = 1L, solver = fake_incumbent(binary))
  assert(is.na(p$follower_support_ok) && identical(p$follower_support_status, "not_evaluated"),
    "An empty regime list must not imply verified follower support")
})

test("explicit all-active inputs reproduce full-decision mathematical models", {
  A <- as.matrix(expand.grid(A1 = 0:1, A2 = 0:1))[rep(1:4, each = 8L), ]
  X <- list(cbind(x = rep(1:8, 4L)), cbind(z = rep((1:8)^2, 4L)))
  rules <- list(g = matrix(1L, nrow(A), 2L))
  a <- api$prepare_longitudinal_design(X, A, rules = rules)
  b <- api$prepare_longitudinal_design(X, A, rules = rules, active = matrix(TRUE, nrow(A), 2L))
  equal(a, b, "Default eligibility changed the all-active design")
  x <- api$stratify_longitudinal(X, A, rules, 2L, return_model = TRUE, kmeans_nstart = 1L)
  y <- api$stratify_longitudinal(X, A, rules, 2L, return_model = TRUE,
    kmeans_nstart = 1L, active = matrix(TRUE, nrow(A), 2L))
  equal(x$model, y$model, "All-active stratification models differ")
})

test("stratification preserves caller RNG on return and error", {
  f <- stopped_fixture(2)
  set.seed(1729); before <- .Random.seed
  api$stratify_longitudinal(f$X, f$A, f$rules, S = 2L, active = f$active,
    return_model = TRUE, kmeans_nstart = 1L)
  equal(.Random.seed, before, "Model construction changed caller RNG")
  expect_error(api$stratify_longitudinal(f$X, f$A, f$rules, S = 2L, active = f$active,
    kmeans_nstart = 1L, solver = function(...) stop("deliberate error")), "deliberate error")
  equal(.Random.seed, before, "Failed solve changed caller RNG")
})

test("invalid stopping and unpadded decisions fail before any optimization", {
  f <- stopped_fixture(3)
  bad <- f$active; bad[1, 3] <- TRUE
  expect_error(api$prepare_longitudinal_design(f$X, f$A, active = bad), "remain FALSE")
  bad <- f$active; bad[which(f$A[, 1] == 0)[1], 2] <- FALSE
  bad[, 3] <- bad[, 3] & bad[, 2]
  expect_error(api$prepare_longitudinal_design(f$X, f$A, active = bad), "constant within")
  A <- f$A; A[1, 2] <- 1L
  expect_error(api$prepare_longitudinal_design(f$X, A, active = f$active), "padded with 0")
  rules <- f$rules; rules$early[1, 2] <- 1L
  expect_error(api$prepare_longitudinal_design(f$X, f$A, rules = rules, active = f$active), "padded with 0")
})

cat("All", count_tests, "stopped-decision design test groups passed.\n")
