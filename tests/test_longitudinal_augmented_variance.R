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

fixture <- function(K = 2L) {
  paths <- as.matrix(expand.grid(rep(list(0:1), K)))
  A <- paths[rep(seq_len(nrow(paths)), each = 32L), , drop = FALSE]
  h <- rep(seq_len(32), nrow(paths)); n <- nrow(A)
  rules <- list(always_one = matrix(1L, n, K), dynamic =
    matrix(as.integer(rep(h %% 4 < 2, K)), n, K))
  Y <- 1 + h / 11 + sin(h / 5) + rowSums(A)
  predictions <- lapply(rules, function(g)
    sapply(seq_len(K), function(k) .3 * h + k * cos(h / 7) + .1 * rowSums(A)))
  if (K == 1L) predictions <- lapply(predictions, matrix, ncol = 1L)
  list(Y = Y, A = A, strata = 1L + (h > 16), rules = rules,
       predictions = predictions, q_ref = seq(.3, .65, length.out = K))
}

# Direct per-unit products and explicit cell sums, independent of the generic
# module's weight, branch and cell helpers. Used only for the K=2 formula check.
manual_two_stage <- function(Y, A, strata, rule, m, q) {
  n <- length(Y)
  prefix <- cbind(rep(1, n), (A[, 1] == rule[, 1]) /
    ifelse(rule[, 1] == 1, q[1], 1 - q[1]))
  full <- prefix[, 2] * (A[, 2] == rule[, 2]) /
    ifelse(rule[, 2] == 1, q[2], 1 - q[2])
  residual <- Y - m
  rbar <- matrix(0, n, 2)
  p <- matrix(0, n, 2)
  for (s in unique(strata)) {
    ii <- strata == s
    for (k in 1:2) rbar[ii, k] <- sum(full[ii] * residual[ii, k]) / sum(full[ii])
    p[ii, 1] <- mean(A[ii, 1])
    for (a in 0:1) {
      jj <- ii & A[, 1] == a
      p[jj, 2] <- mean(A[jj, 2])
    }
  }
  tail <- matrix(0, n, 2)
  for (i in seq_len(n)) for (k in 1:2) {
    tail[i, k] <- prod(vapply(k:2, function(ell)
      (A[i, ell] == rule[i, ell]) /
        if (rule[i, ell] == 1) p[i, ell] else (1 - p[i, ell]), numeric(1L)))
  }
  terms <- list()
  for (k in 1:2) for (s in sort(unique(strata))) for (a in if (k == 1) -1 else 0:1) {
    ii <- strata == s & if (k == 1) TRUE else A[, 1] == a
    nn <- sum(ii)
    b <- prefix[ii, k] * (residual[ii, k] - rbar[ii, k]) *
      (rule[ii, k] / q[k] - (1 - rule[ii, k]) / (1 - q[k]))
    first <- sum(tail[ii, k] * b) / nn
    second <- sum(tail[ii, k] * b^2) / nn
    cell_var <- nn / (nn - 1) * max(second - first^2, 0)
    cell_p <- p[which(ii)[1], k]
    terms[[length(terms) + 1L]] <- data.frame(stage = k,
      branch = if (a == -1) "root" else as.character(a), stratum = as.character(s),
      M1 = first, M2 = second, V_cell = cell_var,
      variance_contribution = nn / n^2 * cell_p * (1 - cell_p) * cell_var)
  }
  do.call(rbind, terms)
}

test("zero working functions reproduce Hajek points and variances for K=1,2,3", {
  for (K in 1:3) {
    x <- fixture(K)
    x$predictions <- lapply(x$rules, function(g) matrix(0, length(x$Y), K))
    ans <- do.call(api$estimate_augmented_variance_longitudinal, x)
    x$predictions <- NULL
    original <- do.call(api$estimate_hajek_longitudinal, x)
    equal(ans$estimates$estimate, original$estimates$estimate, "Zero-function point")
    equal(ans$estimates$variance, original$estimates$variance, "Zero-function variance")
    equal(ans$estimates$ci_lower, original$estimates$ci_lower, "Zero-function interval")
  }
})

test("independent K2 dynamic formula uses stage residuals and one power of tail weight", {
  x <- fixture()
  ans <- do.call(api$estimate_augmented_variance_longitudinal, x)
  for (g in names(x$rules)) {
    expected <- manual_two_stage(x$Y, x$A, x$strata, x$rules[[g]],
      x$predictions[[g]], x$q_ref)
    actual <- ans$cell_details[ans$cell_details$regime == g, names(expected)]
    key <- function(z) paste(z$stage, z$branch, z$stratum)
    actual <- actual[match(key(expected), key(actual)), ]
    rownames(actual) <- rownames(expected) <- NULL
    equal(actual, expected, "Independent cell moments")
    equal(ans$estimates$variance[ans$estimates$regime == g],
      sum(expected$variance_contribution), "Variance divides sigma2 by N")
  }
  original_point <- do.call(api$estimate_augmented_longitudinal, x)
  equal(ans$estimates[names(original_point$estimates)], original_point$estimates,
    "Adding inference preserves all original point fields")
  equal(sum(ans$stage_details$variance_contribution), sum(ans$estimates$variance),
    "Stage contributions sum to the total")
})

test("stratum-stage shifts of working predictions cancel from estimate and variance", {
  x <- fixture(3)
  original <- do.call(api$estimate_augmented_variance_longitudinal, x)
  x$predictions <- lapply(x$predictions, function(m)
    m + outer(as.numeric(x$strata), c(7, -11, 2)))
  shifted <- do.call(api$estimate_augmented_variance_longitudinal, x)
  equal(shifted$estimates$estimate, original$estimates$estimate, "Shifted point")
  equal(shifted$estimates$variance, original$estimates$variance, "Shifted variance")
})

test("variance ignores arbitrary finite predictions outside complete followers", {
  x <- fixture()
  original <- do.call(api$estimate_augmented_variance_longitudinal, x)
  for (g in names(x$rules)) {
    full <- rowSums(x$A == x$rules[[g]]) == 2L
    x$predictions[[g]][!full, ] <- 1e150
  }
  altered <- do.call(api$estimate_augmented_variance_longitudinal, x)
  equal(altered$estimates$variance, original$estimates$variance, "Off-support predictions")
})

test("stopped K3 decisions contribute zero and zero functions still match Hajek", {
  x <- fixture(3)
  x$active <- matrix(TRUE, length(x$Y), 3L)
  x$active[, 2] <- x$A[, 1] == 0L
  x$active[, 3] <- x$A[, 1] == 0L & x$A[, 2] == 0L
  x$A[!x$active] <- 0L
  x$rules <- lapply(x$rules, function(g) { g[!x$active] <- 0L; g })
  x$predictions <- lapply(x$rules, function(g) matrix(0, length(x$Y), 3))
  ans <- do.call(api$estimate_augmented_variance_longitudinal, x)
  x$predictions <- NULL
  hajek <- do.call(api$estimate_hajek_longitudinal, x)
  equal(ans$estimates$variance, hajek$estimates$variance, "Stopped reduction")
  assert(all(ans$cell_details$branch[ans$cell_details$stage == 3] == "00"),
    "Stopped branches must not contribute variance cells")
})

test("enumerated one-stage randomization validates finite-sample formula scaling", {
  n <- 10L; nt <- 5L; q <- nt / n
  residual <- seq_len(n)
  m <- matrix(sin(seq_len(n)), ncol = 1)
  Y <- as.numeric(m) + residual
  subsets <- combn(n, nt)
  point <- vhat <- numeric(ncol(subsets))
  for (j in seq_len(ncol(subsets))) {
    A <- matrix(as.integer(seq_len(n) %in% subsets[, j]), ncol = 1)
    ans <- api$estimate_augmented_variance_longitudinal(Y, A, rep(1, n),
      list(treat = matrix(1, n, 1)), list(treat = m), q_ref = q)
    point[j] <- ans$estimates$estimate
    vhat[j] <- ans$estimates$variance
    observed <- residual[subsets[, j]]
    hand <- (1 - q) / (q * (n - 1)) * mean((observed - mean(observed))^2)
    equal(vhat[j], hand, "Exact one-stage formula")
  }
  exact_variance <- (1 - q) / (n * q) * var(residual)
  equal(mean((point - mean(point))^2), exact_variance, "Enumeration design variance")
  # The displayed ratio-centered plug-in estimator is consistent, not exactly
  # unbiased in a population this small. Do not alter its n/(n-1) correction.
  equal(mean(vhat) / exact_variance, n * (nt - 1) / (nt * (n - 1)),
    "Expected finite-sample ratio-centering correction")
})

test("Bonferroni changes intervals only and malformed input fails explicitly", {
  x <- fixture()
  original <- do.call(api$estimate_augmented_variance_longitudinal, x)
  adjusted <- do.call(api$estimate_augmented_variance_longitudinal,
    c(x, list(multiplicity = 7L)))
  equal(adjusted$estimates$variance, original$estimates$variance, "Multiplicity variance")
  equal(adjusted$estimates$ci_upper - adjusted$estimates$estimate,
    qnorm(1 - .05 / 14) * adjusted$estimates$se, "Bonferroni critical value")
  assert(identical(adjusted$inference$assumptions_verified, FALSE),
    "Numerical computation must not assert unverified assumptions")
  x$predictions[[1]][1, 1] <- NA_real_
  expect_error(do.call(api$estimate_augmented_variance_longitudinal, x), "finite numeric")
})
cat("Completed", count_tests, "augmented variance checks.\n")
