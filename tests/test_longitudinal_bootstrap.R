#!/usr/bin/env Rscript
# Small, actual bootstrap fits; no solver, production dataset, or long run.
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
test <- function(name, code) { force(code); count_tests <<- count_tests + 1L; cat("PASS:", name, "\n") }
make_fixture <- function(K = 3L, per_path = 24L) {
  paths <- as.matrix(expand.grid(rep(list(0:1), K)))
  A <- paths[rep(seq_len(nrow(paths)), each = per_path), , drop = FALSE]
  n <- nrow(A); h <- rep(seq_len(per_path), nrow(paths))
  strata <- rep(1:2, length.out = n)
  X <- lapply(seq_len(K), function(k) cbind(x = h / per_path + k / 10))
  rules <- list(one = matrix(1L, n, K), zero = matrix(0L, n, K))
  Y <- 1 + h / per_path + drop(A %*% seq_len(K)) + sin(h) / 10
  list(A = A, strata = strata, X = X, rules = rules, Y = Y, n = n)
}
f <- make_fixture()
p <- api$make_longitudinal_bootstrap_plan(f$A, f$strata, B = 8L, folds = 3L, seed = 42L)

# Independent full K path cell construction and counts, no prepared helper masks.
test("K=3 draws preserve every original full-path by stratum count", {
  cell <- paste(f$strata, apply(f$A, 1L, paste, collapse = ""), sep = "/")
  for (b in seq_len(p$B)) equal(unname(table(cell[p$indices[, b]])), unname(table(cell)), "Cell counts changed")
  assert(!any(c("Y", "outcome", "predictions") %in% names(p)), "Plan must not bind outcomes")
})
test("plan and folding preserve caller RNG and support list-valued A", {
  set.seed(9123); before <- .Random.seed
  p2 <- api$make_longitudinal_bootstrap_plan(as.list(as.data.frame(f$A)), f$strata,
                                           B = 8L, folds = 3L, seed = 42L)
  equal(p2, p, "Plan must be deterministic across matrix/list inputs")
  equal(.Random.seed, before, "Plan changed caller RNG")
  hplan <- api$make_longitudinal_bootstrap_plan(f$A, f$strata, B = 2L, folds = 0L)
  invisible(api$validate_longitudinal_bootstrap_plan(hplan, f$A, f$strata, folds = 0L))
  invisible(api$validate_longitudinal_bootstrap_plan(p2, as.list(as.data.frame(f$A)), f$strata))
})
test("sparse cells populate every fold when total unique subjects suffice", {
  sparse <- as.matrix(expand.grid(rep(list(0:1), 3L)))
  sf <- api$make_longitudinal_folds(sparse, folds = 5L, seed = 7L)
  assert(identical(sort(unique(sf)), 1:5), "Sparse cells left folds empty")
  assert(max(tabulate(sf)) - min(tabulate(sf)) <= 1L, "Global folds were imbalanced")
  expect_error(api$make_longitudinal_folds(f$A, f$strata, source_id = rep(1L, f$n)), "share their stratum")
})
test("source copies remain in exactly one cross-fitting fold", {
  for (b in seq_len(p$B)) {
    grouped <- split(p$fold_id[, b], p$source_id[p$indices[, b]])
    assert(all(vapply(grouped, function(z) length(unique(z)) == 1L, logical(1L))), "Subject crosses folds")
    assert(identical(sort(unique(p$fold_id[, b])), 1:3), "Fold unpopulated")
  }
})
test("plans reject changed identity, order, path, strata, folding, and cell sizes", {
  expect_error(api$validate_longitudinal_bootstrap_plan(p, f$A, f$strata,
               source_id = rev(seq_len(f$n))), "source_id")
  z <- f$A; z[1L, 1L] <- 1L
  expect_error(api$validate_longitudinal_bootstrap_plan(p, z, f$strata), "A")
  s <- f$strata; s[1L] <- 2L
  expect_error(api$validate_longitudinal_bootstrap_plan(p, f$A, s), "strata")
  expect_error(api$validate_longitudinal_bootstrap_plan(p, f$A, f$strata, folds = 4L), "folds")
  bad <- p; bad$indices[1L, 1L] <- which(f$A[, 1L] == 1L)[1L]
  expect_error(api$validate_longitudinal_bootstrap_plan(bad, f$A, f$strata), "cell sizes")
  expect_error(api$validate_longitudinal_bootstrap_plan(p, f$A, f$strata, B = 10L), "B does not match")
})
manual_hajek <- function(Y, A, strata, rules, q) {
  vapply(rules, function(rule) {
    w <- as.numeric(rowSums(A != rule) == 0L) /
      apply(ifelse(rule == 1L, matrix(q, nrow(A), ncol(A), byrow = TRUE),
                   matrix(1 - q, nrow(A), ncol(A), byrow = TRUE)), 1L, prod)
    sum(vapply(unique(strata), function(s) {
      idx <- which(strata == s); length(idx) / length(Y) * sum(w[idx] * Y[idx]) / sum(w[idx])
    }, numeric(1L)))
  }, numeric(1L))
}
q <- c(.3, .6, .4)
b <- api$bootstrap_longitudinal(f$Y, f$A, f$strata, f$rules, q_ref = q,
                                estimator = "hajek", plan = p)
test("all Hajek draws agree with independent raw-weight computation", {
  equal(b$point, manual_hajek(f$Y, f$A, f$strata, f$rules, q), "Point mismatch")
  for (i in seq_len(p$B)) {
    idx <- p$indices[, i]
    equal(b$draws[i, ], manual_hajek(f$Y[idx], f$A[idx, ], f$strata[idx],
      lapply(f$rules, function(r) r[idx, ]), q), "Draw mismatch")
  }
})
test("normal intervals use original estimate and same-draw bootstrap covariance", {
  equal(b$summary$bootstrap_se, unname(apply(b$draws, 2L, sd)), "SE mismatch")
  equal(b$covariance, cov(b$draws), "Covariance mismatch")
  equal((b$summary$ci_lower + b$summary$ci_upper) / 2, unname(b$point), "Wrong CI center")
  equal(b$summary$ci_upper, unname(b$point) + qnorm(.975) * unname(apply(b$draws, 2L, sd)), "Normal CI mismatch")
})
test("same plan pairs outcomes and contrasts preserve cross-regime covariance", {
  C <- matrix(c(1, -1), 1L, dimnames = list("difference", c("one", "zero")))
  bb <- api$bootstrap_longitudinal(f$Y + 10, f$A, f$strata, f$rules, q_ref = q,
                                  estimator = "hajek", plan = p, contrasts = C, multiplicity = 7L)
  equal(bb$draws, b$draws + 10, "Outcome pairing mismatch")
  equal(bb$plan, b$plan, "Paired plans differ")
  expected <- b$draws[, "one"] - b$draws[, "zero"]
  equal(bb$contrasts$draws[, 1L], expected, "Contrast draw mismatch")
  equal(bb$contrasts$summary$bootstrap_se, sd(expected), "Contrast variance omitted covariance")
  equal(bb$contrasts$summary$ci_upper, unname(bb$contrasts$point) +
          qnorm(1 - .05 / 14) * sd(expected), "Adjusted contrast CI mismatch")
})
test("percentile uses per-draw empirical quantiles and Bonferroni endpoints", {
  bb <- api$bootstrap_longitudinal(f$Y, f$A, f$strata, f$rules, estimator = "hajek",
                                  plan = p, ci_method = "percentile", multiplicity = 3L)
  for (j in seq_along(f$rules)) equal(c(bb$summary$ci_lower[j], bb$summary$ci_upper[j]),
    quantile(bb$draws[, j], c(.05 / 6, 1 - .05 / 6), names = FALSE, type = 7L), "Percentile mismatch")
})
test("failed replicate is retained; strict summaries are withheld; partial is explicit", {
  call_count <- 0L
  fail_one <- function(...) {
    call_count <<- call_count + 1L
    if (call_count == 3L) stop("deliberate one-draw failure")
    api$estimate_hajek_longitudinal(...)
  }
  run <- with_bindings(api$bootstrap_longitudinal, list(estimate_hajek_longitudinal = fail_one))
  strict <- run(f$Y, f$A, f$strata, f$rules, estimator = "hajek", plan = p)
  assert(strict$B_failed == 1L && strict$status[2L] == "error", "Failure lost")
  assert(grepl("deliberate", strict$errors[2L]), "Failure reason lost")
  assert(all(is.na(strict$summary$bootstrap_se)) && all(is.na(strict$summary$ci_lower)), "Strict result used partial draws")
  assert(all(is.na(strict$draws[2L, ])), "Failure row removed")
  call_count <- 0L
  partial <- run(f$Y, f$A, f$strata, f$rules, estimator = "hajek", plan = p, allow_partial = TRUE)
  assert(all(partial$summary$summary_status == "partial"), "Partial label missing")
  equal(partial$summary$bootstrap_se, unname(apply(partial$draws[-2L, ], 2L, sd)), "Wrong partial SE")
})
test("cross-fitting failures retain the original draw without resampling", {
  smallA <- matrix(c(rep(0L, 4), rep(1L, 4)), ncol = 1L)
  small <- api$make_longitudinal_bootstrap_plan(smallA, rep(1L, 8), B = 20L, folds = 6L, seed = 3L)
  assert(any(nzchar(small$fold_errors)), "Fixture did not create a fold failure")
  invisible(api$validate_longitudinal_bootstrap_plan(small, smallA, rep(1L, 8)))
  ss <- api$bootstrap_longitudinal(seq_len(8), smallA, rep(1L, 8),
    list(one = matrix(1L, 8, 1)), X = list(matrix(seq_len(8), ncol = 1L)),
    plan = small, learner = function(x, y, context) list(mean = mean(y)),
    predictor = function(model, newx, context) rep(model$mean, nrow(newx)))
  assert(all(ss$status[nzchar(small$fold_errors)] == "error"), "Fold failures discarded")
  assert(all(is.na(ss$summary$ci_lower)), "Fold failure did not withhold summary")
  equal(ss$plan$indices, small$indices, "Failed sample was replaced")
})
test("augmented refits every fold, stage and regime on every drawn dataset", {
  fitted_rows <- list(); y_vectors <- list()
  learner <- function(x, y, context) {
    fitted_rows[[length(fitted_rows) + 1L]] <<- nrow(x)
    y_vectors[[length(y_vectors) + 1L]] <<- y
    list(mean = mean(y))
  }
  predictor <- function(model, newx, context) rep(model$mean, nrow(newx))
  pp <- api$make_longitudinal_bootstrap_plan(f$A, f$strata, B = 3L, folds = 3L, seed = 42L)
  aa <- api$bootstrap_longitudinal(f$Y, f$A, f$strata, f$rules, X = f$X,
    plan = pp, learner = learner, predictor = predictor)
  assert(aa$complete, paste(aa$errors, collapse = "; "))
  assert(length(fitted_rows) == (pp$B + 1L) * 3L * 3L * 2L, "Outcome models were not all refitted")
  expected <- matrix(NA_real_, pp$B, 2L, dimnames = list(NULL, names(f$rules)))
  for (i in seq_len(pp$B)) {
    idx <- pp$indices[, i]; rr <- lapply(f$rules, function(z) z[idx, , drop = FALSE])
    fit <- api$fit_longitudinal_outcomes(lapply(f$X, function(z) z[idx, , drop = FALSE]),
      f$A[idx, ], f$Y[idx], rr, strata = f$strata[idx], fold_id = pp$fold_id[, i],
      folds = pp$folds, source_id = pp$source_id[idx], learner = learner, predictor = predictor)
    expected[i, ] <- api$estimate_augmented_longitudinal(f$Y[idx], f$A[idx, ], f$strata[idx],
      rr, fit$predictions)$estimates$estimate
  }
  equal(aa$draws, expected, "Augmented bootstrap failed to refit drawn rows")
})
test("K=1 default regression and stopped K=3 branches execute", {
  one <- make_fixture(K = 1L, per_path = 40L)
  aa <- api$bootstrap_longitudinal(one$Y, one$A, one$strata, one$rules,
    X = one$X, B = 3L, folds = 2L, seed = 123L)
  assert(aa$complete, paste(aa$errors, collapse = "; "))
  Astop <- rbind(matrix(c(1, 0, 0), 24L, 3L, byrow = TRUE),
                 matrix(c(0, 1, 0), 24L, 3L, byrow = TRUE),
                 matrix(c(0, 0, 1), 24L, 3L, byrow = TRUE),
                 matrix(c(0, 0, 0), 24L, 3L, byrow = TRUE))
  active <- cbind(TRUE, Astop[, 1] == 0, Astop[, 1] == 0 & Astop[, 2] == 0)
  n <- nrow(Astop); rules <- list(early = cbind(1, 0, 0)[rep(1, n), ], never = matrix(0L, n, 3L))
  zz <- api$bootstrap_longitudinal(seq_len(n) / n, Astop, rep(1L, n), rules,
                                  estimator = "hajek", B = 4L, active = active)
  assert(zz$complete, "Stopped-path bootstrap failed")
  bad <- active; bad[1L, 3L] <- TRUE
  expect_error(api$make_longitudinal_bootstrap_plan(Astop, B = 2L, active = bad), "remain FALSE")
})
test("numeric and contrast guards reject unrepresentable summaries", {
  x <- matrix(c(1e200, -1e200, 1e200, -1e200), 4L, dimnames = list(NULL, "a"))
  expect_error(api$longitudinal_boot_summary(c(a = 0), x, rep(TRUE, 4L), .95, 1L, "normal", FALSE), "representable")
  badC <- matrix(c(1, -1), 1L)
  expect_error(api$bootstrap_longitudinal(f$Y, f$A, f$strata, f$rules,
    estimator = "hajek", plan = p, contrasts = badC), "contrasts")
  expect_error(api$bootstrap_longitudinal(f$Y, f$A, f$strata, f$rules,
    estimator = "hajek", plan = p, B = 10L), "B does not match")
  stable <- api$longitudinal_boot_summary(c(a = 0), matrix(1:4, 4, dimnames = list(NULL, "a")),
    rep(TRUE, 4L), 1 - 1e-15, 1000000L, "normal", FALSE)
  assert(all(is.finite(stable$summary$ci_upper)), "Tail computation lost precision")
})
cat("All", count_tests, "longitudinal bootstrap test groups passed.\n")
