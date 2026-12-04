#!/usr/bin/env Rscript
# Portable, independent mathematical checks for the K-decision implementations.
# R + Matrix only: the injected solvers below enumerate tiny choices or verify
# supplied incumbents. These tests do not establish real Gurobi performance.
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests")
assert(requireNamespace("Matrix", quietly = TRUE), "Matrix is required")
gurobi_before <- "gurobi" %in% loadedNamespaces()
api <- load_module(module_dir)
count_tests <- 0L
test <- function(name, code) {
  force(code)
  count_tests <<- count_tests + 1L
  cat("PASS:", name, "\n")
}

long_fixture <- function(K = 3L, per_path = 16L) {
  paths <- as.matrix(expand.grid(rep(list(0:1), K)))
  A <- paths[rep(seq_len(nrow(paths)), each = per_path), , drop = FALSE]
  storage.mode(A) <- "integer"
  colnames(A) <- paste0("A", seq_len(K))
  h <- rep(seq_len(per_path), nrow(paths))
  widths <- rep(c(2L, 3L, 1L, 4L), length.out = K)
  X <- lapply(seq_len(K), function(k) {
    out <- vapply(seq_len(widths[k]), function(j)
      sin(h / (j + k)) + h * j / (11 + k), numeric(length(h)))
    colnames(out) <- paste0("time", k, "_basis", seq_len(widths[k]))
    out
  })
  extra <- lapply(seq_len(K), function(k)
    cbind(curved = (h / per_path)^k, structural_zero = 0))
  d <- cbind(h %% 2L, ((h - 1L) %/% 2L) %% 2L,
             ((h %% 2L) + ((h - 1L) %/% 2L) %% 2L) %% 2L)
  if (K > 3L) d <- cbind(d, matrix(1L, length(h), K - 3L))
  rules <- list(always_one = matrix(1L, nrow(A), K),
                dynamic = d[, seq_len(K), drop = FALSE])
  list(X = X, A = A, extra = extra, rules = rules, h = h,
       strata = as.integer(1L + (h > per_path / 2L)))
}

# This reference uses only the supplied observations, never prepared branch masks,
# feature matrices, or model metadata coefficients.
ref_branches <- function(A, k) {
  if (k == 1L) return(setNames(list(rep(TRUE, nrow(A))), "root"))
  keys <- apply(A[, seq_len(k - 1L), drop = FALSE], 1L, paste0, collapse = "")
  setNames(lapply(sort(unique(keys), decreasing = TRUE), function(key) keys == key), sort(unique(keys), decreasing = TRUE))
}
ref_scale <- function(x, enabled = TRUE) {
  if (!enabled || !ncol(x)) return(x)
  deviations <- apply(x, 2L, stats::sd)
  deviations[!is.finite(deviations) | deviations == 0] <- 1
  sweep(sweep(x, 2L, colMeans(x), "-"), 2L, deviations, "/")
}
ref_balance <- function(f, k, scale = TRUE, cumulative = TRUE) {
  history <- if (cumulative) seq_len(k) else k
  cbind(do.call(cbind, lapply(f$X[history], ref_scale, enabled = scale)),
        ref_scale(f$extra[[k]], scale))
}
ref_targets <- function(f, selected, k) {
  lapply(ref_branches(f$A, k), function(mask)
    colMeans(f$X[[k]][intersect(which(mask), selected), , drop = FALSE]))
}
ref_phi <- function(f, weights = lapply(f$X, function(x) rep(1, ncol(x)))) {
  do.call(cbind, lapply(seq_along(f$X), function(k) {
    x <- sweep(ref_scale(f$X[[k]]), 2L, sqrt(weights[[k]]), "*")
    do.call(cbind, lapply(ref_branches(f$A, k), function(mask) x * mask))
  }))
}

# Canonicalize models modulo continuous-variable permutation, row permutation,
# signs of absolute-value rows, positive equality rescaling, and redundant hard
# bounds. This compares the whole feasible polytope and objective, not a sampled
# set of incumbents. Binary upper bounds are intersected with their implicit 1.
model_signature <- function(model) {
  B <- which(model$vtype == "B")
  C <- which(model$vtype == "C")
  mat <- as.matrix(model$A)
  fmt <- function(x) paste(format(round(as.numeric(x), 10), scientific = TRUE,
                                  trim = TRUE, digits = 13), collapse = ",")
  canonical_sign <- function(v) {
    nz <- which(abs(v) > 1e-12)
    if (length(nz) && v[nz[1]] < 0) -v else v
  }
  used <- integer()
  slacks <- vapply(C, function(j) {
    rows <- which(mat[, j] != 0)
    assert(length(rows) == 2L && all(mat[rows, j] == -1) &&
             all(model$sense[rows] == "<") && all(model$rhs[rows] == 0),
           "Equivalence oracle expects a pair of independent discrepancy rows")
    assert(all(abs(mat[rows[1], B] + mat[rows[2], B]) < 1e-10),
           "Slack rows are not opposite inequalities")
    assert(all(mat[rows, setdiff(C, j), drop = FALSE] == 0),
           "Slack is coupled to another continuous variable")
    used <<- c(used, rows)
    paste(fmt(canonical_sign(mat[rows[1], B])), fmt(c(model$lb[j], model$ub[j], model$obj[j])), sep = ":")
  }, character(1))
  hard <- list()
  for (r in setdiff(seq_len(nrow(mat)), used)) {
    v <- mat[r, B]
    rhs <- model$rhs[r]
    relation <- model$sense[r]
    if (relation == ">") { v <- -v; rhs <- -rhs; relation <- "<" }
    nz <- which(abs(v) > 1e-12)
    norm <- if (length(nz)) abs(v[nz[1]]) else 1
    v <- v / norm; rhs <- rhs / norm
    if (relation == "=" && length(nz) && v[nz[1]] < 0) { v <- -v; rhs <- -rhs }
    key <- paste(relation, fmt(v), sep = ":")
    if (is.null(hard[[key]])) hard[[key]] <- rhs
    else if (relation == "<") hard[[key]] <- min(hard[[key]], rhs)
    else equal(hard[[key]], rhs, "Conflicting duplicate equality")
  }
  list(objective = model$modelsense, binary_obj = unname(model$obj[B]),
       binary_lb = unname(pmax(model$lb[B], 0)), binary_ub = unname(pmin(model$ub[B], 1)),
       slacks = sort(slacks), hard = sort(vapply(names(hard), function(key)
         paste(key, fmt(hard[[key]]), sep = ":"), character(1))))
}

# Matching row oracle: independently reconstruct each manuscript family and
# require every expected row/slack, not merely the rows a builder advertises.
audit_match <- function(bundle, f, k, ratios, selected, scale = TRUE,
                        lambda_balance = .3, lambda_target = .3,
                        C_bal = 1000, C_tar = 1000) {
  m <- bundle$model
  n <- nrow(f$A)
  assert(inherits(m$A, "sparseMatrix"), "Matching model is not sparse")
  expected <- list()
  for (j in seq_len(k)) for (b in names(ref_branches(f$A, j))) {
    mask <- ref_branches(f$A, j)[[b]]
    history <- ref_balance(f, j, scale)
    rho <- ratios[j, 2] / ratios[j, 1]
    for (p in seq_len(ncol(history))) expected[[length(expected) + 1L]] <- list(
      w = mask * (rho * f$A[, j] - (1 - f$A[, j])) * history[, p],
      cap = C_bal, penalty = lambda_balance)
    target <- bundle$targets[[j]][[b]]
    x <- f$X[[j]]
    residual <- sweep(x, 2L, target, "-")
    if (scale) {
      sd <- apply(x, 2L, stats::sd); sd[!is.finite(sd) | sd == 0] <- 1
      residual <- sweep(residual, 2L, sd, "/")
    }
    for (p in seq_len(ncol(x))) expected[[length(expected) + 1L]] <- list(
      w = mask * residual[, p], cap = C_tar, penalty = lambda_target)
  }
  # Build an independent compact reference model from absolute-value vectors.
  q <- length(expected)
  nr <- sum(vapply(seq_len(k), function(j) length(ref_branches(f$A, j)), integer(1)))
  a <- matrix(0, 2L * q + nr, n + q)
  for (j in seq_len(q)) {
    a[2L * j - 1L, seq_len(n)] <- expected[[j]]$w
    a[2L * j, seq_len(n)] <- -expected[[j]]$w
    a[c(2L * j - 1L, 2L * j), n + j] <- -1
  }
  r <- 2L * q
  for (j in seq_len(k)) for (mask in ref_branches(f$A, j)) {
    r <- r + 1L
    a[r, seq_len(n)] <- mask * (ratios[j, 2] * f$A[, j] - ratios[j, 1] * (1 - f$A[, j]))
  }
  reference <- list(A = a, obj = c(rep(1, n), -vapply(expected, `[[`, numeric(1), "penalty")),
    modelsense = "max", rhs = rep(0, nrow(a)), sense = c(rep("<", 2L * q), rep("=", nr)),
    vtype = c(rep("B", n), rep("C", q)), lb = rep(0, n + q),
    ub = c(as.numeric(seq_len(n) %in% selected), vapply(expected, `[[`, numeric(1), "cap")))
  equal(model_signature(m), model_signature(reference), "Matching equations/objective disagree with independent construction")
  invisible(TRUE)
}

f <- long_fixture()
ratios <- matrix(c(2, 1, 1, 2, 3, 2), nrow = 3, byrow = TRUE)

test("K=1,2,3 preparation preserves arbitrary bases, original scaling, and observed prefixes", {
  for (K in 1:3) {
    ff <- long_fixture(K)
    w <- lapply(ff$X, function(x) seq_len(ncol(x)))
    d <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra,
      rules = ff$rules, ratios = ratios[seq_len(K), , drop = FALSE], weights = w)
    assert(d$n == nrow(ff$A) && d$K == K, "Prepared dimensions differ")
    equal(unname(d$A), unname(ff$A), "Treatment order changed")
    for (k in seq_len(K)) {
      equal(unname(d$balance[[k]]), unname(ref_balance(ff, k)), "History balance formula differs")
      equal(d$branches[[k]], ref_branches(ff$A, k), "Observed prefix masks differ")
    }
    equal(unname(d$Phi), unname(ref_phi(ff, w)), "Distance embedding formula differs")
    d0 <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra,
      cumulative_history = FALSE)
    for (k in seq_len(K)) equal(unname(d0$balance[[k]]),
      unname(ref_balance(ff, k, cumulative = FALSE)), "Current-only option includes earlier histories")
  }
})

test("matching K=1,2,3 equations retain every earlier constraint under unequal ratios", {
  d <- api$prepare_longitudinal_design(f$X, f$A, balance_features = f$extra, ratios = ratios)
  targets <- vector("list", 3L)
  selected <- seq_len(d$n)
  for (k in 1:3) {
    targets[[k]] <- ref_targets(f, selected, k)
    bundle <- api$build_longitudinal_match_model(d, k, selected, targets,
      lambda_balance = .3, lambda_target = .3, C_bal = 1000, C_tar = 1000)
    audit_match(bundle, f, k, ratios, selected)
    selected <- which(f$h <= 16L - 2L * k)
  }
})

test("K=1 matching is exactly equivalent to the existing one-stage core", {
  ff <- long_fixture(1L)
  d <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra, ratios = matrix(c(2, 1), 1L))
  targets <- list(ref_targets(ff, seq_len(d$n), 1L))
  newer <- api$build_longitudinal_match_model(d, 1L, seq_len(d$n), targets,
    lambda_balance = .3, lambda_target = .7, C_bal = 100, C_tar = 200)$model
  older <- api$match_stage_one(ff$X[[1]], ff$A[, 1], lambda = c(.3, .7), ratio = c(2, 1),
    target_X1_mean = colMeans(ff$X[[1]]), cap1 = 100, cap2 = 200,
    balance_extra = ff$extra[[1]], return_model = TRUE)
  equal(model_signature(newer), model_signature(older), "K=1 model is not equivalent to old core")
})

test("K=2 matching has exactly the old core constraints and objective with explicit targets", {
  ff <- long_fixture(2L)
  selected <- which(ff$h <= 12L)
  rr <- ratios[1:2, , drop = FALSE]
  d <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra, ratios = rr)
  targets <- list(ref_targets(ff, seq_len(d$n), 1L), ref_targets(ff, selected, 2L))
  newer <- api$build_longitudinal_match_model(d, 2L, selected, targets,
    lambda_balance = .3, lambda_target = .3, C_bal = 100, C_tar = 200)$model
  older <- api$match_stage_two(ff$X[[1]], ff$X[[2]], ff$A[, 1], ff$A[, 2],
    index1 = intersect(selected, which(ff$A[, 1] == 1)),
    index3 = intersect(selected, which(ff$A[, 1] == 0)),
    target_X1_mean = targets[[1]]$root, target_X2_a1_mean = targets[[2]][["1"]],
    target_X2_a0_mean = targets[[2]][["0"]],
    ratios = list(stage1 = rr[1, ], stage2_a1 = rr[2, ], stage2_a0 = rr[2, ]),
    lambda1 = .3, lambda2 = .3, lambda3X = .3, lambda4X = .3, lambda3Z = .3, lambda4Z = .3,
    lambda_extra_a1 = .3, lambda_extra_a0 = .3, C_bal = 100, C_tar = 200,
    balance_extra_stage1 = ff$extra[[1]], balance_extra_stage2 = ff$extra[[2]], return_model = TRUE)
  equal(model_signature(newer), model_signature(older), "K=2 model is not equivalent to old core")
})

# A separately enumerated reference stratification model. Only raw input data,
# chosen centers, and equation parameters enter; builder metadata is not used.
reference_strata <- function(f, S, centers, ratios, weights = lapply(f$X, function(x) rep(1, ncol(x))),
    lambda_balance = 5, lambda_ratio = 5, lambda_regime = 10,
    b_fol_min = .25, b_cell_min = .75, C_rat = 1, C_reg_count = 5, size_bounds = .75) {
  n <- nrow(f$A); K <- ncol(f$A); nb <- n * S
  rows <- list(); senses <- character(); bounds <- numeric()
  obj <- as.vector(t(vapply(seq_len(S), function(s)
    rowSums((ref_phi(f, weights) - matrix(centers[s, ], n, ncol(centers), byrow = TRUE))^2), numeric(n))))
  # vapply above returns n by S; transpose gives observation-major storage.
  lb <- numeric(nb); ub <- rep(1, nb)
  push <- function(v, relation, rhs) {
    rows[[length(rows) + 1L]] <<- v; senses <<- c(senses, relation); bounds <<- c(bounds, rhs)
  }
  z <- function(w, s) {
    out <- numeric(nb); out[(seq_len(n) - 1L) * S + s] <- w; out
  }
  pair <- function(w, s, penalty, cap) {
    j <- length(obj) + 1L
    obj <<- c(obj, penalty); lb <<- c(lb, 0); ub <<- c(ub, cap)
    for (sign in c(1, -1)) {
      v <- numeric(j); v[seq_len(nb)] <- sign * z(w, s); v[j] <- -1
      push(v, "<", 0)
    }
  }
  for (i in seq_len(n)) {
    v <- numeric(nb); v[(i - 1L) * S + seq_len(S)] <- 1; push(v, "=", 1)
  }
  for (s in seq_len(S)) push(z(rep(1, n), s), ">", max(1, floor(size_bounds[1] * n / S)))
  for (k in seq_len(K)) for (mask in ref_branches(f$A, k)) {
    history <- ref_balance(f, k)
    ww <- c(unlist(weights[seq_len(k)], use.names = FALSE), rep(1, ncol(f$extra[[k]])))
    for (s in seq_len(S)) {
      push(z(as.numeric(mask), s), ">", max(1, floor(b_cell_min * sum(mask) / S)))
      pair(mask * (f$A[, k] - ratios[k, 1] / sum(ratios[k, ])), s, lambda_ratio, C_rat)
      for (j in seq_len(ncol(history))) pair(mask *
        (ratios[k, 2] / ratios[k, 1] * f$A[, k] - (1 - f$A[, k])) *
        history[, j] * sqrt(ww[j]), s, lambda_balance, Inf)
    }
  }
  for (rule in f$rules) {
    full <- rowSums(f$A == rule) == K
    prob <- apply(vapply(seq_len(K), function(k)
      ifelse(rule[, k] == 1, ratios[k, 1] / sum(ratios[k, ]), ratios[k, 2] / sum(ratios[k, ])),
      numeric(n)), 1L, prod)
    W <- as.numeric(full) / prob
    for (k in seq_len(K)) for (mask in ref_branches(f$A, k)) {
      prefix <- if (k == 1L) rep(TRUE, n) else
        rowSums(f$A[, seq_len(k - 1L), drop = FALSE] == rule[, seq_len(k - 1L), drop = FALSE]) == k - 1L
      if (!any(mask & prefix)) next
      followers <- mask & full
      for (s in seq_len(S)) push(z(as.numeric(followers), s), ">",
        max(2L, floor(b_fol_min * sum(followers) / S)))
    }
    for (s in seq_len(S)) pair(W - mean(W), s, lambda_regime, C_reg_count)
  }
  a <- matrix(0, length(rows), length(obj))
  for (r in seq_along(rows)) a[r, seq_along(rows[[r]])] <- rows[[r]]
  list(A = a, obj = obj, modelsense = "min", rhs = bounds, sense = senses,
       vtype = c(rep("B", nb), rep("C", length(obj) - nb)), lb = lb, ub = ub)
}

test("K=1,2,3 stratification matches independently enumerated equations and weighted distances", {
  for (K in 1:3) {
    ff <- long_fixture(K); rr <- ratios[seq_len(K), , drop = FALSE]
    weights <- lapply(ff$X, function(x) seq_len(ncol(x)))
    d <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra,
      ratios = rr, rules = ff$rules, weights = weights)
    centers <- t(vapply(1:2, function(s) colMeans(d$Phi[ff$strata == s, , drop = FALSE]), numeric(ncol(d$Phi))))
    bundle <- api$build_longitudinal_strata_model(d, 2L, centers, C_rat = 100, C_reg_count = 100)
    expected <- reference_strata(ff, 2L, centers, rr, weights, C_rat = 100, C_reg_count = 100)
    assert(inherits(bundle$model$A, "sparseMatrix"), "Stratification matrix is not sparse")
    # Distance costs can differ at rounding scale after a matrix multiplication.
    actual_signature <- model_signature(bundle$model); expected_signature <- model_signature(expected)
    equal(actual_signature, expected_signature, "Stratification equations/objective differ from independent reference")
    assignment <- as.numeric(vapply(ff$strata, function(s) as.numeric(1:2 == s), numeric(2)))
    assert_feasible(bundle$model, complete_slacks(bundle$model, assignment))
  }
})

test("K=2 stratification is exactly equivalent to the existing core at fixed centers", {
  ff <- long_fixture(2L); rr <- ratios[1:2, , drop = FALSE]
  weights <- list(c(2, 3), c(4, 1, 2))
  d <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra,
    ratios = rr, rules = ff$rules, weights = weights)
  centers <- t(vapply(1:2, function(s) colMeans(d$Phi[ff$strata == s, , drop = FALSE]), numeric(ncol(d$Phi))))
  newer <- api$build_longitudinal_strata_model(d, 2L, centers, C_rat = 100, C_reg_count = 100)$model
  rules_old <- lapply(ff$rules, function(rule) list(A1 = rule[, 1], A2 = rule[, 2]))
  old_fun <- with_fake_solver(with_bindings(api$stratify_sample, list(kmeans = function(...) list(centers = centers))))
  older <- old_fun(ff$X[[1]], ff$X[[2]], ff$A[, 1], ff$A[, 2], regime_rules = rules_old,
    S = 2L, w_X1 = weights[[1]], w_X2 = weights[[2]],
    ratio_stage1 = rr[1, ], ratio_stage2_a1 = rr[2, ], ratio_stage2_a0 = rr[2, ],
    balance_extra_stage1 = ff$extra[[1]], balance_extra_stage2 = ff$extra[[2]],
    C_rat = 100, C_reg_count = 100, verbose = FALSE, return_model = TRUE)
  equal(model_signature(newer), model_signature(older), "K=2 stratification differs from old core")
})

test("full-path inverse reference weights and prefix-relevant follower cells are explicit", {
  d <- api$prepare_longitudinal_design(f$X, f$A, rules = f$rules, ratios = ratios)
  centers <- rbind(colMeans(d$Phi), colMeans(d$Phi))
  bundle <- api$build_longitudinal_strata_model(d, 2L, centers, C_rat = 100, C_reg_count = 100)
  for (g in names(f$rules)) {
    rule <- f$rules[[g]]
    full <- rowSums(rule == f$A) == 3L
    probability <- apply(vapply(1:3, function(k) ifelse(rule[, k] == 1,
      ratios[k, 1] / sum(ratios[k, ]), ratios[k, 2] / sum(ratios[k, ])), numeric(nrow(f$A))), 1L, prod)
    equal(bundle$metadata$regime_weights[, g], as.numeric(full) / probability,
          "Reference weight is not full-path product probability")
    actual <- Filter(function(cell) cell$regime == g, bundle$metadata$follower_specs)
    expected_keys <- character()
    for (k in 1:3) for (b in names(ref_branches(f$A, k))) {
      mask <- ref_branches(f$A, k)[[b]]
      prefix <- if (k == 1L) rep(TRUE, nrow(f$A)) else
        rowSums(rule[, seq_len(k - 1L), drop = FALSE] == f$A[, seq_len(k - 1L), drop = FALSE]) == k - 1L
      if (any(mask & prefix)) expected_keys <- c(expected_keys, paste(k, b, sep = "/"))
    }
    equal(sort(vapply(actual, function(cell) paste(cell$stage, cell$branch, sep = "/"), character(1))),
          sort(expected_keys), "Relevant follower cells were omitted or invented")
    for (cell in actual) {
      mask <- ref_branches(f$A, cell$stage)[[cell$branch]] & full
      equal(cell$mask, mask, "Follower cell uses partial rather than complete adherence")
      assert(cell$minimum == max(2L, floor(.25 * sum(mask) / 2L)), "Wrong follower minimum")
    }
  }
})

test("prefix adherence with zero full-path followers fails before any solver call", {
  bad <- f$rules$dynamic
  affected <- f$A[, 1] == 0 & f$A[, 2] == 0
  bad[affected, 3] <- 1L - f$A[affected, 3]
  called <- FALSE
  err <- expect_error(api$stratify_longitudinal(f$X, f$A, rules = list(trap = bad), S = 2L,
    solver = function(...) { called <<- TRUE; stop("solver unexpectedly called") }, verbose = FALSE))
  assert(!called, "Insufficient support reached solver")
  assert(grepl("trap/k3/00", conditionMessage(err), fixed = TRUE) &&
           grepl("total=0", conditionMessage(err), fixed = TRUE),
         "The zero-full-follower but prefix-relevant branch was not diagnosed")
})

test("unobserved prefixes create no phantom cells and rules=NULL adds no regime variables", {
  keep <- !(f$A[, 1] == 0 & f$A[, 2] == 0)
  ff <- f; ff$A <- f$A[keep, , drop = FALSE]
  ff$X <- lapply(f$X, function(x) x[keep, , drop = FALSE]); ff$extra <- lapply(f$extra, function(x) x[keep, , drop = FALSE])
  d <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra)
  assert(!"00" %in% names(d$branches[[3]]), "Unobserved branch was materialized")
  b <- api$build_longitudinal_strata_model(d, 2L, rbind(colMeans(d$Phi), colMeans(d$Phi)), C_rat = 100)
  assert(!any(b$metadata$variables$type == "regime") && !length(b$metadata$follower_specs), "Implicit regimes were created")
  assert(!any(b$metadata$constraints$branch == "00", na.rm = TRUE), "Phantom branch constraints were added")
})

test("sequential matching freezes entering-sample targets and forbids re-entry", {
  chosen <- lapply(c(12L, 8L, 4L), function(h) which(f$h <= h))
  calls <- list()
  solver <- function(model, params) {
    stage <- length(calls) + 1L
    calls[[stage]] <<- model
    binary <- as.numeric(seq_len(nrow(f$A)) %in% chosen[[stage]])
    x <- complete_slacks(model, binary)
    list(x = x, status = "TIME_LIMIT", objval = sum(model$obj * x), mipgap = .01)
  }
  fit <- api$match_longitudinal(f$X, f$A, balance_features = f$extra,
    C_bal = 1000, C_tar = 1000, solver = solver)
  equal(fit$matched_index, chosen[[3]], "Final original row indices differ")
  for (k in 1:3) {
    entering <- if (k == 1L) seq_len(nrow(f$A)) else chosen[[k - 1L]]
    equal(fit$targets[[k]], ref_targets(f, entering, k), "Target was not the entering-sample mean")
    equal(which(calls[[k]]$ub[seq_len(nrow(f$A))] > 0), entering, "Removed observations can re-enter")
    assert(fit$stages[[k]]$feasibility_check$valid, "Incumbent was not independently verified")
    assert(fit$stages[[k]]$diagnostics$result$status == "TIME_LIMIT", "Limited feasible result discarded")
    for (j in seq_len(k)) equal(fit$stages[[k]]$targets[[j]], fit$targets[[j]], "Earlier target drifted")
  }
  assert(!isTRUE(all.equal(fit$targets[[2]][["1"]], colMeans(f$X[[2]][chosen[[3]], , drop = FALSE]))),
         "Target-freezing fixture does not distinguish later sample means")
  d <- api$prepare_longitudinal_design(f$X, f$A)
  b <- api$build_longitudinal_match_model(d, 2L, chosen[[1]], fit$targets)
  reenter <- which(!seq_len(d$n) %in% chosen[[1]])[1]
  assert(b$model$ub[reenter] == 0, "Discarded observation lacks zero upper bound")
  malicious <- function(model, params) list(status = "OPTIMAL", x = rep(.5, length(model$obj)))
  expect_error(api$match_longitudinal(f$X, f$A, solver = malicious), "feasibility check")
  attempt <- 0L
  reentry_solver <- function(model, params) {
    attempt <<- attempt + 1L
    if (attempt == 1L) return(fake_incumbent(as.numeric(seq_len(nrow(f$A)) %in% chosen[[1]]))(model, params))
    relaxed <- model
    relaxed$ub[seq_len(nrow(f$A))] <- 1
    list(status = "TIME_LIMIT", x = complete_slacks(relaxed, rep(1, nrow(f$A))))
  }
  expect_error(api$match_longitudinal(f$X, f$A, C_bal = 1000, C_tar = 1000,
    solver = reentry_solver), "feasibility check")
  assert(attempt == 2L, "Re-entry fixture did not reach the second decision")
})

test("earlier branch constraints survive a branch disappearing from the selected sample", {
  d <- api$prepare_longitudinal_design(f$X, f$A)
  b1 <- api$build_longitudinal_match_model(d, 1L, seq_len(d$n))
  b2 <- api$build_longitudinal_match_model(d, 2L, seq_len(d$n), b1$targets)
  selected <- which(f$A[, 1] == 1L)
  b3 <- api$build_longitudinal_match_model(d, 3L, selected, b2$targets)
  assert("0" %in% b3$metadata$rows$branch[b3$metadata$rows$stage == 2L],
         "Earlier-stage constraints disappeared with a currently empty branch")
  equal(b3$targets[1:2], b2$targets[1:2], "Earlier benchmark keys changed")
  assert(setequal(names(b3$targets[[3]]), c("11", "10")), "Inactive new-stage branches got targets")
})

test("tiny K=1 exact exhaustive solve returns the independently derived optimum", {
  X <- list(matrix(c(0, 1, 7, 0, 1, 2), ncol = 1L))
  A <- matrix(c(0L, 0L, 0L, 1L, 1L, 1L), ncol = 1L)
  choices <- as.matrix(expand.grid(rep(list(0:1), 6L)))
  feasible_formula <- apply(choices, 1L, function(z)
    sum(z[A[, 1] == 1]) == sum(z[A[, 1] == 0]) &&
    sum(z * (2 * A[, 1] - 1) * X[[1]][, 1]) == 0)
  optimum <- max(rowSums(choices)[feasible_formula])
  assert(optimum == 4, "Tiny exact-solve fixture optimum changed")
  solver <- function(model, params) {
    candidates <- lapply(seq_len(nrow(choices)), function(i)
      tryCatch(complete_slacks(model, choices[i, ]), error = function(e) NULL))
    feasible <- which(!vapply(candidates, is.null, logical(1)))
    equal(feasible, which(feasible_formula), "Matrix and independent formula feasibility disagree")
    values <- vapply(candidates[feasible], function(x) sum(model$obj * x), numeric(1))
    best <- feasible[which.max(values)]
    list(x = candidates[[best]], objval = max(values), status = "OPTIMAL", mipgap = 0)
  }
  fit <- api$match_longitudinal(X, A, scale = FALSE, C_bal = 0, C_tar = 100,
    lambda_balance = 1, lambda_target = 0, solver = solver)
  assert(length(fit$matched_index) == optimum, "Algorithm missed exact enumerated optimum")
  equal(fit$matched_index, c(1L, 2L, 4L, 5L), "Unexpected exact optimum selection")
})

test("K=3 stratification checks incumbents, updates centers, and warm-starts later iterations", {
  binary <- as.numeric(vapply(f$strata, function(s) as.numeric(1:2 == s), numeric(2)))
  calls <- list()
  solver <- function(model, params) {
    calls[[length(calls) + 1L]] <<- model
    x <- complete_slacks(model, binary)
    list(x = x, status = "TIME_LIMIT", objval = sum(model$obj * x), mipgap = .02)
  }
  fit <- api$stratify_longitudinal(f$X, f$A, rules = f$rules, S = 2L,
    balance_features = f$extra, max_iter = 5L, kmeans_nstart = 2L, solver = solver)
  equal(fit$stratum, f$strata, "Injected feasible partition changed")
  assert(length(calls) == 2L && fit$iterations == 2L && fit$history_shift[2] == 0,
         "Fixed partition did not converge after center update")
  assert(!is.null(calls[[2]]$start), "Second assignment lost warm start")
  assert(all(fit$follower_cells$count >= fit$follower_cells$minimum), "Follower minima violated")
  assert(fit$follower_support_ok && fit$path_support_ok, "Reported support disagrees")
  assert(all(fit$ratio_discrepancies$discrepancy <= 1 + 1e-8), "Count discrepancy cap violated")
  phi <- ref_phi(f)
  means <- t(vapply(1:2, function(s) colMeans(phi[f$strata == s, , drop = FALSE]), numeric(ncol(phi))))
  equal(unname(fit$centers), unname(means), "Centers are not assignment means")
  for (bad in list(function(model, params) list(status = "TIME_LIMIT"),
                  function(model, params) list(status = "OPTIMAL", x = rep(.5, length(model$obj))),
                  function(model, params) list(status = "OPTIMAL", x = rep(0, length(model$obj)))))
    expect_error(api$stratify_longitudinal(f$X, f$A, rules = f$rules, S = 2L,
      kmeans_nstart = 1L, solver = bad))
})

test("iteration-budget output costs use returned centers while history keeps the assignment-solve cost", {
  binary <- as.numeric(vapply(f$strata, function(s) as.numeric(1:2 == s), numeric(2)))
  solved_model <- solved_x <- NULL
  solver <- function(model, params) {
    solved_model <<- model
    solved_x <<- complete_slacks(model, binary)
    list(x = solved_x, status = "TIME_LIMIT", objval = sum(model$obj * solved_x), mipgap = .02)
  }
  fit <- api$stratify_longitudinal(f$X, f$A, rules = f$rules, S = 2L,
    balance_features = f$extra, max_iter = 1L, kmeans_nstart = 2L, solver = solver)
  phi <- ref_phi(f)
  direct_distances <- function(centers) vapply(1:2, function(s)
    rowSums((phi - matrix(centers[s, ], nrow(phi), ncol(phi), byrow = TRUE))^2), numeric(nrow(phi)))
  final_distances <- direct_distances(fit$centers)
  assignment_distances <- direct_distances(fit$last_assignment_centers)
  final_distance <- sum(final_distances * fit$assignment)
  solved_distance <- sum(assignment_distances * fit$assignment)
  slack <- which(solved_model$vtype != "B")
  penalty <- sum(solved_model$obj[slack] * solved_x[slack])
  solved_objective <- sum(solved_model$obj * solved_x)
  assert(fit$iterations == 1L && fit$stop_reason == "max_iter", "Fixture did not stop at the iteration budget")
  assert(solved_distance > final_distance + 1e-6, "Fixture does not distinguish the old and updated centers")
  equal(unname(fit$metadata$distances), unname(final_distances), "Final distance matrix uses stale centers")
  equal(fit$distance, final_distance, "Returned distance uses stale centers")
  equal(fit$penalty, penalty, "Center update changed the slack penalty")
  equal(fit$objective, final_distance + penalty, "Returned objective does not correspond to returned centers")
  equal(unname(fit$last_assignment_distances), unname(assignment_distances), "Assignment distance matrix lost its original centers")
  equal(fit$last_assignment_objective, solved_objective, "Last assignment objective was overwritten by the center update")
  equal(fit$history$objective, solved_objective, "History no longer records the fixed-center solve cost")
  equal(fit$history$distance, solved_distance, "History distance no longer corresponds to the solve centers")
  equal(fit$history$penalty, penalty, "History changed the solve penalty")
})

test("combined K=3 workflow subsets every row-aligned input and retains original indices", {
  # Drop the same final four history patterns from every path, retaining at
  # least four full-path followers in each relevant dynamic prefix.
  keep <- which(f$h <= 12L)
  matching_calls <- 0L
  matching_solver <- function(model, params) {
    matching_calls <<- matching_calls + 1L
    fake_incumbent(as.numeric(seq_len(nrow(f$A)) %in% keep))(model, params)
  }
  # Static-rule support remains feasible after matching; the direct K=3
  # stratification test above separately exercises all dynamic prefix cells.
  strata <- 1L + as.integer(f$h[keep] > 6L)
  binary <- as.numeric(vapply(strata, function(s) as.numeric(1:2 == s), numeric(2)))
  result <- api$run_longitudinal_design(f$X, f$A, rules = f$rules["always_one"], S = 2L,
    balance_features = f$extra,
    matching = list(C_bal = 1000, C_tar = 1000, solver = matching_solver),
    stratification = list(solver = fake_incumbent(binary), kmeans_nstart = 1L, max_iter = 3L))
  equal(result$matched_index, keep, "Workflow lost original indices")
  assert(matching_calls == 3L, "Workflow did not run all matching stages")
  fit <- result$partitions[["2"]]
  equal(fit$stratum, strata, "Workflow lost partition")
  equal(unname(fit$design$A), unname(f$A[keep, , drop = FALSE]), "Treatments not subset together")
  for (k in 1:3) {
    equal(unname(fit$design$X[[k]]), unname(f$X[[k]][keep, , drop = FALSE]), "Histories not subset together")
    equal(unname(fit$design$rules$always_one[, k]), unname(f$rules$always_one[keep, k]), "Rules not subset together")
    equal(unname(tail(fit$design$balance[[k]], 1)),
      unname(tail(cbind(do.call(cbind, lapply(f$X[1:k], function(x) ref_scale(x[keep, , drop = FALSE]))),
                            ref_scale(f$extra[[k]][keep, , drop = FALSE])), 1)), "Extras not subset together")
  }
})

test("unequal stage ratios have feasible exact-count matching and stratification solutions", {
  paths <- as.matrix(expand.grid(rep(list(0:1), 3L)))
  multiplicity <- apply(paths, 1L, function(path)
    prod(vapply(1:3, function(k) ratios[k, if (path[k] == 1) 1L else 2L], numeric(1))))
  A <- paths[rep(seq_len(nrow(paths)), multiplicity), , drop = FALSE]
  X <- lapply(1:3, function(k) matrix(k, nrow(A), k))
  rules <- list(always_one = matrix(1L, nrow(A), 3L))
  matched <- api$match_longitudinal(X, A, ratios = ratios,
    solver = fake_incumbent(rep(1, nrow(A))))
  equal(matched$matched_index, seq_len(nrow(A)), "Exact ratios incorrectly discard balanced observations")
  fit <- api$stratify_longitudinal(X, A, rules = rules, S = 1L, ratios = ratios,
    C_rat = 0, C_reg_count = 0, solver = fake_incumbent(rep(1, nrow(A))), kmeans_nstart = 1L)
  equal(unname(fit$reference_probabilities), ratios[, 1] / rowSums(ratios), "Reference probabilities differ")
  assert(all(abs(fit$ratio_discrepancies$discrepancy) < 1e-8), "Exact ratio fixture has nonzero discrepancy")
  for (k in 1:3) for (mask in ref_branches(A, k))
    assert(ratios[k, 2] * sum(mask & A[, k] == 1) == ratios[k, 1] * sum(mask & A[, k] == 0),
           "Independent reference counts violate stage ratio")
})

test("stage/branch penalty vectors address the intended discrepancy variables", {
  ff <- long_fixture(2L)
  d <- api$prepare_longitudinal_design(ff$X, ff$A, balance_features = ff$extra)
  bal <- list(seq_len(ncol(d$balance[[1]])) / 10,
              list(`1` = seq_len(ncol(d$balance[[2]])), `0` = seq_len(ncol(d$balance[[2]])) + 10))
  tar <- list(c(.2, .4), list(`1` = c(1, 2, 3), `0` = c(4, 5, 6)))
  targets <- list(ref_targets(ff, seq_len(d$n), 1L), ref_targets(ff, seq_len(d$n), 2L))
  b <- api$build_longitudinal_match_model(d, 2L, seq_len(d$n), targets,
    lambda_balance = bal, lambda_target = tar)
  for (group in b$metadata$groups) {
    if (group$family == "ratio") next
    source <- if (group$family == "balance") bal else tar
    want <- if (group$stage == 1L) source[[1]] else source[[2]][[group$branch]]
    equal(unname(-b$model$obj[group$variables]), unname(want), "Matching penalty points to wrong variables")
  }
  strata <- api$build_longitudinal_strata_model(d, 2L, rbind(colMeans(d$Phi), colMeans(d$Phi)),
    lambda_balance = bal, lambda_ratio = list(.5, list(`1` = 2, `0` = 3)))
  for (cell in strata$metadata$branch_specs) {
    want <- if (cell$stage == 1L) bal[[1]] else bal[[2]][[cell$branch]]
    equal(unname(matrix(strata$model$obj[cell$balance_index], nrow = length(want))),
          unname(matrix(rep(want, 2L), nrow = length(want))), "Stratification component penalties differ")
    expected_ratio <- if (cell$stage == 1L) .5 else if (cell$branch == "1") 2 else 3
    assert(all(strata$model$obj[cell$ratio_index] == expected_ratio), "Branch ratio penalties differ")
  }
})

test("malformed histories, treatments, rules, features, ratios, and controls fail early", {
  reached <- 0L
  solver <- function(...) { reached <<- reached + 1L; stop("invalid input reached solver") }
  bad_X <- list(f$X[-1], list(f$X[[1]], f$X[[2]][-1, , drop = FALSE], f$X[[3]]),
                list(f$X[[1]], matrix(Inf, nrow(f$A), 1), f$X[[3]]))
  for (x in bad_X) expect_error(api$match_longitudinal(x, f$A, solver = solver))
  for (a in list(f$A[-1, , drop = FALSE], matrix(.5, nrow(f$A), 3L),
                 matrix(NA_real_, nrow(f$A), 3L), matrix("1", nrow(f$A), 3L)))
    expect_error(api$match_longitudinal(f$X, a, solver = solver))
  for (rr in list(c(1, 1, 1), matrix(1, 2, 2), matrix(c(1, 0), 3, 2), matrix(.5, 3, 2), matrix(Inf, 3, 2)))
    expect_error(api$match_longitudinal(f$X, f$A, ratios = rr, solver = solver))
  for (extras in list(f$extra[-1], list(f$extra[[1]], matrix(1, 2, 3), f$extra[[3]]),
                      list(f$extra[[1]], matrix(NA_real_, nrow(f$A), 1), f$extra[[3]])))
    expect_error(api$match_longitudinal(f$X, f$A, balance_features = extras, solver = solver))
  for (rules in list(unname(f$rules), setNames(f$rules, c("repeat", "repeat")),
                     list(bad = matrix(1, nrow(f$A), 2)), list(bad = matrix(.5, nrow(f$A), 3))))
    expect_error(api$stratify_longitudinal(f$X, f$A, rules = rules, S = 2L, solver = solver))
  for (control in list(list(TimeLimit = 0), list(TimeLimit = 1, WorkLimit = 1),
                       list(Threads = -1), list(OutputFlag = 2)))
    expect_error(api$match_longitudinal(f$X, f$A, solver_control = control, solver = solver))
  expect_error(api$run_longitudinal_design(f$X, f$A, S = 2L,
    matching = list(typo = 1, solver = solver)))
  assert(reached == 0L, "Malformed inputs reached a solve")
})

assert(gurobi_before || !"gurobi" %in% loadedNamespaces(), "Portable tests unexpectedly loaded Gurobi")
cat(count_tests, "longitudinal checks passed. No real Gurobi solve was run.\n")
