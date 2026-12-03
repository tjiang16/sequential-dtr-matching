# Longitudinal inputs for K binary treatment decisions. No simulation-specific
# names, decision rules, thresholds or covariate dimensions are assumed.

longitudinal_binary_matrix <- function(x, n, K, name) {
  if (is.list(x) && !is.data.frame(x)) {
    if (length(x) != K) stop(name, " must contain K decision vectors")
    cols <- lapply(seq_len(K), function(k)
      validate_binary_vector(x[[k]], n, paste0(name, " stage ", k)))
    x <- do.call(cbind, cols)
  } else if (is.data.frame(x)) {
    if (ncol(x) != K) stop(name, " must have K columns")
    cols <- lapply(seq_len(K), function(k)
      validate_binary_vector(x[[k]], n, paste0(name, " stage ", k)))
    x <- do.call(cbind, cols)
  }
  if (!is.matrix(x) || !identical(dim(x), c(as.integer(n), as.integer(K))))
    stop(name, " must be an n by K matrix or a list of K row-aligned vectors")
  for (k in seq_len(K)) validate_binary_vector(x[, k], n, paste0(name, " stage ", k))
  matrix(as.integer(x), nrow = n, ncol = K,
         dimnames = list(rownames(x), paste0("stage", seq_len(K))))
}

longitudinal_ratios <- function(ratios, K) {
  if (is.null(ratios)) ratios <- matrix(1, K, 2L)
  if (is.numeric(ratios) && is.null(dim(ratios)) && length(ratios) == 2L)
    ratios <- matrix(rep(ratios, K), nrow = K, byrow = TRUE)
  if (is.list(ratios) && !is.data.frame(ratios)) {
    if (length(ratios) != K || any(lengths(ratios) != 2L))
      stop("ratios must supply one treated:control pair per stage")
    if (!all(vapply(ratios, function(x) is.numeric(x) && !is.complex(x), logical(1))))
      stop("ratios must be numeric")
    ratios <- do.call(rbind, ratios)
  }
  if (!is.matrix(ratios) || !is.numeric(ratios) || is.complex(ratios) ||
      !identical(dim(ratios), c(as.integer(K), 2L)) || any(!is.finite(ratios)) ||
      any(ratios <= 0) || any(ratios != floor(ratios)))
    stop("ratios must be a K by 2 matrix of positive integers (treated, control)")
  totals <- rowSums(ratios)
  q <- ratios[, 1] / totals
  if (any(!is.finite(totals)) || any(q <= 0 | q >= 1)) stop("ratios are numerically invalid")
  colnames(ratios) <- c("treated", "control")
  rownames(ratios) <- paste0("stage", seq_len(K))
  ratios
}

# Appendix C.6: eligibility is predictable from observed treatment prefixes,
# constant within a prefix branch, and absorbing after it first becomes false.
# This helper is independent of the outcome/inference modules.
longitudinal_design_active <- function(A, active, branches) {
  n <- nrow(A); K <- ncol(A)
  if (is.null(active)) active <- matrix(TRUE, n, K)
  active <- longitudinal_binary_matrix(active, n, K, "active") == 1L
  if (K > 1L && any(active[, -1L, drop = FALSE] & !active[, -K, drop = FALSE]))
    stop("active must remain FALSE after a treatment decision has stopped")
  for (k in seq_len(K)) for (branch in names(branches[[k]])) {
    if (length(unique(active[branches[[k]][[branch]], k])) != 1L)
      stop("active must be constant within each preceding treatment-history branch")
  }
  if (any(A[!active] != 0L)) stop("A must be padded with 0 at inactive decisions")
  active
}

prepare_longitudinal_design <- function(X, A, balance_features = NULL, rules = NULL,
    ratios = NULL, scale = TRUE, weights = NULL, cumulative_history = TRUE,
    active = NULL) {
  if (!is.list(X) || is.data.frame(X) || !length(X))
    stop("X must be a nonempty list of covariate matrices in decision-time order")
  K <- length(X)
  X[[1]] <- design_matrix(X[[1]], "X_stage1")
  n <- nrow(X[[1]])
  X <- lapply(seq_len(K), function(k) design_matrix(X[[k]], paste0("X_stage", k), n))
  A <- longitudinal_binary_matrix(A, n, K, "A")
  branches <- vector("list", K)
  prefix <- rep("", n)
  for (k in seq_len(K)) {
    if (k == 1L) branches[[k]] <- list(root = rep(TRUE, n)) else {
      prefix <- paste0(prefix, A[, k - 1L])
      keys <- sort(unique(prefix), decreasing = TRUE)
      branches[[k]] <- stats::setNames(lapply(keys, function(key) prefix == key), keys)
    }
  }
  active <- longitudinal_design_active(A, active, branches)
  eligible_branches <- lapply(seq_len(K), function(k) {
    keep <- vapply(branches[[k]], function(mask) any(active[mask, k]), logical(1))
    branches[[k]][keep]
  })
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be TRUE or FALSE")
  if (!is.logical(cumulative_history) || length(cumulative_history) != 1L || is.na(cumulative_history))
    stop("cumulative_history must be TRUE or FALSE")
  if (is.null(balance_features)) balance_features <- rep(list(NULL), K)
  if (!is.list(balance_features) || is.data.frame(balance_features) || length(balance_features) != K)
    stop("balance_features must be NULL or a list with one matrix/NULL per stage")
  extra <- lapply(seq_len(K), function(k)
    design_matrix(balance_features[[k]], paste0("extra_stage", k), n,
                  allow_null = TRUE, allow_zero_cols = TRUE))
  if (!is.null(rules)) {
    if (!is.list(rules) || is.data.frame(rules) || !length(rules) ||
        is.null(names(rules)) || anyNA(names(rules)) ||
        any(!nzchar(trimws(names(rules)))) || anyDuplicated(names(rules)))
      stop("rules must be NULL or a list with unique nonempty regime names")
    rules <- lapply(seq_along(rules), function(g)
      longitudinal_binary_matrix(rules[[g]], n, K, paste0("Rule ", names(rules)[g]))) |>
      stats::setNames(names(rules))
    for (g in names(rules)) if (any(rules[[g]][!active] != 0L))
      stop("Rule ", g, " must be padded with 0 at inactive decisions")
  }
  ratios <- longitudinal_ratios(ratios, K)
  q <- as.numeric(ratios[, 1] / rowSums(ratios))
  if (is.null(weights)) weights <- lapply(X, function(x) rep(1, ncol(x)))
  if (!is.list(weights) || is.data.frame(weights) || length(weights) != K)
    stop("weights must be NULL or a list of K numeric component-weight vectors")
  weights <- lapply(seq_len(K), function(k) {
    w <- weights[[k]]
    if (!is.numeric(w) || is.complex(w) || !length(w) ||
        !length(w) %in% c(1L, ncol(X[[k]])) || any(!is.finite(w)) || any(w < 0))
      stop("Each weight vector must be finite, nonnegative and scalar or covariate-sized")
    rep(w, length.out = ncol(X[[k]]))
  })
  centers <- lapply(X, function(x) if (scale) colMeans(x) else rep(0, ncol(x)))
  scales <- lapply(X, function(x) {
    s <- if (scale) apply(x, 2L, stats::sd) else rep(1, ncol(x))
    s[!is.finite(s) | s == 0] <- 1
    s
  })
  X_scaled <- lapply(seq_len(K), function(k)
    sweep(sweep(X[[k]], 2L, centers[[k]], "-"), 2L, scales[[k]], "/"))
  extra_scaled <- lapply(extra, standardize_balance_features, n = n, standardize = scale)
  balance <- balance_weights <- vector("list", K)
  phi_blocks <- list()
  for (k in seq_len(K)) {
    history_stages <- if (cumulative_history) seq_len(k) else k
    balance[[k]] <- cbind(do.call(cbind, X_scaled[history_stages]), extra_scaled[[k]])
    colnames(balance[[k]]) <- make.unique(colnames(balance[[k]]), sep = "__")
    balance_weights[[k]] <- c(unlist(weights[history_stages], use.names = FALSE),
                             rep(1, ncol(extra_scaled[[k]])))
    # Retain all observed branches for geometry and target preservation.
    # Finite, prespecified placeholders after stopping are caller choices;
    # measured later covariates are not silently zeroed or discarded.
    for (key in names(branches[[k]])) {
      block <- sweep(X_scaled[[k]], 2L, sqrt(weights[[k]]), "*") * branches[[k]][[key]]
      colnames(block) <- paste0("stage", k, "__", key, "__", colnames(X[[k]]))
      phi_blocks[[length(phi_blocks) + 1L]] <- block
    }
  }
  Phi <- do.call(cbind, phi_blocks)
  colnames(Phi) <- make.unique(colnames(Phi), sep = "__")
  list(n = n, K = K, X = X, A = A, rules = rules, extra = extra,
       ratios = ratios, q = q, rho = (1 - q) / q,
       centers = centers, scales = scales, X_scaled = X_scaled,
       balance = balance, balance_weights = balance_weights, branches = branches,
       eligible_branches = eligible_branches, active = active,
       weights = weights, Phi = Phi, scale = scale, cumulative_history = cumulative_history)
}

# Optional extension of the two-stage interaction recipe. Extra basis matrices
# remain caller choices; these features are never generated by the optimizers.
build_longitudinal_balance_features <- function(X, A, rules,
    history_bases = NULL, regimes = names(rules), active = NULL) {
  design <- prepare_longitudinal_design(X, A, rules = rules, scale = FALSE, active = active)
  n <- design$n; K <- design$K
  if (is.null(history_bases)) history_bases <- lapply(seq_len(K), function(k) {
    out <- do.call(cbind, design$X[seq_len(k)])
    colnames(out) <- make.unique(colnames(out), sep = "__")
    out
  })
  if (!is.list(history_bases) || is.data.frame(history_bases) || length(history_bases) != K)
    stop("history_bases must be a list with one numeric basis per stage")
  history_bases <- lapply(seq_len(K), function(k)
    design_matrix(history_bases[[k]], paste0("basis_stage", k), n, allow_zero_cols = TRUE))
  if ((!is.null(regimes) && !is.character(regimes)) || anyNA(regimes) ||
      anyDuplicated(regimes) || any(!regimes %in% names(design$rules)))
    stop("regimes must select distinct known rule names")
  out <- rep(list(NULL), K)
  blocks <- lapply(seq_len(K), function(k) list())
  add <- function(v, label, basis) {
    ans <- cbind(v, v * basis)
    colnames(ans) <- c(label, if (ncol(basis)) paste0(label, "__", colnames(basis)) else character())
    ans
  }
  for (g in regimes) {
    decisions <- design$rules[[g]]
    prefix_follower <- rep(1L, n)
    for (k in seq_len(K)) {
      basis <- history_bases[[k]]
      dk <- decisions[, k]
      blocks[[k]][[g]] <- if (k == 1L) {
        add(dk, paste0(g, "__d1"), basis)
      } else {
        cbind(add(prefix_follower, paste0(g, "__r", k - 1L), basis),
              add(prefix_follower * dk, paste0(g, "__r", k - 1L, "d", k), basis))
      }
      prefix_follower <- prefix_follower * as.integer(design$A[, k] == dk)
    }
  }
  for (k in seq_len(K)) {
    value <- do.call(cbind, unname(blocks[[k]]))
    if (!is.null(value)) colnames(value) <- make.unique(colnames(value), sep = "__")
    out[k] <- list(value)
  }
  out
}
