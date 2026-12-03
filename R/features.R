# Regime balance features shared by matching and stratification.

standardize_balance_features <- function(x, n, standardize = TRUE) {
  if (is.null(x)) return(matrix(numeric(), nrow = n, ncol = 0L))
  x <- as.matrix(x)
  stopifnot(is.numeric(x), nrow(x) == n, all(is.finite(x)))
  if (standardize && ncol(x)) {
    ss <- apply(x, 2L, sd)
    ss[!is.finite(ss) | ss == 0] <- 1
    x <- sweep(sweep(x, 2L, colMeans(x), "-"), 2L, ss, "/")
  }
  x
}

# Optional rule-interaction basis. Callers choose the numeric baseline basis X1,
# history basis H2, and rule order; custom balance matrices can bypass this helper.
# Unnamed basis columns are labeled X1_1, X1_2, ... and H2_1, H2_2, ... .
# Within each rule, retain d1 then d1 * X1 at stage one; retain r1, r1 * H2,
# r1d2, and r1d2 * H2 at stage two. Constants and duplicate values are retained.
build_regime_balance_features <- function(X1, H2, A1, rules,
                                         regimes = names(rules)) {
  x <- design_matrix(X1, "X1", allow_zero_cols = TRUE)
  n <- nrow(x)
  h <- design_matrix(H2, "H2", n = n, allow_zero_cols = TRUE)
  A1 <- validate_binary_vector(A1, n, "A1")
  rules <- validate_regime_rules(rules, n)
  if (!is.null(regimes) && (!is.character(regimes) || !is.null(dim(regimes))))
    stop("regimes must be a character vector of rule names", call. = FALSE)
  if (anyNA(regimes) || any(!nzchar(trimws(regimes))))
    stop("regimes must contain nonempty rule names", call. = FALSE)
  if (anyDuplicated(regimes))
    stop("regimes must not contain duplicate rule names", call. = FALSE)
  if (any(!regimes %in% names(rules)))
    stop("regimes contains an unknown rule name", call. = FALSE)
  f1 <- f2 <- list()
  for (g in regimes) {
    d1 <- rules[[g]]$A1
    d2 <- rules[[g]]$A2
    r1 <- as.integer(A1 == d1)
    add <- function(v, name, history) {
      ans <- cbind(v, v * history)
      interactions <- if (ncol(history)) paste0(name, "__", colnames(history)) else character()
      colnames(ans) <- c(name, interactions)
      ans
    }
    f1[[g]] <- add(d1, paste0(g, "__d1"), x)
    ## Include prior adherence in matching AND stratification; omit standalone d2.
    f2[[g]] <- cbind(add(r1, paste0(g, "__r1"), h),
                     add(r1 * d2, paste0(g, "__r1d2"), h))
  }
  ## Keep named columns, including structural zeros, for comparable diagnostics.
  ## Standardization handles constant columns; a zero row adds no restriction.
  combine <- function(blocks) {
    out <- do.call(cbind, unname(blocks))
    # Rule/basis names can themselves contain the separators used above.
    # Resolve label collisions without dropping or changing any feature values.
    if (!is.null(out)) colnames(out) <- make.unique(colnames(out), sep = "__")
    out
  }
  list(stage1 = combine(f1), stage2 = combine(f2))
}
