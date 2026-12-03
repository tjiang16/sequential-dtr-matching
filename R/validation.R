# Input validation shared by the public matrix-based design adapters.
# Validation precedes the established optimization routines and their coercions.

# Numeric data frames and matrices are accepted. Existing column names are kept;
# unnamed columns receive <name>_1, <name>_2, ... in their existing column order.
design_matrix <- function(x, name, n = NULL, allow_null = FALSE,
                          allow_zero_cols = FALSE) {
  if (is.null(x)) {
    if (allow_null) return(NULL)
    stop(paste0(name, " must be a numeric matrix or data frame"), call. = FALSE)
  }
  if (is.data.frame(x)) {
    numeric_columns <- vapply(x, function(column) {
      is.numeric(column) && !is.complex(column) && !is.factor(column)
    }, logical(1L))
    if (!all(numeric_columns))
      stop(paste0(name, " must contain only numeric columns"), call. = FALSE)
    x <- as.matrix(x)
    # An empty data frame has no nonnumeric columns, but as.matrix gives it
    # logical storage. Give this permitted empty basis numeric storage.
    if (!ncol(x)) storage.mode(x) <- "double"
  } else if (!is.matrix(x) || !is.numeric(x) || is.complex(x)) {
    stop(paste0(name, " must be a numeric matrix or data frame"), call. = FALSE)
  }
  if (nrow(x) < 1L)
    stop(paste0(name, " must have at least one row"), call. = FALSE)
  if (!allow_zero_cols && ncol(x) < 1L)
    stop(paste0(name, " must have at least one column"), call. = FALSE)
  if (!is.null(n) && (length(n) != 1L || !is.numeric(n) ||
      is.complex(n) || !is.finite(n) || n != floor(n) || n < 1L))
    stop("n must be a positive integer", call. = FALSE)
  if (!is.null(n) && nrow(x) != n)
    stop(paste0(name, " must have ", n, " rows"), call. = FALSE)
  if (!all(is.finite(x)))
    stop(paste0(name, " must contain only finite values"), call. = FALSE)
  labels <- colnames(x)
  if (is.null(labels)) {
    labels <- if (ncol(x)) paste0(name, "_", seq_len(ncol(x))) else character()
  } else if (anyNA(labels) || any(!nzchar(trimws(labels)))) {
    stop(paste0(name, " column names must be nonempty"), call. = FALSE)
  }
  if (anyDuplicated(labels))
    stop(paste0(name, " column names must be unique"), call. = FALSE)
  colnames(x) <- labels
  x
}

# Reject factors, fractional values, nonfinite values, and matrix-shaped input
# before a core routine can silently coerce them to integer treatment values.
validate_binary_vector <- function(x, n, name) {
  if (length(n) != 1L || !is.numeric(n) || is.complex(n) ||
      !is.finite(n) || n != floor(n) || n < 1L)
    stop("n must be a positive integer", call. = FALSE)
  if ((!is.numeric(x) && !is.logical(x)) || is.complex(x) ||
      is.factor(x) || !is.null(dim(x)))
    stop(paste0(name, " must be a numeric or logical vector"), call. = FALSE)
  if (length(x) != n)
    stop(paste0(name, " must have length ", n), call. = FALSE)
  if (!all(is.finite(x)) || any(!x %in% c(0, 1)))
    stop(paste0(name, " must contain only 0 and 1"), call. = FALSE)
  x
}

# Rules describe already evaluated decisions on the supplied rows. Preserve the
# original list, its order, and numeric/logical storage after checking it.
validate_regime_rules <- function(rules, n) {
  if (is.null(rules)) return(NULL)
  if (!is.list(rules) || is.data.frame(rules) || !length(rules))
    stop("rules must be NULL or a nonempty named list", call. = FALSE)
  labels <- names(rules)
  if (is.null(labels) || anyNA(labels) || any(!nzchar(trimws(labels))) ||
      anyDuplicated(labels))
    stop("rules must have unique nonempty names", call. = FALSE)
  for (g in labels) {
    rule <- rules[[g]]
    fields <- names(rule)
    if (!is.list(rule) || is.data.frame(rule) || is.null(fields) ||
        anyNA(fields) || any(!nzchar(trimws(fields))) || anyDuplicated(fields) ||
        length(fields) != 2L || !all(c("A1", "A2") %in% fields))
      stop(paste0("Rule ", g, " must contain only named A1 and A2 vectors"), call. = FALSE)
    validate_binary_vector(rule[["A1"]], n, paste0("Rule ", g, " A1"))
    validate_binary_vector(rule[["A2"]], n, paste0("Rule ", g, " A2"))
  }
  rules
}

# Either stage can be absent. Custom finite numeric feature matrices are used
# in the supplied column order without adding, standardizing, or deleting terms.
validate_balance_features <- function(features, n) {
  if (is.null(features)) return(list(stage1 = NULL, stage2 = NULL))
  if (!is.list(features) || is.data.frame(features))
    stop("features must be NULL or a list with stage1 and stage2 entries", call. = FALSE)
  fields <- names(features)
  if (length(features) && (is.null(fields) || anyNA(fields) ||
      anyDuplicated(fields) || any(!fields %in% c("stage1", "stage2"))))
    stop("features may contain only unique stage1 and stage2 entries", call. = FALSE)
  list(
    stage1 = design_matrix(features[["stage1"]], "features_stage1", n = n,
                           allow_null = TRUE, allow_zero_cols = TRUE),
    stage2 = design_matrix(features[["stage2"]], "features_stage2", n = n,
                           allow_null = TRUE, allow_zero_cols = TRUE)
  )
}
