# Outcome-blind diagnostics for original and selected K-stage samples.
# SMD denominators are frozen in the original eligible reference groups.

.long_diag_rows <- function(rows, n, name) {
  if (is.null(rows)) return(seq_len(n))
  if (is.logical(rows)) {
    if (length(rows) != n || anyNA(rows)) stop(name, " must align with the original rows")
    rows <- which(rows)
  }
  if (!is.numeric(rows) || !length(rows) || any(!is.finite(rows)) ||
      any(rows != floor(rows)) || any(rows < 1 | rows > n) || anyDuplicated(rows))
    stop(name, " must contain distinct original row indices")
  as.integer(rows)
}

.long_diag_bind <- function(rows, empty = data.frame()) {
  if (!length(rows)) return(empty)
  ans <- do.call(rbind, rows)
  rownames(ans) <- NULL
  ans
}

.long_diag_finite_mean <- function(x) if (length(x)) mean(x) else NA_real_

.long_diag_smd <- function(values, treatment, reference_sd) {
  one <- values[treatment == 1L]; zero <- values[treatment == 0L]
  difference <- .long_diag_finite_mean(one) - .long_diag_finite_mean(zero)
  usable <- is.finite(reference_sd) && reference_sd > 0 && is.finite(difference)
  list(n_treated = length(one), n_control = length(zero),
       mean_treated = .long_diag_finite_mean(one), mean_control = .long_diag_finite_mean(zero),
       mean_difference = difference, reference_sd = reference_sd,
       smd = if (usable) difference / reference_sd else NA_real_,
       abs_smd = if (usable) abs(difference / reference_sd) else NA_real_,
       status = if (!length(one) || !length(zero)) "missing_treatment_group" else
         if (!is.finite(reference_sd)) "reference_group_too_small" else
           if (reference_sd == 0) "zero_reference_variance" else "ok")
}

diagnose_longitudinal_design <- function(X, A, matched_index = NULL, strata = NULL,
    rules = NULL, balance_features = NULL, ratios = NULL, active = NULL,
    target_means = NULL, reference_index = NULL, weights = NULL,
    cumulative_history = TRUE, smd_threshold = 0.1,
    b_fol_min = 0.25, b_cell_min = 0.75, size_bounds = 0.75,
    C_rat = NULL, C_reg_count = NULL) {
  d <- prepare_longitudinal_design(X, A, balance_features, rules, ratios,
    scale = FALSE, weights = weights, cumulative_history = cumulative_history, active = active)
  idx <- .long_diag_rows(matched_index, d$n, "matched_index")
  ref <- .long_diag_rows(reference_index, d$n, "reference_index")
  if (!is.numeric(smd_threshold) || length(smd_threshold) != 1L ||
      !is.finite(smd_threshold) || smd_threshold < 0) stop("smd_threshold must be finite and nonnegative")
  for (nm in c("b_fol_min", "b_cell_min")) {
    z <- get(nm)
    if (!is.numeric(z) || length(z) != 1L || !is.finite(z) || z <= 0 || z > 1)
      stop(nm, " must lie in (0,1]")
  }
  for (nm in c("C_rat", "C_reg_count")) {
    z <- get(nm)
    if (!is.null(z) && (!is.numeric(z) || length(z) != 1L || !is.finite(z) || z < 0))
      stop(nm, " must be NULL or a finite nonnegative scalar")
  }
  if (!is.null(size_bounds) && (!is.numeric(size_bounds) || !length(size_bounds) ||
      any(!is.finite(size_bounds)) || any(size_bounds <= 0))) stop("Invalid size_bounds")
  if (is.null(strata)) {
    ss <- factor(rep("1", length(idx)))
    strata_supplied <- FALSE
  } else {
    if (!is.atomic(strata) || !is.null(dim(strata)) || length(strata) != length(idx) ||
        anyNA(strata) || any(!nzchar(trimws(as.character(strata)))))
      stop("strata must be nonmissing labels in matched_index order")
    ss <- factor(as.character(strata))
    strata_supplied <- TRUE
  }
  H <- levels(ss); S <- length(H)
  groups <- c(list(reference = ref, matched = idx),
              if (strata_supplied) setNames(lapply(H, function(h) idx[ss == h]), paste0("stratum:", H)))
  group_label <- function(key) if (startsWith(key, "stratum:")) substring(key, 9L) else NA_character_
  group_scope <- function(key) if (startsWith(key, "stratum:")) "stratum" else key

  balance <- support <- list()
  bases <- lapply(seq_len(d$K), function(k) {
    prior <- if (cumulative_history) seq_len(k) else k
    raw <- lapply(prior, function(j) {
      x <- d$X[[j]]; colnames(x) <- paste0("X", j, ":", colnames(x)); x
    })
    extra <- d$extra[[k]]
    if (!is.null(extra) && ncol(extra)) colnames(extra) <- paste0("extra", k, ":", colnames(extra))
    do.call(cbind, c(raw, list(extra)))
  })
  for (k in seq_len(d$K)) for (branch in names(d$branches[[k]])) {
    mask <- d$branches[[k]][[branch]]
    eligible <- all(d$active[mask, k])
    ref_rows <- ref[mask[ref]]
    matched_rows <- idx[mask[idx]]
    branch_min <- max(1L, floor(b_cell_min * length(matched_rows) / S))
    for (key in names(groups)) {
      ii <- groups[[key]]; ii <- ii[mask[ii]]
      treated <- if (eligible) sum(d$A[ii, k] == 1L) else NA_integer_
      control <- if (eligible) sum(d$A[ii, k] == 0L) else NA_integer_
      frac <- if (eligible && length(ii)) treated / length(ii) else NA_real_
      delta <- if (eligible) treated - d$q[k] * length(ii) else NA_real_
      support[[length(support) + 1L]] <- data.frame(
        stage = k, branch = branch, scope = group_scope(key), stratum = group_label(key),
        eligible = eligible, retained_branch = length(matched_rows) > 0L,
        n = length(ii), treated = treated, control = control,
        treatment_fraction = frac, reference_probability = if (eligible) d$q[k] else NA_real_,
        ratio_discrepancy = delta,
        ratio_cap = if (is.null(C_rat)) NA_real_ else C_rat,
        ratio_within_cap = if (group_scope(key) == "stratum" && eligible && !is.null(C_rat))
          abs(delta) <= C_rat + 1e-5 else NA,
        both_treatments = if (eligible) treated > 0 && control > 0 else NA,
        branch_minimum = if (group_scope(key) == "stratum" && length(matched_rows)) branch_min else NA_integer_,
        branch_support = if (group_scope(key) == "stratum" && length(matched_rows))
          length(ii) >= branch_min else NA, stringsAsFactors = FALSE)
    }
    if (!eligible) next
    for (j in seq_len(ncol(bases[[k]]))) {
      x <- bases[[k]][, j]
      a <- d$A[ref_rows, k]
      denom <- sqrt((stats::var(x[ref_rows[a == 1L]]) + stats::var(x[ref_rows[a == 0L]])) / 2)
      for (key in names(groups)) {
        ii <- groups[[key]]; ii <- ii[mask[ii]]
        value <- .long_diag_smd(x[ii], d$A[ii, k], denom)
        balance[[length(balance) + 1L]] <- cbind(data.frame(
          stage = k, branch = branch, scope = group_scope(key), stratum = group_label(key),
          feature = colnames(bases[[k]])[j],
          feature_type = if (startsWith(colnames(bases[[k]])[j], "extra")) "extra" else "raw",
          stringsAsFactors = FALSE), as.data.frame(value, stringsAsFactors = FALSE))
      }
    }
  }
  balance <- .long_diag_bind(balance)
  balance_summary <- list()
  if (nrow(balance)) {
    keys <- unique(balance[c("stage", "branch", "scope", "stratum")])
    for (r in seq_len(nrow(keys))) {
      z <- keys[r, ]
      ok <- balance$stage == z$stage & balance$branch == z$branch & balance$scope == z$scope &
        if (is.na(z$stratum)) is.na(balance$stratum) else !is.na(balance$stratum) & balance$stratum == z$stratum
      b <- balance[ok, ]; finite <- is.finite(b$abs_smd); v <- b$abs_smd[finite]
      balance_summary[[r]] <- cbind(z, data.frame(n_features = nrow(b), n_evaluable = length(v),
        max_abs_smd = if (length(v)) max(v) else NA_real_,
        mean_abs_smd = if (length(v)) mean(v) else NA_real_,
        proportion_within_threshold = if (length(v)) mean(v <= smd_threshold) else NA_real_,
        threshold = smd_threshold,
        largest_feature = if (length(v)) b$feature[which(finite)[which.max(v)]] else NA_character_))
    }
  }

  target_input <- longitudinal_match_targets(target_means, d$K)
  target_rows <- list()
  for (k in seq_len(d$K)) {
    longitudinal_match_validate_target_stage(target_input[[k]], d, k)
    for (branch in names(d$branches[[k]])) {
      mask <- d$branches[[k]][[branch]]; before <- ref[mask[ref]]; after <- idx[mask[idx]]
      saved <- target_input[[k]][[branch]]
      if (is.null(saved) && !is.null(target_means)) next
      target <- if (!is.null(saved)) saved else if (length(before)) colMeans(d$X[[k]][before, , drop = FALSE]) else rep(NA_real_, ncol(d$X[[k]]))
      actual <- if (length(after)) colMeans(d$X[[k]][after, , drop = FALSE]) else rep(NA_real_, ncol(d$X[[k]]))
      denom <- apply(d$X[[k]][ref, , drop = FALSE], 2L, stats::sd)
      delta <- actual - target
      target_rows[[length(target_rows) + 1L]] <- data.frame(
        stage = k, branch = branch, eligible = all(d$active[mask, k]),
        feature = colnames(d$X[[k]]), n_reference = length(before), n_matched = length(after),
        benchmark = if (!is.null(saved)) "saved_frozen_target" else "reference_branch_mean",
        target = as.numeric(target), matched_mean = as.numeric(actual), difference = as.numeric(delta),
        reference_sample_sd = as.numeric(denom),
        standardized_difference = ifelse(is.finite(denom) & denom > 0, delta / denom, NA_real_),
        stringsAsFactors = FALSE)
    }
  }

  reg <- followers <- list()
  if (length(d$rules)) for (g in names(d$rules)) {
    w <- reference_weights_longitudinal(d$A[idx, , drop = FALSE], d$rules[[g]][idx, , drop = FALSE],
      d$q, active = d$active[idx, , drop = FALSE])
    W <- w$W_final; all_follow <- W > 0
    local_groups <- c(list(matched = seq_along(idx)),
      if (strata_supplied) setNames(lapply(H, function(h) which(ss == h)), paste0("stratum:", H)))
    for (key in names(local_groups)) {
      ii <- local_groups[[key]]; total <- sum(W[ii]); norm <- if (total > 0) W[ii] / total else numeric()
      expected <- length(ii) * mean(W); delta <- total - expected
      reg[[length(reg) + 1L]] <- data.frame(regime = g, scope = group_scope(key),
        stratum = group_label(key), n = length(ii), complete_followers = sum(all_follow[ii]),
        weight_sum = total, weighted_ess = if (total > 0) 1 / sum(norm^2) else 0,
        sample_share = length(ii) / length(idx), weight_share = if (sum(W) > 0) total / sum(W) else NA_real_,
        expected_weight = expected, weight_discrepancy = delta,
        weight_cap = if (is.null(C_reg_count)) NA_real_ else C_reg_count,
        weight_within_cap = if (group_scope(key) == "stratum" && !is.null(C_reg_count))
          abs(delta) <= C_reg_count + 1e-5 else NA,
        positive_denominator = total > 0, stringsAsFactors = FALSE)
    }
    for (k in seq_len(d$K)) for (branch in names(d$branches[[k]])) {
      mask <- d$branches[[k]][[branch]][idx]
      if (!any(mask)) next
      eligible <- all(d$active[idx[mask], k])
      if (!eligible && k != 1L) next
      prior <- w$W_previous[, k] > 0
      if (!any(mask & prior)) next
      total <- sum(mask & all_follow); minimum <- max(2L, floor(b_fol_min * total / S))
      for (key in names(local_groups)) {
        ii <- local_groups[[key]]
        count <- sum(mask[ii] & all_follow[ii])
        bound <- if (group_scope(key) == "stratum") minimum else S * minimum
        followers[[length(followers) + 1L]] <- data.frame(
          regime = g, stage = k, branch = branch, eligible = eligible,
          scope = group_scope(key), stratum = group_label(key),
          prefix_followers = sum(mask[ii] & prior[ii]), complete_followers = count,
          minimum = bound, support_ok = count >= bound, stringsAsFactors = FALSE)
      }
    }
  }

  homogeneity <- list()
  if (strata_supplied) {
    md <- prepare_longitudinal_design(lapply(d$X, function(x) x[idx, , drop = FALSE]),
      d$A[idx, , drop = FALSE], ratios = d$ratios, weights = d$weights,
      active = d$active[idx, , drop = FALSE])
    append_homogeneity <- function(x, ii, representation, k, branch) {
      total <- if (length(ii)) sum(sweep(x[ii, , drop = FALSE], 2L, colMeans(x[ii, , drop = FALSE]), "-")^2) else 0
      within <- if (length(ii)) sum(vapply(split(ii, ss[ii]), function(jj)
        sum(sweep(x[jj, , drop = FALSE], 2L, colMeans(x[jj, , drop = FALSE]), "-")^2), numeric(1))) else 0
      homogeneity[[length(homogeneity) + 1L]] <<- data.frame(representation = representation,
        stage = k, branch = branch, n = length(ii), within_ss = within, total_ss = total,
        within_total_ratio = if (is.finite(total) && total > 0) within / total else NA_real_)
    }
    append_homogeneity(md$Phi, seq_along(idx), "weighted_Phi", NA_integer_, "all")
    for (k in seq_len(d$K)) for (branch in names(md$branches[[k]]))
      append_homogeneity(do.call(cbind, md$X_scaled[seq_len(k)]),
        which(md$branches[[k]][[branch]]), "cumulative_raw_history", k, branch)
  }
  support <- .long_diag_bind(support); followers <- .long_diag_bind(followers)
  stratum_min <- if (is.null(size_bounds)) 1L else max(1L, floor(size_bounds[1L] * length(idx) / S))
  stratum_sizes <- data.frame(stratum = H, n = as.integer(table(ss)),
    minimum = stratum_min, support_ok = as.integer(table(ss)) >= stratum_min)
  checked <- support$scope == "stratum" & support$retained_branch
  checks <- data.frame(check = c("branch_size", "both_treatments", "regime_followers", "stratum_size"),
    assessed = c(strata_supplied, strata_supplied && any(support$eligible[checked]),
                 strata_supplied && length(d$rules) > 0L, strata_supplied),
    passed = c(if (strata_supplied) all(support$branch_support[checked], na.rm = TRUE) else NA,
      if (strata_supplied && any(support$eligible[checked])) all(support$both_treatments[checked & support$eligible]) else NA,
      if (strata_supplied && length(d$rules)) all(followers$support_ok[followers$scope == "stratum"]) else NA,
      if (strata_supplied) all(stratum_sizes$support_ok) else NA))
  structure(list(n_original = d$n, n_reference = length(ref), n_matched = length(idx), K = d$K,
    S = if (strata_supplied) S else NA_integer_, matched_index = idx,
    reference_index = ref, balance = balance, balance_summary = .long_diag_bind(balance_summary),
    target_preservation = .long_diag_bind(target_rows), support = support,
    follower_support = followers, regime_weights = .long_diag_bind(reg),
    homogeneity = .long_diag_bind(homogeneity), stratum_sizes = stratum_sizes, checks = checks,
    interpretation = c(
      "Outcome-blind descriptive diagnostics; they do not verify Assumption 2 or target-population representativeness.",
      "SMD denominators are pooled SDs from original reference-index eligible treatment groups within each observed prefix branch; the same denominator is used before/after matching and in all strata.",
      "Zero reference variance and absent groups yield NA SMD with an explicit status; inspect raw mean differences as well.",
      "Target standardized differences use the full reference sample SD at that stage, not the treatment-group SMD denominator.",
      "No regimes supplied means regime support is not assessed, not passed.",
      "Support thresholds describe the supplied design settings; they are not automatic proof-assumption checks.")),
    class = "longitudinal_diagnostics")
}

diagnose_saved_longitudinal_design <- function(design_fit, S = NULL,
    reference_index = NULL, smd_threshold = 0.1) {
  d <- design_fit$input
  if (!is.list(d) || is.null(d$X) || is.null(d$A))
    stop("Saved design needs its original input field; use diagnose_longitudinal_design with original inputs for older results")
  partitions <- design_fit$partitions
  if (is.null(S)) {
    if (length(partitions) != 1L) stop("Specify S when the design has several partitions")
    S <- names(partitions)
  }
  if (length(S) != 1L || is.na(S) || !as.character(S) %in% names(partitions)) stop("Unknown S")
  p <- partitions[[as.character(S)]]
  idx <- .long_diag_rows(design_fit$matched_index, d$n, "matched_index")
  if (!identical(unname(p$design$A), unname(d$A[idx, , drop = FALSE])) ||
      !identical(unname(p$design$active), unname(d$active[idx, , drop = FALSE])))
    stop("Saved partition is not aligned with original treatment/eligibility rows")
  if (!identical(p$design$q, d$q) || length(p$design$X) != length(d$X) ||
      !all(vapply(seq_along(d$X), function(k)
        identical(unname(p$design$X[[k]]), unname(d$X[[k]][idx, , drop = FALSE])), logical(1))) ||
      !identical(names(p$design$rules), names(d$rules)) ||
      !all(vapply(names(d$rules), function(g)
        identical(unname(p$design$rules[[g]]), unname(d$rules[[g]][idx, , drop = FALSE])), logical(1))))
    stop("Saved partition covariates, rules or reference probabilities do not match original selected rows")
  out <- diagnose_longitudinal_design(d$X, d$A, idx, p$stratum, d$rules,
    d$extra, d$ratios, d$active, design_fit$matching$targets,
    reference_index = reference_index, weights = p$design$weights,
    cumulative_history = TRUE, smd_threshold = smd_threshold,
    b_fol_min = p$b_fol_min, b_cell_min = p$b_cell_min, size_bounds = p$size_bounds,
    C_rat = p$C_rat, C_reg_count = p$C_reg_count)
  # Include actual optimization discrepancies in addition to descriptive SMDs.
  out$optimization_balance <- p$balance_discrepancies
  out$optimization_ratio <- p$ratio_discrepancies
  out$optimization_regime_weights <- p$regime_weight_diagnostics
  out$matching_slacks <- .long_diag_bind(lapply(seq_along(design_fit$matching$stages), function(k) {
    z <- design_fit$matching$stages[[k]]$slacks
    if (!nrow(z)) return(NULL)
    cbind(selection_stage = k, z)
  }))
  out$solver_history <- p$history
  out$interpretation <- c(out$interpretation,
    "Saved-workflow SMDs show the full cumulative raw history plus each stage's supplied extra features; matching uses cumulative history even if stratification requests contemporaneous features only. Optimization tables retain the actual fitted stratification basis.")
  out
}

print.longitudinal_diagnostics <- function(x, ...) {
  cat("K-stage design diagnostics\n")
  cat("K:", x$K, "| original:", x$n_original, "| matched:", x$n_matched, "| strata:", x$S, "\n")
  print(x$checks, row.names = FALSE)
  invisible(x)
}

summary.longitudinal_diagnostics <- function(object, ...) {
  list(sample = data.frame(K = object$K, original = object$n_original,
                          matched = object$n_matched, strata = object$S),
       checks = object$checks, balance = object$balance_summary,
       followers = object$follower_support, homogeneity = object$homogeneity)
}

write_longitudinal_diagnostics <- function(x, path, overwrite = FALSE) {
  if (!inherits(x, "longitudinal_diagnostics")) stop("x must be longitudinal_diagnostics")
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) stop("Invalid output path")
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) stop("overwrite must be TRUE or FALSE")
  tables <- names(x)[vapply(x, is.data.frame, logical(1))]
  paths <- file.path(path, c(paste0(tables, ".csv"), "README.txt"))
  if (!overwrite && any(file.exists(paths))) stop("Diagnostic files already exist; select a new directory or set overwrite=TRUE")
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) stop("Cannot create diagnostics directory")
  for (nm in tables) {
    target <- file.path(path, paste0(nm, ".csv"))
    tmp <- tempfile(pattern = ".diagnostic_", tmpdir = path)
    tryCatch({
      utils::write.csv(x[[nm]], tmp, row.names = FALSE, na = "NA")
      if (!file.rename(tmp, target)) stop("Could not publish diagnostic file: ", target)
    }, finally = if (file.exists(tmp)) unlink(tmp))
  }
  writeLines(c("K-stage design diagnostics", paste("K:", x$K, "Original:", x$n_original,
    "Matched:", x$n_matched, "Strata:", x$S), "", x$interpretation), file.path(path, "README.txt"))
  invisible(normalizePath(paths, mustWork = TRUE))
}

# This is an outcome-analysis diagnostic, separate from outcome-blind design.
# Terminal observed-action Q is essential: a regime-policy Q is not E[Y|H_K,A_K].
diagnose_longitudinal_residuals <- function(Y, A, outcome_fit, active = NULL, strata = NULL) {
  A <- longitudinal_inference_treatments(A, length(Y))
  if (!is.numeric(Y) || is.complex(Y) || !is.null(dim(Y)) || any(!is.finite(Y)))
    stop("Y must be a complete finite numeric vector")
  n <- length(Y); K <- ncol(A)
  branches <- longitudinal_inference_branches(A)
  active <- longitudinal_inference_active(A, active, branches)
  predictions <- outcome_fit$observed_predictions
  if (!is.list(predictions) || !length(predictions) || is.null(names(predictions)) ||
      anyNA(names(predictions)) || any(!nzchar(names(predictions))) || anyDuplicated(names(predictions)))
    stop("outcome_fit must contain named observed_predictions; policy predictions cannot be substituted")
  if (is.null(strata)) ss <- NULL else {
    if (!is.atomic(strata) || !is.null(dim(strata)) || length(strata) != n || anyNA(strata))
      stop("strata must align with Y")
    ss <- factor(as.character(strata))
  }
  groups <- c(list(matched = seq_len(n)),
    if (!is.null(ss)) setNames(lapply(levels(ss), function(h) which(ss == h)), paste0("stratum:", levels(ss))))
  result <- list()
  for (g in names(predictions)) {
    q <- predictions[[g]]
    if (!is.matrix(q) || !is.numeric(q) || is.complex(q) ||
        !identical(dim(q), c(n, K)) || any(!is.finite(q)))
      stop("observed_predictions must contain finite n by K matrices in Y row order")
    residual <- Y - q[, K]
    if (any(!is.finite(residual))) stop("Residual subtraction is not numerically representable")
    for (k in seq_len(K)) for (branch in names(branches[[k]])) {
      mask <- branches[[k]][[branch]]
      if (!all(active[mask, k])) next
      for (component in c("outcome", "terminal_cross_fitted_residual")) {
        v <- if (component == "outcome") Y else residual
        denominator <- sqrt((stats::var(v[mask & A[, k] == 1L]) + stats::var(v[mask & A[, k] == 0L])) / 2)
        for (key in names(groups)) {
          ii <- groups[[key]]; ii <- ii[mask[ii]]
          result[[length(result) + 1L]] <- cbind(data.frame(regime = g, stage = k, branch = branch,
            scope = if (startsWith(key, "stratum:")) "stratum" else "matched",
            stratum = if (startsWith(key, "stratum:")) substring(key, 9L) else NA_character_,
            component = component),
            as.data.frame(.long_diag_smd(v[ii], A[ii, k], denominator)))
        }
      }
    }
  }
  out <- .long_diag_bind(result)
  attr(out, "interpretation") <- paste(
    "Y minus held-out observed-action terminal predictions, assessed after design construction.",
    "Outcome and residual SMDs each use their own matched eligible-branch pooled SD; stratum comparisons reuse that denominator.",
    "Residual balance does not establish correct outcome models, exchangeability or causal validity.")
  out
}
