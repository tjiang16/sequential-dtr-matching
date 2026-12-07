# Diagnostics ----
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

# Comparison ----
# Compare saved candidate partitions without outcomes, refitting or rematching.
.long_compare_extreme <- function(x, fun = min) {
  if (length(x) && all(is.finite(x))) fun(x) else NA_real_
}

.long_compare_truth <- function(x) {
  if (any(!x, na.rm = TRUE)) FALSE else if (!length(x) || anyNA(x)) NA else TRUE
}

.long_compare_candidates <- function(fit) {
  p <- fit$partitions
  if (!is.list(p) || (length(p) && (is.null(names(p)) || anyNA(names(p)) ||
      anyDuplicated(names(p))))) stop("design_fit must have named partitions")
  records <- fit$candidate_status
  if (is.null(records)) {
    requested <- fit$control$S
    if (is.null(requested)) requested <- suppressWarnings(as.numeric(names(p)))
    records <- data.frame(S = requested,
      status = ifelse(as.character(requested) %in% names(p), "ok", "missing"),
      stringsAsFactors = FALSE)
  }
  if (!is.data.frame(records) || !all(c("S", "status") %in% names(records)) ||
      !is.numeric(records$S) || !nrow(records) || any(!is.finite(records$S)) ||
      any(records$S < 1 | records$S != floor(records$S)) || anyDuplicated(records$S))
    stop("Saved candidate_status must identify distinct positive integer S values")
  if (length(setdiff(names(p), as.character(records$S))))
    stop("Saved partitions are absent from candidate_status")
  for (nm in c("error_class", "error_message", "warnings", "solver_status"))
    if (!nm %in% names(records)) records[[nm]] <- NA_character_
  records$status <- as.character(records$status)
  records[order(records$S), , drop = FALSE]
}

.long_compare_row <- function(record, n) {
  feasible <- if ("feasible_incumbent" %in% names(record)) record$feasible_incumbent else NA
  data.frame(S = record$S, fit_status = record$status,
    error_class = record$error_class, error_message = record$error_message,
    warnings = record$warnings, diagnostic_status = "not_assessed",
    actual_S = NA_integer_, n_matched = n,
    branch_support_assessed = FALSE, branch_support_ok = NA,
    treatment_support_assessed = FALSE, treatment_support_ok = NA,
    follower_support_assessed = FALSE, follower_support_ok = NA,
    stratum_support_assessed = FALSE, stratum_support_ok = NA,
    support_assessed = FALSE, support_ok = NA,
    min_followers = NA_real_, min_ess = NA_real_, min_stratum_size = NA_real_,
    max_abs_smd_raw = NA_real_, max_abs_smd_all = NA_real_,
    reference_max_abs_smd_raw = NA_real_, reference_max_abs_smd_all = NA_real_,
    matched_max_abs_smd_raw = NA_real_, matched_max_abs_smd_all = NA_real_,
    n_smd_comparisons = NA_integer_, n_smd_undefined = NA_integer_,
    n_smd_constant_equal = NA_integer_, n_smd_unassessed = NA_integer_,
    follower_cutoff_ok = NA, ess_cutoff_ok = NA, smd_cutoff_ok = NA,
    weighted_phi_within_ss = NA_real_, weighted_phi_total_ss = NA_real_,
    weighted_phi_ratio = NA_real_, homogeneity_assessed = FALSE,
    homogeneity_comparable = NA, max_weight_share_gap = NA_real_,
    solver_status = record$solver_status, feasible_incumbent = feasible,
    feasible_status = if (isTRUE(feasible)) "accepted_by_stratifier" else
      if (isFALSE(feasible)) "no_accepted_incumbent" else "unknown",
    stop_reason = NA_character_, iterations = NA_integer_,
    converged = NA, last_gap = NA_real_, runtime = NA_real_,
    admissible = NA, admissibility_status = "unassessed", exclusion_reason = "",
    gain_to_next = NA_real_, nonmonotonic = FALSE,
    plateau_status = "not_requested", stringsAsFactors = FALSE)
}

# Undefined SMDs remain visible. A constant with equal observed group means is
# structurally unstandardizable, but is not an unknown imbalance comparison.
.long_compare_balance <- function(balance) {
  finite <- is.finite(balance$abs_smd)
  constant_equal <- balance$status == "zero_reference_variance" &
    is.finite(balance$mean_difference) & balance$mean_difference == 0 &
    balance$n_treated > 0 & balance$n_control > 0
  constant_equal[is.na(constant_equal)] <- FALSE
  maximum <- function(z) if (any(is.finite(z))) max(z[is.finite(z)]) else NA_real_
  list(raw = maximum(balance$abs_smd[balance$feature_type == "raw"]),
    all = maximum(balance$abs_smd), count = nrow(balance),
    undefined = sum(!finite), constant_equal = sum(!finite & constant_equal),
    unknown = sum(!finite & !constant_equal))
}

compare_longitudinal_strata <- function(design_fit, reference_index = NULL,
    smd_threshold = 0.1, min_followers = NULL, min_ess = NULL,
    max_abs_smd = NULL, homogeneity_tolerance = NULL) {
  if (!is.list(design_fit) || !is.list(design_fit$input) ||
      is.null(design_fit$input$X) || is.null(design_fit$input$A))
    stop("design_fit must retain the original outcome-blind input and saved partitions")
  for (nm in c("smd_threshold", "min_followers", "min_ess", "max_abs_smd", "homogeneity_tolerance")) {
    v <- get(nm)
    if (is.null(v) && nm != "smd_threshold") next
    if (!is.numeric(v) || is.complex(v) || length(v) != 1L || !is.finite(v) || v < 0)
      stop(nm, " must be a finite nonnegative scalar", if (nm != "smd_threshold") " or NULL")
  }
  if (!is.null(min_followers) && min_followers != floor(min_followers))
    stop("min_followers must be a whole number")
  d <- design_fit$input
  idx <- .long_diag_rows(design_fit$matched_index, nrow(d$A), "matched_index")
  ref <- .long_diag_rows(reference_index, nrow(d$A), "reference_index")
  records <- .long_compare_candidates(design_fit)
  rows <- vector("list", nrow(records)); diagnostics <- list(); geometries <- list()
  detail_names <- c("checks", "balance", "balance_summary", "support", "follower_support",
    "regime_weights", "stratum_sizes", "homogeneity", "target_preservation",
    "optimization_balance", "optimization_ratio", "optimization_regime_weights", "solver_history")
  details <- setNames(lapply(detail_names, function(x) list()), detail_names)
  for (i in seq_len(nrow(records))) {
    record <- records[i, , drop = FALSE]; key <- as.character(record$S)
    row <- .long_compare_row(record, length(idx))
    p <- design_fit$partitions[[key]]
    if (!identical(record$status, "ok") || is.null(p)) {
      if (is.null(p) && identical(record$status, "ok")) {
        row$fit_status <- "missing"; row$error_class <- "missing_partition"
        row$error_message <- "Candidate is recorded as successful but its saved partition is missing"
      }
      rows[[i]] <- row
      next
    }
    captured <- character()
    z <- tryCatch(withCallingHandlers({
      out <- diagnose_saved_longitudinal_design(design_fit, S = record$S,
        reference_index = ref, smd_threshold = smd_threshold)
      if (!is.null(p$design$extra) && !identical(p$design$extra,
          lapply(d$extra, function(x) if (is.null(x)) NULL else x[idx, , drop = FALSE])))
        stop("Saved partition balance features do not match original selected rows")
      out
    }, warning = function(w) {
      captured <<- c(captured, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = identity)
    if (length(captured)) row$warnings <- paste(c(row$warnings[!is.na(row$warnings)], captured), collapse = "\n")
    if (inherits(z, "error")) {
      row$diagnostic_status <- "error"
      row$error_class <- paste(class(z), collapse = ";")
      row$error_message <- conditionMessage(z)
      rows[[i]] <- row
      next
    }
    diagnostics[[key]] <- z
    geometries[[key]] <- list(weights = p$design$weights, Phi = p$design$Phi)
    for (nm in detail_names) if (is.data.frame(z[[nm]]) && nrow(z[[nm]]))
      details[[nm]][[key]] <- cbind(S = record$S, z[[nm]])
    row$diagnostic_status <- "ok"; row$actual_S <- z$S
    check <- function(name) {
      r <- z$checks[z$checks$check == name, , drop = FALSE]
      list(assessed = nrow(r) == 1L && isTRUE(r$assessed),
           ok = if (nrow(r) == 1L && isTRUE(r$assessed)) r$passed else NA)
    }
    for (pair in list(c("branch_size", "branch"), c("both_treatments", "treatment"),
                     c("stratum_size", "stratum"))) {
      value <- check(pair[1L])
      row[[paste0(pair[2L], "_support_assessed")]] <- value$assessed
      row[[paste0(pair[2L], "_support_ok")]] <- value$ok
    }
    f <- z$follower_support
    if (nrow(f)) f <- f[f$scope == "stratum", , drop = FALSE]
    rw <- z$regime_weights
    if (nrow(rw)) rw <- rw[rw$scope == "stratum", , drop = FALSE]
    # At least a root safeguard for every regime and stratum must be observed.
    expected_cells <- length(d$rules) * z$S
    follower_known <- length(d$rules) > 0L && nrow(f) > 0L &&
      sum(f$stage == 1L) == expected_cells &&
      setequal(f$regime, names(d$rules)) && all(is.finite(f$complete_followers)) &&
      all(!is.na(f$support_ok)) && nrow(rw) == expected_cells &&
      setequal(rw$regime, names(d$rules)) && all(is.finite(rw$weighted_ess)) &&
      all(!is.na(rw$positive_denominator))
    row$follower_support_assessed <- follower_known
    row$follower_support_ok <- if (follower_known)
      all(f$support_ok) && all(rw$positive_denominator) else NA
    row$min_followers <- if (nrow(f)) .long_compare_extreme(f$complete_followers) else NA_real_
    row$min_ess <- if (nrow(rw)) .long_compare_extreme(rw$weighted_ess) else NA_real_
    row$min_stratum_size <- .long_compare_extreme(z$stratum_sizes$n)
    if (nrow(rw)) row$max_weight_share_gap <-
      .long_compare_extreme(abs(rw$weight_share - rw$sample_share), max)
    eligible <- any(z$support$eligible & z$support$retained_branch)
    required_support <- c(row$branch_support_ok, row$stratum_support_ok,
      row$follower_support_ok, if (eligible) row$treatment_support_ok else TRUE,
      row$actual_S == row$S)
    row$support_assessed <- !anyNA(required_support)
    row$support_ok <- .long_compare_truth(required_support)
    b <- z$balance
    for (scope in c("reference", "matched", "stratum")) {
      part <- if (nrow(b)) b[b$scope == scope, , drop = FALSE] else b
      if (scope == "stratum" && nrow(part)) {
        # Branches entirely removed at matching have no stratum comparison.
        retained <- unique(z$support[z$support$retained_branch, c("stage", "branch")])
        part <- part[paste(part$stage, part$branch) %in% paste(retained$stage, retained$branch), , drop = FALSE]
      }
      stats <- .long_compare_balance(part)
      prefix <- if (scope == "stratum") "" else paste0(scope, "_")
      row[[paste0(prefix, "max_abs_smd_raw")]] <- stats$raw
      row[[paste0(prefix, "max_abs_smd_all")]] <- stats$all
      if (scope == "stratum") {
        row$n_smd_comparisons <- stats$count; row$n_smd_undefined <- stats$undefined
        row$n_smd_constant_equal <- stats$constant_equal; row$n_smd_unassessed <- stats$unknown
        if (!is.null(max_abs_smd)) row$smd_cutoff_ok <-
          if (is.finite(stats$all) && stats$all > max_abs_smd) FALSE else
            if (stats$unknown > 0L) NA else TRUE
      }
    }
    if (!is.null(min_followers)) row$follower_cutoff_ok <-
      if (follower_known) row$min_followers >= min_followers else NA
    if (!is.null(min_ess)) row$ess_cutoff_ok <-
      if (follower_known) row$min_ess >= min_ess else NA
    h <- z$homogeneity[z$homogeneity$representation == "weighted_Phi", , drop = FALSE]
    if (nrow(h) == 1L) {
      row$weighted_phi_within_ss <- h$within_ss; row$weighted_phi_total_ss <- h$total_ss
      row$weighted_phi_ratio <- h$within_total_ratio
      row$homogeneity_assessed <- is.finite(h$total_ss) && h$total_ss > 0 &&
        is.finite(h$within_total_ratio)
    }
    one <- function(value, fallback) if (length(value) == 1L) value else fallback
    row$solver_status <- as.character(one(p$status, row$solver_status))
    row$stop_reason <- as.character(one(p$stop_reason, NA_character_))
    row$iterations <- one(p$iterations, if (is.data.frame(p$history)) nrow(p$history) else NA_integer_)
    row$converged <- if (is.na(row$stop_reason)) NA else row$stop_reason == "center_shift_below_tol"
    row$last_gap <- one(p$gap, NA_real_); row$runtime <- one(p$runtime, NA_real_)
    row$feasible_incumbent <- if ("feasible_incumbent" %in% names(record)) record$feasible_incumbent else NA
    row$feasible_status <- if (isTRUE(row$feasible_incumbent)) "accepted_by_stratifier" else "not_recorded"
    required <- c(support = row$support_ok,
      if (!is.null(min_followers)) c(min_followers = row$follower_cutoff_ok),
      if (!is.null(min_ess)) c(min_ess = row$ess_cutoff_ok),
      if (!is.null(max_abs_smd)) c(max_abs_smd = row$smd_cutoff_ok))
    row$admissible <- .long_compare_truth(required)
    row$admissibility_status <- if (is.na(row$admissible)) "unassessed" else
      if (row$admissible) "admissible" else "inadmissible"
    row$exclusion_reason <- paste(names(required)[!is.na(required) & !required], collapse = ";")
    rows[[i]] <- row
  }
  candidate <- do.call(rbind, rows); rownames(candidate) <- NULL
  have_geometry <- length(geometries) > 0L
  comparable <- have_geometry && all(vapply(geometries, function(g)
    identical(g, geometries[[1L]]), logical(1)))
  candidate$homogeneity_comparable[candidate$diagnostic_status == "ok"] <- comparable
  eligible_rows <- which(!is.na(candidate$admissible) & candidate$admissible &
    candidate$homogeneity_assessed)
  comparisons <- data.frame(S = integer(), larger_S = integer(), gain = numeric(),
    within_tolerance = logical(), deterioration = logical())
  if (length(eligible_rows) > 1L && comparable) {
    pairs <- utils::combn(eligible_rows, 2L)
    comparisons <- data.frame(S = candidate$S[pairs[1L, ]], larger_S = candidate$S[pairs[2L, ]],
      gain = candidate$weighted_phi_ratio[pairs[1L, ]] - candidate$weighted_phi_ratio[pairs[2L, ]])
    comparisons$deterioration <- comparisons$gain < -1e-12
    comparisons$within_tolerance <- if (is.null(homogeneity_tolerance)) NA else
      !comparisons$deterioration & comparisons$gain <= homogeneity_tolerance + 1e-12
    for (j in seq_len(length(eligible_rows) - 1L)) {
      at <- eligible_rows[j]; later <- eligible_rows[j + 1L]
      candidate$gain_to_next[at] <- candidate$weighted_phi_ratio[at] - candidate$weighted_phi_ratio[later]
    }
    bad <- unique(c(comparisons$S[comparisons$deterioration], comparisons$larger_S[comparisons$deterioration]))
    candidate$nonmonotonic <- candidate$S %in% bad
  }
  recommendation <- list(S = NA_integer_, status = "not_requested",
    reason = "No homogeneity_tolerance was supplied; inspect the comparison without an automatic recommendation.")
  if (!is.null(homogeneity_tolerance)) {
    for (i in seq_len(nrow(candidate))) {
      row <- candidate[i, ]; larger <- which(candidate$S > row$S)
      candidate$plateau_status[i] <- if (isFALSE(row$admissible)) "inadmissible" else
        if (!isTRUE(row$admissible)) "unassessed" else
        if (!row$homogeneity_assessed) "homogeneity_unassessed" else
        if (!comparable) "noncomparable_geometry" else
        if (any(comparisons$deterioration)) "nonmonotonic" else {
          assessed_excluded <- !is.na(candidate$admissible[larger]) & !candidate$admissible[larger]
          required_larger <- larger[!assessed_excluded]
          incomplete <- length(required_larger) && any(
            is.na(candidate$admissible[required_larger]) |
            !candidate$homogeneity_assessed[required_larger] |
            candidate$diagnostic_status[required_larger] != "ok")
          if (incomplete) "incomplete_larger_candidates" else
            if (!length(required_larger)) "no_larger_admissible_candidate" else {
              gain <- row$weighted_phi_ratio - candidate$weighted_phi_ratio[required_larger]
              if (all(gain >= -1e-12 & gain <= homogeneity_tolerance + 1e-12)) "plateau" else "material_later_gain"
            }
        }
    }
    chosen <- which(candidate$plateau_status == "plateau")
    recommendation <- if (length(chosen)) list(S = candidate$S[chosen[1L]], status = "recommended",
      reason = paste("Smallest admissible candidate with at least one larger admissible candidate and",
        "no later admissible gain exceeding the supplied tolerance in common weighted-Phi WSS/TSS.")) else
      list(S = NA_integer_, status = "no_recommendation", reason = paste(
        "No candidate has complete, comparable plateau evidence under the supplied tolerance and support requirements.",
        "See plateau_status for each candidate."))
  }
  tables <- lapply(details, .long_diag_bind)
  names(tables)[names(tables) == "checks"] <- "support_checks"
  structure(c(list(summary = candidate, candidate_status = records, diagnostics = diagnostics,
    comparisons = comparisons, recommendation = recommendation,
    settings = list(reference_index = ref, smd_threshold = smd_threshold,
      min_followers = min_followers, min_ess = min_ess, max_abs_smd = max_abs_smd,
      homogeneity_tolerance = homogeneity_tolerance),
    matching_warnings = design_fit$warnings,
    interpretation = c(
      "Outcome-blind comparison of saved partitions on one matched sample; outcomes are never read or fitted.",
      "SMDs use fixed original-reference eligible-branch treatment-group pooled SDs; cumulative raw history and supplied extra features are assessed.",
      "smd_threshold summarizes balance; only an explicit max_abs_smd imposes a balance cutoff.",
      "Undefined SMDs are counted. Zero-variance equal-mean comparisons are reported separately; other unknown required comparisons cannot pass a supplied cutoff.",
      "Support uses saved branch, follower and stratum bounds plus any explicitly supplied min_followers/min_ess/max_abs_smd cutoffs. Missing regimes mean support is unassessed.",
      "Homogeneity is weighted-Phi within/total SS on the matched sample; smaller is more homogeneous. Zero total SS is unassessed.",
      "Gains are absolute reductions in WSS/TSS, a fraction of total SS, without division by the S increment or by the previous ratio.",
      "A plateau needs at least one larger admissible candidate, all larger required candidates assessed, common geometry, and no nonmonotonic deterioration. Assessed inadmissible candidates may be excluded.",
      "A limited solver status can accompany an accepted feasible incumbent; it is not an optimality certificate. Iteration-budget termination is not convergence.",
      "These descriptive checks do not verify proof assumptions, outcome-model correctness, causal identification or target-population representativeness.")), tables),
    class = "longitudinal_strata_comparison")
}

print.longitudinal_strata_comparison <- function(x, ...) {
  cat("Saved K-stage candidate-S comparison\n")
  print(x$summary[c("S", "fit_status", "diagnostic_status", "support_ok", "min_followers",
    "min_ess", "max_abs_smd_all", "weighted_phi_ratio", "admissibility_status", "plateau_status")], row.names = FALSE)
  cat("Recommendation:", if (is.na(x$recommendation$S)) "none" else x$recommendation$S,
    "-", x$recommendation$reason, "\n")
  invisible(x)
}

summary.longitudinal_strata_comparison <- function(object, ...) {
  list(candidates = object$summary, comparisons = object$comparisons,
       recommendation = object$recommendation, settings = object$settings)
}

write_longitudinal_comparison <- function(x, path, overwrite = FALSE) {
  if (!inherits(x, "longitudinal_strata_comparison")) stop("x must be longitudinal_strata_comparison")
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) stop("Invalid output path")
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) stop("overwrite must be TRUE or FALSE")
  tables <- x[vapply(x, is.data.frame, logical(1))]
  tables$recommendation <- as.data.frame(x$recommendation, stringsAsFactors = FALSE)
  paths <- file.path(path, c(paste0(names(tables), ".csv"), "README.txt"))
  if (!overwrite && any(file.exists(paths)))
    stop("Comparison files already exist; select a new directory or set overwrite=TRUE")
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) stop("Cannot create comparison directory")
  publish <- function(target, writer) {
    tmp <- tempfile(pattern = ".comparison_", tmpdir = path)
    tryCatch({ writer(tmp); if (!file.rename(tmp, target)) stop("Could not publish comparison file: ", target) },
      finally = if (file.exists(tmp)) unlink(tmp))
  }
  for (nm in names(tables)) publish(file.path(path, paste0(nm, ".csv")), function(tmp)
    utils::write.csv(tables[[nm]], tmp, row.names = FALSE, na = "NA"))
  format_setting <- function(value) if (is.null(value)) "not supplied" else paste(value, collapse = ", ")
  settings <- vapply(names(x$settings), function(nm)
    paste0(nm, ": ", format_setting(x$settings[[nm]])), character(1))
  publish(file.path(path, "README.txt"), function(tmp) writeLines(c(
    "Outcome-blind comparison of saved longitudinal strata", "",
    paste("Recommended S:", if (is.na(x$recommendation$S)) "none" else x$recommendation$S),
    x$recommendation$reason, "", settings, "", x$interpretation,
    "", "summary.csv and candidate_status.csv retain every requested S, including fitting and diagnostic failures.",
    "Detailed tables contain successfully diagnosed candidates only. Empty tables mean no rows were assessed.",
    if (length(x$matching_warnings)) c("Matching warnings:", x$matching_warnings)), tmp))
  invisible(normalizePath(paths, mustWork = TRUE))
}
