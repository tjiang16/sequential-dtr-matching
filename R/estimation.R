# Estimators ----
# Reference-weighted regime means and analytic variance.
# These are reference-design, matched-sample estimators. The analytic variance
# is conditional on the constructed design; it is not a variance for matching
# selection or for target-population alignment. No joint contrast covariance
# is asserted here.

longitudinal_inference_treatments <- function(A, n = NULL) {
  if (is.matrix(A) || is.data.frame(A)) {
    if (is.null(n)) n <- nrow(A)
    K <- ncol(A)
  } else if (is.list(A) && length(A)) {
    if (is.null(n)) n <- length(A[[1L]])
    K <- length(A)
  } else stop("A must be an n by K matrix/data frame or a list of K vectors")
  if (n < 1L || K < 1L) stop("At least one unit and one decision point are required")
  longitudinal_binary_matrix(A, n, K, "A")
}

longitudinal_inference_branches <- function(A) {
  n <- nrow(A); K <- ncol(A)
  branches <- vector("list", K)
  prefix <- rep("", n)
  for (k in seq_len(K)) {
    if (k == 1L) branches[[k]] <- list(root = rep(TRUE, n)) else {
      prefix <- paste0(prefix, A[, k - 1L])
      keys <- sort(unique(prefix), decreasing = TRUE)
      branches[[k]] <- stats::setNames(lapply(keys, function(key) prefix == key), keys)
    }
  }
  branches
}

longitudinal_inference_active <- function(A, active, branches) {
  n <- nrow(A); K <- ncol(A)
  if (is.null(active)) active <- matrix(TRUE, n, K)
  active <- longitudinal_binary_matrix(active, n, K, "active") == 1L
  if (K > 1L && any(active[, -1L, drop = FALSE] &
                    !active[, -K, drop = FALSE]))
    stop("active must remain FALSE after a treatment decision has stopped")
  for (k in seq_len(K)) for (branch in names(branches[[k]])) {
    idx <- branches[[k]][[branch]]
    if (length(unique(active[idx, k])) != 1L)
      stop("active must be constant within each preceding treatment-history branch")
  }
  if (any(A[!active] != 0L)) stop("A must be padded with 0 at inactive decisions")
  active
}

longitudinal_reference_probabilities <- function(q_ref, ratios, K) {
  q_ratios <- if (!is.null(ratios)) {
    ratio_matrix <- longitudinal_ratios(ratios, K)
    as.numeric(ratio_matrix[, 1L] / rowSums(ratio_matrix))
  } else NULL
  if (is.null(q_ref)) q_ref <- if (is.null(q_ratios)) rep(.5, K) else q_ratios
  if (!is.numeric(q_ref) || is.complex(q_ref) || !is.null(dim(q_ref)) ||
      length(q_ref) != K || any(!is.finite(q_ref)) || any(q_ref <= 0 | q_ref >= 1))
    stop("q_ref must contain K finite reference treatment probabilities in (0,1)")
  q_ref <- as.numeric(q_ref)
  if (!is.null(q_ratios) && any(abs(q_ref - q_ratios) > 1e-12))
    stop("q_ref and ratios specify different reference probabilities")
  q_ref
}

longitudinal_interval_settings <- function(conf_level, multiplicity) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("conf_level must be a number in (0,1)")
  if (!is.numeric(multiplicity) || length(multiplicity) != 1L ||
      !is.finite(multiplicity) || multiplicity < 1 || multiplicity != floor(multiplicity))
    stop("multiplicity must be a positive integer")
  tail_probability <- (1 - conf_level) / (2 * multiplicity)
  critical <- stats::qnorm(tail_probability, lower.tail = FALSE)
  if (!is.finite(critical)) stop("Requested confidence critical value is not representable")
  list(conf_level = conf_level, multiplicity = multiplicity,
       critical = critical, tail_probability = tail_probability)
}

reference_weights_longitudinal <- function(A, rule, q_ref, active = NULL) {
  A <- longitudinal_inference_treatments(A)
  n <- nrow(A); K <- ncol(A)
  rule <- longitudinal_binary_matrix(rule, n, K, "rule")
  branches <- longitudinal_inference_branches(A)
  active <- longitudinal_inference_active(A, active, branches)
  if (any(rule[!active] != 0L)) stop("rule must be padded with 0 at inactive decisions")
  q_ref <- longitudinal_reference_probabilities(q_ref, NULL, K)
  e_ref <- xi_ref <- matrix(0, n, K)
  follow_step <- follow_prefix <- matrix(FALSE, n, K)
  W <- W_previous <- matrix(0, n, K)
  previous <- rep(1, n)
  prefix <- rep(TRUE, n)
  for (k in seq_len(K)) {
    e_ref[, k] <- ifelse(active[, k],
                         ifelse(rule[, k] == 1L, q_ref[k], 1 - q_ref[k]), 1)
    follow_step[, k] <- !active[, k] | A[, k] == rule[, k]
    prefix <- prefix & follow_step[, k]
    follow_prefix[, k] <- prefix
    W_previous[, k] <- previous
    previous <- previous * as.numeric(follow_step[, k]) / e_ref[, k]
    W[, k] <- previous
    xi_ref[, k] <- ifelse(active[, k],
      rule[, k] / q_ref[k] - (1 - rule[, k]) / (1 - q_ref[k]), 0)
  }
  if (any(!is.finite(W)) || any(!is.finite(xi_ref)))
    stop("Reference weights or coefficients are not numerically representable; no trimming applied")
  list(e_ref = e_ref, follow_step = follow_step, follow_prefix = follow_prefix,
       follow_full = follow_prefix[, K], W = W, W_previous = W_previous,
       W_final = W[, K], xi_ref = xi_ref, active = active, q_ref = q_ref)
}

prepare_longitudinal_inference <- function(Y, A, strata, rules,
    q_ref = NULL, ratios = NULL, active = NULL) {
  if (!is.numeric(Y) || is.complex(Y) || !is.null(dim(Y)) || !length(Y) ||
      any(!is.finite(Y))) stop("Y must be one complete finite numeric outcome vector")
  n <- length(Y)
  A <- longitudinal_inference_treatments(A, n)
  K <- ncol(A)
  if (!is.atomic(strata) || !is.null(dim(strata)) || length(strata) != n ||
      anyNA(strata) || any(!nzchar(trimws(as.character(strata)))) ||
      (is.numeric(strata) && any(!is.finite(strata))))
    stop("strata must contain one nonmissing stratum label per unit")
  strata <- droplevels(factor(strata))
  if (!is.list(rules) || is.data.frame(rules) || !length(rules) ||
      is.null(names(rules)) || anyNA(names(rules)) ||
      any(!nzchar(trimws(names(rules)))) || anyDuplicated(names(rules)))
    stop("rules must be a list with unique nonempty regime names")
  rules <- stats::setNames(lapply(seq_along(rules), function(g)
    longitudinal_binary_matrix(rules[[g]], n, K, paste0("Rule ", names(rules)[g]))),
    names(rules))
  branches <- longitudinal_inference_branches(A)
  active <- longitudinal_inference_active(A, active, branches)
  for (g in names(rules)) if (any(rules[[g]][!active] != 0L))
    stop("Rule ", g, " must be padded with 0 at inactive decisions")
  q_ref <- longitudinal_reference_probabilities(q_ref, ratios, K)
  H <- levels(strata)
  stratum_indices <- stats::setNames(lapply(H, function(h) which(strata == h)), H)
  n_stratum <- lengths(stratum_indices)
  reference <- lapply(rules, function(rule)
    reference_weights_longitudinal(A, rule, q_ref, active))
  list(n = n, K = K, Y = as.numeric(Y), A = A, rules = rules, strata = strata,
       levels = H, stratum_indices = stratum_indices, n_stratum = n_stratum,
       alpha = n_stratum / n, q_ref = q_ref, active = active,
       branches = branches, reference = reference)
}

# Construct the eligible branch-by-stratum oracle fractions. Ineligible stages
# have p_str=0 and unit reference multipliers under Appendix C.6.
longitudinal_variance_cells <- function(input) {
  rows <- indices <- list()
  q_str <- matrix(0, input$n, input$K)
  for (k in seq_len(input$K)) for (branch in names(input$branches[[k]])) {
    in_branch <- input$branches[[k]][[branch]]
    if (!any(input$active[in_branch, k])) next
    for (h in input$levels) {
      idx <- which(in_branch & input$strata == h)
      if (length(idx) <= 1L)
        stop("Eligible variance cell requires at least two units: stage ", k,
             ", branch ", branch, ", stratum ", h)
      q <- mean(input$A[idx, k])
      if (!is.finite(q) || q <= 0 || q >= 1)
        stop("Eligible variance cell must contain both treatments: stage ", k,
             ", branch ", branch, ", stratum ", h)
      q_str[idx, k] <- q
      rows[[length(rows) + 1L]] <- data.frame(stage = k, branch = branch,
        stratum = h, n_cell = length(idx), n_treated = sum(input$A[idx, k]),
        n_control = sum(1L - input$A[idx, k]), q_cell = q,
        stringsAsFactors = FALSE)
      indices[[length(indices) + 1L]] <- idx
    }
  }
  empty <- data.frame(stage = integer(), branch = character(), stratum = character(),
    n_cell = integer(), n_treated = integer(), n_control = integer(), q_cell = numeric())
  list(table = if (length(rows)) do.call(rbind, rows) else empty,
       indices = indices, q_str = q_str)
}

estimate_hajek_longitudinal <- function(Y, A, strata, rules, q_ref = NULL,
    ratios = NULL, conf_level = .95, multiplicity = 1L, variance = TRUE,
    active = NULL) {
  input <- prepare_longitudinal_inference(Y, A, strata, rules, q_ref, ratios, active)
  if (!is.logical(variance) || length(variance) != 1L || is.na(variance))
    stop("variance must be TRUE or FALSE")
  interval <- longitudinal_interval_settings(conf_level, multiplicity)
  cells <- if (variance) longitudinal_variance_cells(input) else NULL
  estimates <- by_stratum <- cell_details <- list()
  for (g in names(input$rules)) {
    ref <- input$reference[[g]]
    rows <- lapply(input$levels, function(h) {
      idx <- input$stratum_indices[[h]]
      w <- ref$W_final[idx]
      den <- sum(w)
      if (!is.finite(den) || den <= 0)
        stop("No finite positive full-follower weight total for regime ", g,
             " in stratum ", h)
      estimate <- sum((w / den) * input$Y[idx])
      data.frame(regime = g, stratum = h, alpha = unname(input$alpha[h]),
        n_stratum = length(idx), n_follow_full = sum(ref$follow_full[idx]),
        weight_sum = den, weighted_ess = 1 / sum((w / den)^2), estimate = estimate,
        stringsAsFactors = FALSE)
    })
    by_g <- do.call(rbind, rows)
    by_stratum[[g]] <- by_g
    mu <- sum(by_g$alpha * by_g$estimate)
    match_denominator <- sum(ref$W_final)
    if (!is.finite(match_denominator))
      stop("Matched full-follower weight total is not numerically representable")
    mu_match <- sum(ref$W_final / match_denominator * input$Y)
    if (any(!is.finite(c(by_g$estimate, mu, mu_match))))
      stop("Outcome estimates are not numerically representable")
    sigma2 <- var_hat <- se <- low <- high <- NA_real_
    if (variance) {
      mu_s <- stats::setNames(by_g$estimate, by_g$stratum)
      centered <- input$Y - mu_s[as.character(input$strata)]
      # Remaining weights use observed branch-stratum fractions, while the
      # previous weights and xi coefficients retain the prespecified q_ref.
      e_str <- ifelse(input$active,
        ifelse(input$rules[[g]] == 1L, cells$q_str, 1 - cells$q_str), 1)
      tail <- matrix(0, input$n, input$K)
      remaining <- rep(1, input$n)
      for (k in rev(seq_len(input$K))) {
        remaining <- remaining * as.numeric(ref$follow_step[, k]) / e_str[, k]
        tail[, k] <- remaining
      }
      if (any(!is.finite(tail))) stop("Remaining regime-following weights are not finite")
      details <- cells$table
      details$regime <- rep(g, nrow(details))
      details$n_prefix_followers <- details$n_full_followers <- integer(nrow(details))
      details$regime_relevant_branch <- logical(nrow(details))
      details$M1 <- details$M2 <- details$V_cell <-
        details$sigma2_contribution <- numeric(nrow(details))
      for (j in seq_len(nrow(details))) {
        idx <- cells$indices[[j]]; k <- details$stage[j]
        details$n_prefix_followers[j] <- sum(ref$W_previous[idx, k] > 0)
        details$n_full_followers[j] <- sum(ref$follow_full[idx])
        in_branch <- input$branches[[k]][[details$branch[j]]]
        details$regime_relevant_branch[j] <- any(ref$W_previous[in_branch, k] > 0)
        if (details$regime_relevant_branch[j] && details$n_full_followers[j] < 2L)
          stop("Regime ", g, " needs at least two full followers in relevant variance cell: stage ",
               k, ", branch ", details$branch[j], ", stratum ", details$stratum[j])
        base <- ref$W_previous[idx, k] * centered[idx] * ref$xi_ref[idx, k]
        contributing <- tail[idx, k] > 0 & ref$W_previous[idx, k] > 0
        term1 <- term2 <- rep(0, length(idx))
        # Terms off regime support are explicitly zero, avoiding 0 * Inf if
        # an unnecessarily large off-support outcome extension is supplied.
        term1[contributing] <- tail[idx, k][contributing] * base[contributing]
        term2[contributing] <- tail[idx, k][contributing] * base[contributing]^2
        M1 <- mean(term1); M2 <- mean(term2)
        if (!is.finite(M1) || !is.finite(M2) || !is.finite(M1^2))
          stop("Variance cell moments are not numerically representable")
        N <- length(idx)
        V <- N / (N - 1) * max(M2 - M1^2, 0)
        details$M1[j] <- M1; details$M2[j] <- M2; details$V_cell[j] <- V
        details$sigma2_contribution[j] <- (N / input$n) * details$q_cell[j] *
          (1 - details$q_cell[j]) * V
      }
      cell_details[[g]] <- details
      sigma2 <- sum(details$sigma2_contribution)
      var_hat <- sigma2 / input$n
      if (!is.finite(var_hat)) stop("Estimated variance is not numerically representable")
      se <- sqrt(var_hat)
      low <- mu - interval$critical * se
      high <- mu + interval$critical * se
      if (any(!is.finite(c(low, high))))
        stop("Confidence interval endpoints are not numerically representable")
    }
    estimates[[g]] <- data.frame(regime = g, estimate = mu, matched_estimate = mu_match,
      variance = var_hat, se = se, ci_lower = low, ci_upper = high, sigma2 = sigma2,
      stringsAsFactors = FALSE)
  }
  list(estimates = do.call(rbind, unname(estimates)),
    by_stratum = do.call(rbind, unname(by_stratum)),
    cell_details = if (variance) do.call(rbind, unname(cell_details)) else NULL,
    realized_fractions = if (variance) cells$table else NULL,
    reference = input$reference, q_ref = input$q_ref, n = input$n, K = input$K,
    inference = c(interval, list(method = "reference_design_normal",
      estimand = "finite matched-population regime mean conditional on constructed design",
      variance_requested = variance)), input = input)
}

# Augmentation ----
# Section 3.5: normalized sequential augmentation after the design is fixed.
# Working regressions are a model-assisted adjustment, not an observational-PS
# doubly robust estimator. This point-only interface is unchanged; the separate
# estimate_augmented_variance_longitudinal() adds analytic inference.
estimate_augmented_longitudinal <- function(Y, A, strata, rules, predictions,
    q_ref = NULL, ratios = NULL, active = NULL) {
  d <- prepare_longitudinal_inference(Y, A, strata, rules, q_ref, ratios, active)
  if (!is.list(predictions) || is.data.frame(predictions) ||
      is.null(names(predictions)) || anyDuplicated(names(predictions)) ||
      !setequal(names(predictions), names(d$rules)))
    stop("predictions must be a uniquely named list with exactly the regime names in rules")
  predictions <- predictions[names(d$rules)]
  for (g in names(predictions)) {
    m <- predictions[[g]]
    if (!is.matrix(m) || !is.numeric(m) || is.complex(m) ||
        !identical(dim(m), c(as.integer(d$n), as.integer(d$K))) || any(!is.finite(m)))
      stop("Predictions for '", g, "' must be a finite numeric n by K matrix")
  }
  rows <- corrections <- list()
  for (g in names(d$rules)) {
    m <- predictions[[g]]
    next_m <- cbind(if (d$K > 1L) m[, 2:d$K, drop = FALSE], d$Y)
    ref <- d$reference[[g]]
    for (s in d$levels) {
      ii <- d$stratum_indices[[s]]
      den <- colSums(ref$W[ii, , drop = FALSE])
      if (any(!is.finite(den)) || any(den <= 0))
        stop("Missing prefix-follower support for regime '", g, "', stratum '", s, "'")
      correction <- vapply(seq_len(d$K), function(k) {
        positive <- ii[ref$W[ii, k] > 0]
        # Off-support terms are zero by definition, without first subtracting
        # arbitrary finite extensions that could overflow numerically.
        sum((ref$W[positive, k] / den[k]) *
            (next_m[positive, k] - m[positive, k]))
      }, numeric(1L))
      plugin <- mean(m[ii, 1L])
      w <- ref$W_final[ii]
      hajek <- sum((w / sum(w)) * d$Y[ii])
      rows[[length(rows) + 1L]] <- data.frame(
        regime = g, stratum = s, n_stratum = length(ii), alpha = length(ii) / d$n,
        plugin = plugin, total_correction = sum(correction),
        augmented = plugin + sum(correction), hajek = hajek,
        n_followers = sum(ref$follow_full[ii]),
        weighted_ess = 1 / sum((w / sum(w))^2), row.names = NULL)
      corrections[[length(corrections) + 1L]] <- data.frame(
        regime = g, stratum = s, stage = seq_len(d$K),
        n_prefix_followers = colSums(ref$follow_prefix[ii, , drop = FALSE]),
        weight_sum = den, correction = correction, row.names = NULL)
    }
  }
  by_stratum <- do.call(rbind, rows)
  stage_corrections <- do.call(rbind, corrections)
  if (any(!is.finite(as.matrix(by_stratum[, 3:ncol(by_stratum)]))) ||
      any(!is.finite(as.matrix(stage_corrections[, 3:ncol(stage_corrections)]))))
    stop("Augmented stratum estimates or corrections are not numerically representable")
  estimates <- do.call(rbind, lapply(names(d$rules), function(g) {
    z <- by_stratum[by_stratum$regime == g, , drop = FALSE]
    a <- vapply(c("augmented", "hajek", "plugin", "total_correction"),
                function(v) sum(z$alpha * z[[v]]), numeric(1L))
    data.frame(regime = g, estimate = unname(a["augmented"]),
      augmented = unname(a["augmented"]), hajek = unname(a["hajek"]),
      plugin = unname(a["plugin"]), total_correction = unname(a["total_correction"]),
      n_followers = sum(z$n_followers), row.names = NULL)
  }))
  if (any(!is.finite(as.matrix(estimates[-1L])))) stop("Nonfinite augmented estimate")
  list(estimates = estimates, by_stratum = by_stratum, corrections = stage_corrections,
       q_ref = d$q_ref, n = d$n, K = d$K,
       inference = "Use a design-fixed bootstrap with all outcome models refitted")
}

# Augmented variance ----
# Analytic variance for augmented regime means.
#
# This computes the displayed branch-stratum reference-design variance for
# supplied working predictions. It does not verify the assumptions that make
# that variance consistent. In particular, the fixed-function result requires
# predictions fitted independently of the matched evaluation outcomes.
estimate_augmented_variance_longitudinal <- function(Y, A, strata, rules,
    predictions, q_ref = NULL, ratios = NULL, active = NULL,
    conf_level = .95, multiplicity = 1L) {
  interval <- longitudinal_interval_settings(conf_level, multiplicity)
  point <- estimate_augmented_longitudinal(Y, A, strata, rules, predictions,
    q_ref = q_ref, ratios = ratios, active = active)
  input <- prepare_longitudinal_inference(Y, A, strata, rules, q_ref, ratios, active)
  cells <- longitudinal_variance_cells(input)
  predictions <- predictions[names(input$rules)]
  estimates <- residual_centers <- cell_details <- stage_details <- list()

  for (g in names(input$rules)) {
    ref <- input$reference[[g]]
    m <- predictions[[g]]
    # Only complete followers contribute observed stage-k residuals to (18).
    # Values outside that support are never subtracted or squared here.
    centered <- matrix(0, input$n, input$K)
    center_rows <- list()
    for (h in input$levels) {
      idx <- input$stratum_indices[[h]]
      follow <- idx[ref$follow_full[idx]]
      weights <- ref$W_final[follow]
      den <- sum(weights)
      if (!is.finite(den) || den <= 0)
        stop("No positive finite complete-follower weight for regime ", g,
             ", stratum ", h)
      for (k in seq_len(input$K)) {
        residual <- input$Y[follow] - m[follow, k]
        r_bar <- sum((weights / den) * residual)
        centered[follow, k] <- residual - r_bar
        if (!is.finite(r_bar) || any(!is.finite(centered[follow, k])))
          stop("Augmented residuals are not numerically representable")
        center_rows[[length(center_rows) + 1L]] <- data.frame(
          regime = g, stratum = h, stage = k, residual_mean = r_bar,
          weight_sum = den, n_followers = length(follow), row.names = NULL)
      }
    }
    residual_centers[[g]] <- do.call(rbind, center_rows)

    # Reference q remains in the prefix weights and xi. Only the remaining
    # following weights use the realized branch-stratum treatment fractions.
    e_str <- ifelse(input$active,
      ifelse(input$rules[[g]] == 1L, cells$q_str, 1 - cells$q_str), 1)
    tail <- matrix(0, input$n, input$K)
    remaining <- rep(1, input$n)
    for (k in rev(seq_len(input$K))) {
      remaining <- remaining * as.numeric(ref$follow_step[, k]) / e_str[, k]
      tail[, k] <- remaining
    }
    if (any(!is.finite(tail)))
      stop("Remaining regime-following weights are not finite")

    details <- cells$table
    details$regime <- rep(g, nrow(details))
    details$n_prefix_followers <- details$n_full_followers <- integer(nrow(details))
    details$regime_relevant_branch <- logical(nrow(details))
    details$M1 <- details$M2 <- details$raw_cell_variance <-
      details$V_cell <- details$sigma2_contribution <-
      details$variance_contribution <- numeric(nrow(details))
    details$positive_part_applied <- logical(nrow(details))
    for (j in seq_len(nrow(details))) {
      idx <- cells$indices[[j]]
      k <- details$stage[j]
      details$n_prefix_followers[j] <- sum(ref$W_previous[idx, k] > 0)
      details$n_full_followers[j] <- sum(ref$follow_full[idx])
      in_branch <- input$branches[[k]][[details$branch[j]]]
      details$regime_relevant_branch[j] <- any(ref$W_previous[in_branch, k] > 0)
      # The same support check as the Hajek variance prevents presenting
      # singleton-follower cells as informative variance estimates.
      if (details$regime_relevant_branch[j] && details$n_full_followers[j] < 2L)
        stop("Regime ", g, " needs at least two full followers in relevant variance cell: stage ",
             k, ", branch ", details$branch[j], ", stratum ", details$stratum[j])
      contributing <- tail[idx, k] > 0 & ref$W_previous[idx, k] > 0
      term1 <- term2 <- numeric(length(idx))
      ii <- idx[contributing]
      base <- ref$W_previous[ii, k] * centered[ii, k] * ref$xi_ref[ii, k]
      term1[contributing] <- tail[ii, k] * base
      term2[contributing] <- tail[ii, k] * base^2
      M1 <- mean(term1)
      M2 <- mean(term2)
      if (any(!is.finite(c(M1, M2, M1^2))))
        stop("Augmented variance cell moments are not numerically representable")
      N <- length(idx)
      raw <- M2 - M1^2
      V <- N / (N - 1) * max(raw, 0)
      details$M1[j] <- M1
      details$M2[j] <- M2
      details$raw_cell_variance[j] <- raw
      details$positive_part_applied[j] <- raw < 0
      details$V_cell[j] <- V
      details$sigma2_contribution[j] <- (N / input$n) * details$q_cell[j] *
        (1 - details$q_cell[j]) * V
      details$variance_contribution[j] <- details$sigma2_contribution[j] / input$n
    }
    cell_details[[g]] <- details
    stage_details[[g]] <- data.frame(regime = g, stage = seq_len(input$K),
      sigma2_contribution = vapply(seq_len(input$K), function(k)
        sum(details$sigma2_contribution[details$stage == k]), numeric(1L)),
      variance_contribution = vapply(seq_len(input$K), function(k)
        sum(details$variance_contribution[details$stage == k]), numeric(1L)),
      row.names = NULL)
    sigma2 <- sum(details$sigma2_contribution)
    variance <- sigma2 / input$n
    mu <- point$estimates[point$estimates$regime == g, , drop = FALSE]
    se <- sqrt(variance)
    low <- mu$estimate - interval$critical * se
    high <- mu$estimate + interval$critical * se
    if (any(!is.finite(c(sigma2, variance, se, low, high))))
      stop("Augmented variance or confidence interval is not numerically representable")
    mu$variance <- variance
    mu$se <- se
    mu$ci_lower <- low
    mu$ci_upper <- high
    mu$sigma2 <- sigma2
    estimates[[g]] <- mu
  }
  list(estimates = do.call(rbind, unname(estimates)),
    by_stratum = point$by_stratum, corrections = point$corrections,
    residual_centers = do.call(rbind, unname(residual_centers)),
    cell_details = do.call(rbind, unname(cell_details)),
    stage_details = do.call(rbind, unname(stage_details)),
    realized_fractions = cells$table, q_ref = input$q_ref, n = input$n, K = input$K,
    inference = c(interval, list(method = "augmented_reference_design_normal_v13",
      formula = "V13 equations (18) and (15), branch-stratum cells",
      estimand = "finite matched-population regime mean conditional on constructed design",
      assumptions_verified = FALSE,
      working_model_condition = "Working functions are treated as fixed under reference assignment.",
      excludes = c("matching selection", "target moment estimation",
        "stratum construction", "additional working-model fitting uncertainty"))))
}

# Analysis ----
# Attach outcomes to an already completed K-stage design. Y is in ORIGINAL
# input-row order; this wrapper subsets it once using the saved matched indices.
# Augmentation defaults to external OLS on the unmatched cohort complement (K=2).
# Supplied predictions support general K and must carry explicit matched-row IDs.
analyze_longitudinal_design <- function(design_fit, Y, S = NULL,
    method = c("hajek", "augmented", "bootstrap"),
    control = list(), history_bases = NULL, predictions = NULL, prediction_ids = NULL) {
  method <- match.arg(method)
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyNA(names(control)) || any(!nzchar(names(control))) ||
       anyDuplicated(names(control)))))
    stop("control must be a uniquely named list")
  hajek_boot <- FALSE
  if (method == "bootstrap" && "estimator" %in% names(control)) {
    estimator <- control[["estimator"]]
    if (!identical(estimator, "hajek") && !identical(estimator, "augmented"))
      stop("Bootstrap estimator must be 'hajek' or 'augmented'")
    hajek_boot <- identical(estimator, "hajek")
    control$estimator <- NULL
  }
  if ((method == "hajek" || hajek_boot) &&
      any(!vapply(list(history_bases, predictions, prediction_ids), is.null, TRUE)))
    stop("Hajek estimation does not use working predictions or history_bases")
  if (method == "bootstrap" && (!is.null(predictions) || !is.null(prediction_ids)))
    stop("Bootstrap refits the working models on each resampled training pool. Supply history_bases only.")
  matching_input <- design_fit$matching$design
  # Matching intentionally has no regime rules. The workflow's input retains
  # the full cohort and its rules; older saved fixtures may have only matching.
  original <- if (is.null(design_fit$input)) matching_input else design_fit$input
  partitions <- design_fit$partitions
  idx <- design_fit$matched_index
  if (!is.list(original) || is.null(original$n) || !is.list(matching_input) || !is.list(partitions) ||
      !length(partitions) || is.null(names(partitions)) ||
      !is.numeric(idx) || !length(idx) || any(!is.finite(idx)) ||
      any(idx != floor(idx)) || anyDuplicated(idx) ||
      any(idx < 1L | idx > original$n))
    stop("design_fit must be a completed run_longitudinal_design result")
  same_matrices <- function(left, right) is.list(left) && is.list(right) &&
    length(left) == length(right) && all(vapply(seq_along(left), function(k)
      identical(unname(left[[k]]), unname(right[[k]])), TRUE))
  if (!identical(original$n, matching_input$n) || !identical(original$K, matching_input$K) ||
      !identical(unname(original$A), unname(matching_input$A)) ||
      !same_matrices(original$X, matching_input$X))
    stop("Saved workflow input does not match the matching cohort actions/covariates")
  if (!is.null(design_fit$matching$matched_index) &&
      (!is.numeric(design_fit$matching$matched_index) ||
       !identical(as.numeric(idx), as.numeric(design_fit$matching$matched_index))))
    stop("Saved workflow matched indices differ from the matching result")
  if (!is.numeric(Y) || is.complex(Y) || !is.null(dim(Y)) ||
      length(Y) != original$n || any(!is.finite(Y)))
    stop("Y must be a complete finite outcome vector in the ORIGINAL design input-row order")
  if (is.null(S)) {
    if (length(partitions) != 1L) stop("Specify S when the design contains several partitions")
    S <- names(partitions)
  }
  if (length(S) != 1L || is.na(S) || !as.character(S) %in% names(partitions))
    stop("S must select one saved partition")
  partition <- partitions[[as.character(S)]]
  d <- partition$design
  if (!is.list(d) || d$n != length(idx) ||
      !identical(unname(d$A), unname(original$A[idx, , drop = FALSE])) ||
      length(partition$stratum) != length(idx))
    stop("Saved partition is not aligned with the matching result")
  # Previously saved full-decision fits did not include an eligibility field.
  original_active <- if (is.null(original$active)) matrix(TRUE, original$n, original$K) else original$active
  matching_active <- if (is.null(matching_input$active)) matrix(TRUE, original$n, original$K) else matching_input$active
  if (!identical(unname(original_active), unname(matching_active)))
    stop("Saved workflow input eligibility differs from the matching cohort")
  if (is.null(d$active)) d$active <- matrix(TRUE, d$n, d$K)
  if (!identical(unname(d$active), unname(original_active[idx, , drop = FALSE])))
    stop("Saved partition eligibility is not aligned with the matching result")
  if (is.null(d$rules) || !length(d$rules))
    stop("The saved partition must contain the candidate rules used for estimation")
  if (!is.null(original$rules)) {
    if (!is.list(original$rules) || !length(original$rules) ||
        is.null(names(original$rules)) || anyNA(names(original$rules)) ||
        anyDuplicated(names(original$rules)) ||
        !setequal(names(original$rules), names(d$rules)))
      stop("Full-cohort and saved partition regime names differ")
    for (g in names(d$rules)) {
      full_rule <- longitudinal_binary_matrix(original$rules[[g]], original$n, original$K,
                                               paste0("Full-cohort rule ", g))
      matched_rule <- longitudinal_binary_matrix(d$rules[[g]], length(idx), original$K,
                                                  paste0("Partition rule ", g))
      if (!identical(unname(full_rule[idx, , drop = FALSE]), unname(matched_rule)))
        stop("Full-cohort and saved partition regime actions differ: ", g)
    }
  }
  if (length(original$X) != length(d$X) ||
      !all(vapply(seq_along(d$X), function(k)
        identical(unname(d$X[[k]]), unname(original$X[[k]][idx, , drop = FALSE])), logical(1))))
    stop("Saved partition covariates do not match the selected original rows")
  reserved <- c("X", "Y", "A", "strata", "rules", "q_ref", "ratios", "active", "source_id")
  common <- list(Y = Y[idx], A = d$A, strata = partition$stratum,
                 rules = d$rules, active = d$active)
  if (method == "hajek") {
    control <- design_control(control, estimate_hajek_longitudinal, reserved)
    result <- do.call(estimate_hajek_longitudinal,
                     c(common, list(q_ref = d$q), control))
  } else if (hajek_boot) {
    control <- design_control(control, bootstrap_hajek, reserved)
    result <- do.call(bootstrap_hajek, c(common, list(q_ref = d$q, source_id = idx), control))
  } else {
    fitted <- NULL
    if (!is.null(predictions)) {
      if (!identical(as.character(prediction_ids), as.character(idx)))
        stop("prediction_ids must equal saved matched original row IDs in order")
      if (!is.null(history_bases)) stop("Do not supply history_bases with already fitted predictions")
    } else {
      if (!is.null(prediction_ids)) stop("prediction_ids requires predictions")
      if (original$K != 2L || any(!original_active))
        stop("Default external outcome fitting requires two active decisions; for other designs supply external predictions")
      if (is.null(original$rules) || !length(original$rules))
        stop("External training requires full-cohort rules in design_fit$input; matched-only rules are insufficient")
      train_idx <- setdiff(seq_len(original$n), idx)
      if (!length(train_idx)) stop("No unmatched training rows remain; supply independently fitted predictions")
      if (is.null(history_bases))
        stop("Supply complete pre-decision history_bases in original-row order, including the intended matching/stratification features; raw X is not substituted automatically")
      align <- function(z) { rownames(z) <- as.character(seq_len(original$n)); z }
      cohort <- list(id = seq_len(original$n), A = align(original$A), Y = Y,
        rules = lapply(original$rules, align), history_bases = history_bases)
      cohort <- external_two_stage_data(cohort, training = TRUE)
      train <- external_two_stage_subset(cohort, train_idx)
      target <- external_two_stage_subset(cohort, idx)
      if (method == "bootstrap") {
        control <- design_control(control, bootstrap_external_two_stage,
          c("train", "target", "strata", "q_ref", "ratios"))
        result <- do.call(bootstrap_external_two_stage,
          c(list(train = train, target = target, strata = partition$stratum, q_ref = d$q), control))
      } else {
        fitted <- fit_external_outcomes_two_stage(train, target)
        predictions <- fitted$predictions
      }
    }
    if (method == "augmented") {
      control <- design_control(control, estimate_augmented_variance_longitudinal,
        c(reserved, "predictions"))
      result <- do.call(estimate_augmented_variance_longitudinal,
        c(common, list(predictions = predictions, q_ref = d$q), control))
      result$outcome_fit <- fitted
      result$prediction_ids <- idx
    }
  }
  result$design_link <- list(matched_index = idx, S = as.character(S),
                             n_original = original$n, n_matched = length(idx))
  result
}
