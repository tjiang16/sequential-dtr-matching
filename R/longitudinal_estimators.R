# V11 Sections 3.4 and 4.3, equations (9)--(11) and (15).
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
