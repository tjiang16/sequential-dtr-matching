# Manuscript V13 Section 4.4: equations (18) and (15).
#
# This computes the displayed branch-stratum reference-design variance for
# supplied working predictions. It does not verify the assumptions that make
# that variance consistent. In particular, the fixed-function result requires
# predictions fitted externally or on an analysis-independent sample. The
# cross-fitting extension additionally assumes independent reference assignment
# across folds and convergence to fixed limits; cross-fitting alone does not
# establish those conditions. No model-fitting, matching-selection or target-
# population uncertainty is added here. This function intentionally preserves
# the existing augmented point-estimator API and numerical behavior.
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
      working_model_condition = paste(
        "Fixed working functions under reference assignment; the Appendix C.6",
        "cross-fitted extension additionally requires its fold randomization",
        "and convergence conditions. Supplying cross-fitted predictions alone",
        "does not establish those assumptions."),
      excludes = c("matching selection", "target moment estimation",
        "stratum construction", "additional working-model fitting uncertainty"))))
}
