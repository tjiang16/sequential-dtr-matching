## Regime-specific sequential stratification.
stratify_sample <- function(
    X1, X2, A1, A2,
    regime_rules = NULL,
    S,
    w_X1 = NULL,
    w_X2 = NULL,
    lambda_tc1  = 5,
    lambda_tc2a = 5,
    lambda_tc2b = 5,
    lambda_ratio = 5,
    lambda_regime = 10,
    b_fol_min = 0.25,
    C_reg_count = 5,
    b_cell_min = 0.75,
    C_rat = 1,
    ratio_stage1    = c(1, 1),
    ratio_stage2_a1 = c(1, 1),
    ratio_stage2_a0 = c(1, 1),
    max_iter   = 20L,
    tol        = 0.01,
    time_limit = 30,
    solver_threads = 1L,
    root_method = NULL,
    cumulative_history = TRUE,
    verbose    = TRUE,
    kmeans_nstart = 20L,
    size_bounds = c(0.75, 1.25),
    balance_extra_stage1 = NULL,
    balance_extra_stage2 = NULL,
    return_model = FALSE
) {
  # Dependencies are accessed by namespace; model construction needs no solver.
  
  stopifnot(is.matrix(X1), is.matrix(X2),
            length(A1) == nrow(X1),
            length(A2) == nrow(X1))
  
  n  <- nrow(X1)
  p1 <- ncol(X1)
  p2 <- ncol(X2)
  
  A1 <- as.integer(A1)
  A2 <- as.integer(A2)
  if (!is.numeric(S) || length(S) != 1L || !is.finite(S) ||
      S < 1 || S != floor(S)) {
    stop("S must be a positive integer number of strata.")
  }
  S <- as.integer(S)

  validate_count_ratio <- function(x, name) {
    if (!is.numeric(x) || length(x) != 2L || any(!is.finite(x)) ||
        any(x <= 0) || any(x != floor(x))) {
      stop(name, " must contain two positive integers (treated:control).")
    }
    as.integer(x)
  }
  ratio_stage1 <- validate_count_ratio(ratio_stage1, "ratio_stage1")
  ratio_stage2_a1 <- validate_count_ratio(
    ratio_stage2_a1, "ratio_stage2_a1"
  )
  ratio_stage2_a0 <- validate_count_ratio(
    ratio_stage2_a0, "ratio_stage2_a0"
  )
  
  rho1  <- ratio_stage1[2]    / ratio_stage1[1]
  rho21 <- ratio_stage2_a1[2] / ratio_stage2_a1[1]
  rho20 <- ratio_stage2_a0[2] / ratio_stage2_a0[1]
  q1  <- ratio_stage1[1]    / sum(ratio_stage1)
  q21 <- ratio_stage2_a1[1] / sum(ratio_stage2_a1)
  q20 <- ratio_stage2_a0[1] / sum(ratio_stage2_a0)
  
  if (is.null(regime_rules)) {
    G <- 0L
    regime_names <- character(0)
    regime_followers <- list()
    regime_weights <- list()
    regime_prop <- numeric(0)
    regime_follower_prop <- numeric(0)
  } else {
    if (!is.list(regime_rules) || length(regime_rules) == 0L) {
      stop("regime_rules must be NULL or a nonempty named list of A1/A2 rules.")
    }
    G <- length(regime_rules)
    regime_names <- names(regime_rules)
    if (is.null(regime_names) || any(regime_names == "")) {
      regime_names <- paste0("regime", seq_len(G))
    }
    regime_rules <- lapply(seq_along(regime_rules), function(g) {
      rule <- regime_rules[[g]]
      if (!is.list(rule) || is.null(rule$A1) || is.null(rule$A2) ||
          length(rule$A1) != n || length(rule$A2) != n) {
        stop("Each regime rule must contain A1 and A2 vectors of length n.")
      }
      g1 <- as.integer(rule$A1)
      g2 <- as.integer(rule$A2)
      if (anyNA(g1) || anyNA(g2) ||
          any(!g1 %in% 0:1) || any(!g2 %in% 0:1)) {
        stop("Regime-rule A1 and A2 values must be binary and nonmissing.")
      }
      list(A1 = g1, A2 = g2)
    })
    names(regime_rules) <- regime_names

    regime_followers <- lapply(regime_rules, function(rule) {
      as.numeric(A1 == rule$A1 & A2 == rule$A2)
    })
    regime_weights <- Map(function(rule, Ig) {
      p1_ref <- ifelse(rule$A1 == 1L, q1, 1 - q1)
      q2_ref <- ifelse(rule$A1 == 1L, q21, q20)
      p2_ref <- ifelse(rule$A2 == 1L, q2_ref, 1 - q2_ref)
      Ig / (p1_ref * p2_ref)
    }, regime_rules, regime_followers)
    regime_prop <- vapply(regime_weights, mean, numeric(1))
    regime_follower_prop <- vapply(regime_followers, mean, numeric(1))
    names(regime_prop) <- regime_names
    names(regime_follower_prop) <- regime_names
  }
  
  stopifnot(is.numeric(b_fol_min), length(b_fol_min) == 1L,
            is.finite(b_fol_min), b_fol_min > 0, b_fol_min <= 1)
  stopifnot(is.numeric(C_reg_count), length(C_reg_count) == 1L,
            is.finite(C_reg_count), C_reg_count >= 0)
  stopifnot(is.numeric(b_cell_min), length(b_cell_min) == 1L,
            is.finite(b_cell_min), b_cell_min > 0, b_cell_min <= 1)
  stopifnot(is.numeric(C_rat), length(C_rat) == 1L,
            is.finite(C_rat), C_rat >= 0)
  stopifnot(is.numeric(kmeans_nstart), length(kmeans_nstart) == 1L,
            is.finite(kmeans_nstart), kmeans_nstart >= 1)
  kmeans_nstart <- as.integer(kmeans_nstart)
  stopifnot(is.numeric(lambda_ratio), length(lambda_ratio) == 1L,
            is.finite(lambda_ratio), lambda_ratio >= 0)
  stopifnot(is.numeric(solver_threads), length(solver_threads) == 1L,
            is.finite(solver_threads), solver_threads >= 1)
  solver_threads <- as.integer(solver_threads)
  if (!is.null(root_method)) {
    stopifnot(is.numeric(root_method), length(root_method) == 1L,
              is.finite(root_method), root_method %in% c(-1L, 0L, 1L, 2L, 3L, 4L, 5L))
    root_method <- as.integer(root_method)
  }
  if (!is.logical(cumulative_history) || length(cumulative_history) != 1L ||
      is.na(cumulative_history)) {
    stop("cumulative_history must be TRUE or FALSE.")
  }

  ## Every regime-relevant branch-stratum cell
  ## must contain a nonvanishing number of full-path regime followers.
  follower_cell_specs <- list()
  add_follower_cell <- function(g, decision, branch, mask) {
    total <- sum(mask)
    minimum <- max(2L, floor(b_fol_min * total / S))
    follower_cell_specs[[length(follower_cell_specs) + 1L]] <<- list(
      regime = regime_names[g],
      decision = as.integer(decision),
      branch = as.character(branch),
      mask = as.logical(mask),
      total = as.integer(total),
      minimum = as.integer(minimum)
    )
  }

  if (G > 0L) {
    for (g in seq_len(G)) {
      Ig <- regime_followers[[g]] > 0.5
      rule <- regime_rules[[g]]
      add_follower_cell(g, decision = 1L, branch = "empty", mask = Ig)

      prefix_follower <- A1 == rule$A1
      for (a in 0:1) {
        if (any(prefix_follower & A1 == a)) {
          add_follower_cell(
            g,
            decision = 2L,
            branch = paste0("A1=", a),
            mask = Ig & A1 == a
          )
        }
      }
    }

    infeasible_cells <- vapply(follower_cell_specs, function(cell) {
      cell$total < S * cell$minimum
    }, logical(1))
    if (any(infeasible_cells)) {
      detail <- vapply(
        follower_cell_specs[infeasible_cells],
        function(cell) paste0(
          cell$regime, "/k", cell$decision, "/", cell$branch,
          ": total=", cell$total,
          ", required=", S * cell$minimum,
          " (", cell$minimum, " per stratum)"
        ),
        character(1)
      )
      stop(
        "The support specification follower-count constraints are infeasible for S=",
        S, " and b_fol_min=", b_fol_min, ". ",
        paste(detail, collapse = "; "), "."
      )
    }
  }
  
  make_z <- function(M) {
    cs <- colMeans(M, na.rm = TRUE)
    ss <- apply(M, 2, sd, na.rm = TRUE)
    ss[ss == 0] <- 1
    scale(M, center = cs, scale = ss)
  }
  
  X1z <- make_z(X1)
  X2z <- make_z(X2)
  
  ## ---------- weighted Phi for clustering distance ----------
  if (is.null(w_X1)) w_X1 <- rep(1, p1)
  if (is.null(w_X2)) w_X2 <- rep(1, p2)
  
  stopifnot(length(w_X1) == p1)
  stopifnot(length(w_X2) == p2)
  stopifnot(all(w_X1 >= 0), all(w_X2 >= 0))

  ## At the second decision point, optionally balance either the complete
  ## observed history (X1, X2) or only the current time-2 covariates X2.
  X_history_z <- if (cumulative_history) cbind(X1z, X2z) else X2z
  w_history <- if (cumulative_history) c(w_X1, w_X2) else w_X2
  p_history <- ncol(X_history_z)
  history_names <- if (cumulative_history) {
    c(
      if (is.null(colnames(X1))) paste0("X1_", seq_len(p1)) else colnames(X1),
      if (is.null(colnames(X2))) paste0("X2_", seq_len(p2)) else colnames(X2)
    )
  } else {
    if (is.null(colnames(X2))) paste0("X2_", seq_len(p2)) else colnames(X2)
  }
  
  ## Enrich balance constraints only; preserve the clustering distance.
  extra1z <- standardize_balance_features(balance_extra_stage1, n, TRUE)
  extra2z <- standardize_balance_features(balance_extra_stage2, n, TRUE)
  balance1z <- cbind(X1z, extra1z)
  balance1_weights <- c(w_X1, rep(1, ncol(extra1z)))
  p_balance1 <- ncol(balance1z)
  X_history_z <- cbind(X_history_z, extra2z)
  w_history <- c(w_history, rep(1, ncol(extra2z)))
  history_names <- c(history_names, colnames(extra2z))
  p_history <- ncol(X_history_z)

  Phi <- cbind(
    sweep(X1z, 2, sqrt(w_X1), "*"),
    sweep((A1 == 1L) * X2z, 2, sqrt(w_X2), "*"),
    sweep((A1 == 0L) * X2z, 2, sqrt(w_X2), "*")
  )
  
  d <- ncol(Phi)
  
  set.seed(1)
  km <- kmeans(Phi, centers = S, nstart = kmeans_nstart, iter.max = 100)
  Ct <- km$centers
  
  ## variable layout
  n_z       <- n * S
  n_stc1    <- p_balance1 * S
  n_stc2a   <- p_history * S
  n_stc2b   <- p_history * S
  n_srat1   <- S
  n_srat2a  <- S
  n_srat2b  <- S
  n_sregime <- G  * S
  
  off_stc1    <- n_z
  off_stc2a   <- off_stc1 + n_stc1
  off_stc2b   <- off_stc2a + n_stc2a
  off_srat1   <- off_stc2b + n_stc2b
  off_srat2a  <- off_srat1 + n_srat1
  off_srat2b  <- off_srat2a + n_srat2a
  off_sregime <- off_srat2b + n_srat2b
  
  n_var <- n_z + n_stc1 + n_stc2a + n_stc2b +
    n_srat1 + n_srat2a + n_srat2b + n_sregime
  
  vtype <- c(rep("B", n_z),
             rep("C", n_var - n_z))
  
  lb <- rep(0, n_var)
  ub <- c(rep(1, n_z),
          rep(Inf, n_stc1 + n_stc2a + n_stc2b),
          rep(C_rat, n_srat1 + n_srat2a + n_srat2b),
          rep(C_reg_count, n_sregime))
  
  z_index <- function(i, t) {
    (i - 1L) * S + t
  }
  stc1_index <- function(j, t) {
    off_stc1 + (j - 1L) * S + t
  }
  stc2a_index <- function(k, t) {
    off_stc2a + (k - 1L) * S + t
  }
  stc2b_index <- function(k, t) {
    off_stc2b + (k - 1L) * S + t
  }
  srat1_index <- function(t) {
    off_srat1 + t
  }
  srat2a_index <- function(t) {
    off_srat2a + t
  }
  srat2b_index <- function(t) {
    off_srat2b + t
  }
  sregime_index <- function(g, t) {
    off_sregime + (g - 1L) * S + t
  }
  
  A_i_list <- list()
  A_j_list <- list()
  A_x_list <- list()
  n_constraint <- 0L
  rhs    <- numeric(0)
  sense  <- character(0)
  
  add_row <- function(j_idx, x_val, sense_char, rhs_val) {
    n_constraint <<- n_constraint + 1L
    keep <- x_val != 0
    A_i_list[[n_constraint]] <<- rep.int(n_constraint, sum(keep))
    A_j_list[[n_constraint]] <<- as.integer(j_idx[keep])
    A_x_list[[n_constraint]] <<- as.numeric(x_val[keep])
    rhs   <<- c(rhs, rhs_val)
    sense <<- c(sense, sense_char)
  }
  
  ## each unit assigned to exactly one stratum
  for (i in 1:n) {
    idx <- sapply(1:S, function(t) z_index(i, t))
    add_row(idx, rep(1, S), "=", 1)
  }
  
  ## Stage 1: T approx C on X1
  for (j in seq_len(p_balance1)) {
    xj <- balance1z[, j]
    W1 <- sqrt(balance1_weights[j]) * (rho1 * A1 * xj - (1 - A1) * xj)
    for (t in 1:S) {
      z_idx <- sapply(1:n, function(i) z_index(i, t))
      s_idx <- stc1_index(j, t)
      
      add_row(c(z_idx, s_idx), c(W1,  -1), "<", 0)
      add_row(c(z_idx, s_idx), c(-W1, -1), "<", 0)
    }
  }
  
  ## Stage 2: T approx C on cumulative history (X1, X2) within A1 = 1
  for (k in seq_len(p_history)) {
    hk <- X_history_z[, k]
    W21 <- sqrt(w_history[k]) * (
      rho21 * A1 * A2 * hk - A1 * (1 - A2) * hk
    )
    
    for (t in 1:S) {
      z_idx <- sapply(1:n, function(i) z_index(i, t))
      s_idx <- stc2a_index(k, t)
      
      add_row(c(z_idx, s_idx), c(W21,  -1), "<", 0)
      add_row(c(z_idx, s_idx), c(-W21, -1), "<", 0)
    }
  }
  
  ## Stage 2: T approx C on cumulative history (X1, X2) within A1 = 0
  for (k in seq_len(p_history)) {
    hk <- X_history_z[, k]
    W20 <- sqrt(w_history[k]) * (
      rho20 * (1 - A1) * A2 * hk -
        (1 - A1) * (1 - A2) * hk
    )
    for (t in 1:S) {
      z_idx <- sapply(1:n, function(i) z_index(i, t))
      s_idx <- stc2b_index(k, t)
      
      add_row(c(z_idx, s_idx), c(W20,  -1), "<", 0)
      add_row(c(z_idx, s_idx), c(-W20, -1), "<", 0)
    }
  }

  ## Bounded treatment-count discrepancies relative to the reference design.
  ## These imply |q_hat - q| <= C_rat / branch_size in every stratum.
  for (t in 1:S) {
    z_idx <- sapply(1:n, function(i) z_index(i, t))

    s_idx <- srat1_index(t)
    D_rat1 <- A1 - q1
    add_row(c(z_idx, s_idx), c(D_rat1, -1), "<", 0)
    add_row(c(z_idx, s_idx), c(-D_rat1, -1), "<", 0)

    s_idx <- srat2a_index(t)
    D_rat2a <- A1 * (A2 - q21)
    add_row(c(z_idx, s_idx), c(D_rat2a, -1), "<", 0)
    add_row(c(z_idx, s_idx), c(-D_rat2a, -1), "<", 0)

    s_idx <- srat2b_index(t)
    D_rat2b <- (1 - A1) * (A2 - q20)
    add_row(c(z_idx, s_idx), c(D_rat2b, -1), "<", 0)
    add_row(c(z_idx, s_idx), c(-D_rat2b, -1), "<", 0)
  }
  
  ## Overall stratum size and the k = 1 empty-history branch
  ## each have a lower bound. Their intersection is the larger lower bound.
  n_min <- if (is.null(size_bounds)) {
    1L
  } else {
    max(1L, floor(size_bounds[1] * n / S))
  }
  n_cell_stage1 <- max(1L, floor(b_cell_min * n / S))
  overall_stratum_min <- max(n_min, n_cell_stage1)
  if (n < S * overall_stratum_min) {
    stop("The overall stratum and k=1 branch-cell lower bounds are infeasible.")
  }

  for (t in seq_len(S)) {
    z_idx <- vapply(seq_len(n), function(i) z_index(i, t), integer(1))
    add_row(z_idx, rep(1, n), ">", overall_stratum_min)
  }

  ## Every second-stage history branch must have a nonvanishing share in
  ## every stratum. For two time points, the branches are A1 = 1 and A1 = 0.
  idx_A1_1 <- which(A1 == 1L)
  idx_A1_0 <- which(A1 == 0L)
  if (length(idx_A1_1) < S || length(idx_A1_0) < S) {
    stop("Each A1 branch must contain at least S units to appear in every stratum.")
  }

  n_cell_A1_1 <- max(1L, floor(b_cell_min * length(idx_A1_1) / S))
  n_cell_A1_0 <- max(1L, floor(b_cell_min * length(idx_A1_0) / S))

  for (t in 1:S) {
    z_idx_A1_1 <- sapply(idx_A1_1, function(i) z_index(i, t))
    z_idx_A1_0 <- sapply(idx_A1_0, function(i) z_index(i, t))

    add_row(z_idx_A1_1, rep(1, length(z_idx_A1_1)), ">", n_cell_A1_1)
    add_row(z_idx_A1_0, rep(1, length(z_idx_A1_0)), ">", n_cell_A1_0)
  }

  ## Hard branch-stratum regime-follower lower bounds.
  if (G > 0) {
    if (verbose) {
      cat(
        "Regime follower lower-bound constant b_fol_min =", b_fol_min,
        "and regime-weight cap C_reg_count =", C_reg_count, "\n"
      )
    }

    for (cell in follower_cell_specs) {
      idx_followers <- which(cell$mask)
      for (t in seq_len(S)) {
        z_idx_followers <- vapply(
          idx_followers,
          function(i) z_index(i, t),
          integer(1)
        )
        add_row(
          z_idx_followers,
          rep(1, length(z_idx_followers)),
          ">",
          cell$minimum
        )
      }
    }

    ## Reference-weight totals are approximately proportional to stratum size.
    for (g in seq_len(G)) {
      Wg <- regime_weights[[g]]
      d_g <- regime_prop[g]
      centered_Wg <- Wg - d_g
      for (t in seq_len(S)) {
        z_idx <- sapply(1:n, function(i) z_index(i, t))
        s_idx <- sregime_index(g, t)
        add_row(
          c(z_idx, s_idx),
          c(centered_Wg, -1),
          "<",
          0
        )
        add_row(
          c(z_idx, s_idx),
          c(-centered_Wg, -1),
          "<",
          0
        )
      }
    }
  }
  A_base <- Matrix::sparseMatrix(
    i = unlist(A_i_list, use.names = FALSE),
    j = unlist(A_j_list, use.names = FALSE),
    x = unlist(A_x_list, use.names = FALSE),
    dims = c(n_constraint, n_var)
  )
  
  history_obj     <- numeric(0)
  history_dist    <- numeric(0)
  history_penalty <- numeric(0)
  history_shift   <- numeric(0)
  history_gap     <- numeric(0)
  history_runtime <- numeric(0)
  
  last_res        <- NULL
  last_assignment <- NULL
  
  params <- list(
    OutputFlag = as.integer(verbose),
    TimeLimit  = time_limit,
    MIPGap     = 1e-4,
    Threads    = solver_threads
  )
  if (!is.null(root_method)) params$Method <- root_method
  
  for (iter in 1:max_iter) {
    
    a2 <- rowSums(Phi^2)
    b2 <- rowSums(Ct^2)
    D  <- outer(a2, b2, "+") - 2 * (Phi %*% t(Ct))
    obj_z <- as.numeric(t(D))
    
    obj <- c(
      obj_z,
      rep(lambda_tc1,  n_stc1),
      rep(lambda_tc2a, n_stc2a),
      rep(lambda_tc2b, n_stc2b),
      rep(lambda_ratio, n_srat1 + n_srat2a + n_srat2b),
      rep(lambda_regime, n_sregime)
    )
    
    model <- list(
      A          = A_base,
      obj        = obj,
      rhs        = rhs,
      sense      = sense,
      vtype      = vtype,
      lb         = lb,
      ub         = ub,
      modelsense = "min"
    )

    if (!is.null(last_res) && !is.null(last_res$x) &&
        length(last_res$x) == length(obj)) {
      model$start <- last_res$x
    }
    
    if (return_model) return(model)
    res <- gurobi::gurobi(model, params)
    
    if (verbose) cat("Iter", iter, "status:", res$status, "\n")

    if (is.null(res$x)) {
      stop(errorCondition(
        paste0("Stratification returned no feasible incumbent (status=", res$status,
               "); check the constraints and the time limit."),
        solver_status = res$status, class = "design_no_incumbent"
      ))
    }
    
    sol <- res$x
    z_sol <- sol[1:n_z]
    m_mat <- matrix(z_sol, nrow = n, ncol = S, byrow = TRUE)
    
    dist_val <- sum(D * m_mat)
    
    pen_val <- 
      sum(sol[(off_stc1 + 1):(off_stc1 + n_stc1)]) * lambda_tc1 +
      sum(sol[(off_stc2a + 1):(off_stc2a + n_stc2a)]) * lambda_tc2a +
      sum(sol[(off_stc2b + 1):(off_stc2b + n_stc2b)]) * lambda_tc2b +
      sum(sol[(off_srat1 + 1):(off_srat2b + n_srat2b)]) * lambda_ratio
    
    if (G > 0) {
      pen_val <- pen_val +
        sum(sol[(off_sregime + 1):(off_sregime + n_sregime)]) * lambda_regime
    }
    
    obj_val <- dist_val + pen_val
    
    history_dist[iter]    <- dist_val
    history_penalty[iter] <- pen_val
    history_obj[iter]     <- obj_val
    history_gap[iter]     <- if (is.null(res$mipgap)) NA_real_ else res$mipgap
    history_runtime[iter] <- if (is.null(res$runtime)) NA_real_ else res$runtime
    
    Ct_new <- matrix(0, nrow = S, ncol = d)
    
    for (t in 1:S) {
      idx_t <- which(m_mat[, t] > 0.5)
      
      if (length(idx_t) == 0L) {
        Ct_new[t, ] <- Ct[t, ]
      } else {
        Ct_new[t, ] <- colMeans(Phi[idx_t, , drop = FALSE])
      }
    }
    
    center_shift <- max(rowSums((Ct_new - Ct)^2))
    history_shift[iter] <- center_shift
    
    if (verbose) {
      cat(sprintf(
        "  total obj = %.4f, distance = %.4f, penalty = %.4f, shift = %.6f\n",
        obj_val, dist_val, pen_val, center_shift
      ))
    }
    
    Ct <- Ct_new
    last_res <- res
    last_assignment <- m_mat
    
    if (center_shift < tol) break
  }
  
  sol <- last_res$x
  
  s_tc1_vals  <- sol[(off_stc1 + 1):(off_stc1 + n_stc1)]
  s_tc2a_vals <- sol[(off_stc2a + 1):(off_stc2a + n_stc2a)]
  s_tc2b_vals <- sol[(off_stc2b + 1):(off_stc2b + n_stc2b)]
  s_rat1_vals <- sol[(off_srat1 + 1):(off_srat1 + n_srat1)]
  s_rat2a_vals <- sol[(off_srat2a + 1):(off_srat2a + n_srat2a)]
  s_rat2b_vals <- sol[(off_srat2b + 1):(off_srat2b + n_srat2b)]
  stratum_size <- colSums(last_assignment)

  branch_count <- rbind(
    "A1=1" = as.numeric(crossprod(A1, last_assignment)),
    "A1=0" = as.numeric(crossprod(1 - A1, last_assignment))
  )
  path_count <- rbind(
    "11" = as.numeric(crossprod(A1 * A2, last_assignment)),
    "10" = as.numeric(crossprod(A1 * (1 - A2), last_assignment)),
    "01" = as.numeric(crossprod((1 - A1) * A2, last_assignment)),
    "00" = as.numeric(crossprod((1 - A1) * (1 - A2), last_assignment))
  )
  colnames(branch_count) <- paste0("Stratum", seq_len(S))
  colnames(path_count) <- paste0("Stratum", seq_len(S))

  ratio_discrepancy <- rbind(
    stage1 = branch_count["A1=1", ] - q1 * stratum_size,
    stage2_A1_1 = path_count["11", ] - q21 * branch_count["A1=1", ],
    stage2_A1_0 = path_count["01", ] - q20 * branch_count["A1=0", ]
  )
  colnames(ratio_discrepancy) <- paste0("Stratum", seq_len(S))
  
  if (G > 0) {
    s_regime_vals <- sol[(off_sregime + 1):(off_sregime + n_sregime)]
    slack_regime <- matrix(
      s_regime_vals,
      nrow = G,
      ncol = S,
      byrow = TRUE,
      dimnames = list(names(regime_prop), paste0("Stratum", seq_len(S)))
    )
    follower_count <- do.call(rbind, lapply(regime_followers, function(Ig) {
      as.numeric(crossprod(Ig, last_assignment))
    }))
    rownames(follower_count) <- names(regime_prop)
    colnames(follower_count) <- paste0("Stratum", seq_len(S))
    
    follower_prop <- sweep(follower_count, 2, stratum_size, "/")
    follower_prop[, stratum_size == 0] <- NA_real_
    follower_discrepancy <- follower_count -
      outer(regime_follower_prop, stratum_size)
    regime_weight_total <- do.call(rbind, lapply(regime_weights, function(Wg) {
      as.numeric(crossprod(Wg, last_assignment))
    }))
    rownames(regime_weight_total) <- regime_names
    colnames(regime_weight_total) <- paste0("Stratum", seq_len(S))
    regime_weight_discrepancy <- regime_weight_total -
      outer(regime_prop, stratum_size)

    follower_cell_count <- do.call(rbind, lapply(
      follower_cell_specs,
      function(cell) {
        counts <- as.numeric(crossprod(as.numeric(cell$mask), last_assignment))
        data.frame(
          regime = cell$regime,
          decision = cell$decision,
          branch = cell$branch,
          stratum = seq_len(S),
          count = counts,
          total = cell$total,
          minimum = cell$minimum,
          support_ok = counts >= cell$minimum,
          stringsAsFactors = FALSE
        )
      }
    ))
  } else {
    slack_regime <- NULL
    follower_count <- NULL
    follower_prop <- NULL
    follower_discrepancy <- NULL
    regime_weight_total <- NULL
    regime_weight_discrepancy <- NULL
    follower_cell_count <- NULL
  }
  
  list(
    centers         = Ct,
    assignment      = last_assignment,
    stratum         = max.col(last_assignment),
    status          = last_res$status,
    objective       = history_obj[length(history_obj)],
    history_obj     = history_obj,
    history_dist    = history_dist,
    history_penalty = history_penalty,
    history_shift   = history_shift,
    history_gap     = history_gap,
    history_runtime = history_runtime,
    slack_tc1       = matrix(s_tc1_vals, nrow = p_balance1, ncol = S, byrow = TRUE,
                            dimnames = list(colnames(balance1z), paste0("Stratum", seq_len(S)))),
    slack_tc2_a1    = matrix(
      s_tc2a_vals,
      nrow = p_history,
      ncol = S,
      byrow = TRUE,
      dimnames = list(history_names, paste0("Stratum", seq_len(S)))
    ),
    slack_tc2_a0    = matrix(
      s_tc2b_vals,
      nrow = p_history,
      ncol = S,
      byrow = TRUE,
      dimnames = list(history_names, paste0("Stratum", seq_len(S)))
    ),
    slack_ratio_stage1 = s_rat1_vals,
    slack_ratio_stage2_a1 = s_rat2a_vals,
    slack_ratio_stage2_a0 = s_rat2b_vals,
    slack_regime    = slack_regime,
    follower_count  = follower_count,
    follower_prop   = follower_prop,
    follower_discrepancy = follower_discrepancy,
    follower_cell_count = follower_cell_count,
    follower_support_ok = if (is.null(follower_cell_count)) {
      TRUE
    } else {
      all(follower_cell_count$support_ok)
    },
    regime_weight_total = regime_weight_total,
    regime_weight_discrepancy = regime_weight_discrepancy,
    stratum_size    = stratum_size,
    branch_count    = branch_count,
    path_count      = path_count,
    ratio_discrepancy = ratio_discrepancy,
    reference_ratios = list(
      stage1 = ratio_stage1,
      stage2_a1 = ratio_stage2_a1,
      stage2_a0 = ratio_stage2_a0
    ),
    reference_probabilities = c(
      stage1 = q1,
      stage2_a1 = q21,
      stage2_a0 = q20
    ),
    stratum_min     = n_min,
    branch_min      = c(
      "k1/empty" = n_cell_stage1,
      "k2/A1=1" = n_cell_A1_1,
      "k2/A1=0" = n_cell_A1_0
    ),
    path_support_ok = all(path_count > 0),
    target_follower_prop = regime_follower_prop,
    target_reference_weight_mean = regime_prop,
    C_reg_count     = C_reg_count,
    b_cell_min      = b_cell_min,
    b_fol_min       = b_fol_min,
    C_rat           = C_rat,
    kmeans_nstart   = kmeans_nstart,
    size_bounds     = size_bounds,
    cumulative_history = cumulative_history,
    w_X1            = w_X1,
    w_X2            = w_X2
  )
}
