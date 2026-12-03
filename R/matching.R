# Sequential matching model construction, solving, and diagnostics.

matching_solver_control <- function(time_limit, work_limit = NULL, log_file = NULL) {
  budget <- if (is.null(work_limit)) time_limit else work_limit
  stopifnot(is.numeric(budget), length(budget) == 1L, is.finite(budget), budget > 0)
  params <- list(Threads = 1L, Seed = 0L, MIPFocus = 0L, OutputFlag = 1L)
  if (is.null(work_limit)) params$TimeLimit <- budget else params$WorkLimit <- budget
  if (!is.null(log_file)) {
    stopifnot(is.character(log_file), length(log_file) == 1L, nzchar(log_file))
    params$LogToConsole <- 0L
    params$LogFile <- log_file
  }
  params
}

check_matching_solution <- function(model, result, n) {
  v <- result$x
  if (is.null(v) || length(v) != length(model$obj) || any(!is.finite(v)))
    return(list(valid = FALSE, max_violation = NA_real_))
  lhs <- as.numeric(model$A %*% v)
  violation <- ifelse(model$sense == "=", abs(lhs - model$rhs),
    ifelse(model$sense == "<", pmax(lhs - model$rhs, 0), pmax(model$rhs - lhs, 0)))
  worst <- max(c(violation, pmax(model$lb - v, 0), pmax(v - model$ub, 0),
                 abs(v[seq_len(n)] - round(v[seq_len(n)]))))
  list(valid = is.finite(worst) && worst <= 1e-5, max_violation = worst)
}

extract_matching_diagnostics <- function(fit) {
  list(result = fit$result[intersect(c("status", "objval", "objbound", "mipgap",
    "runtime", "work", "nodecount"), names(fit$result))],
    retained = length(fit$matched_index), feasibility_check = fit$feasibility_check,
    solver_params = fit$solver_params)
}

add_balance_constraints <- function(model, n, weights, penalty, cap) {
  ## Append balance slacks only; existing target rows/variables are untouched.
  p <- ncol(weights)
  if (!p) return(model)
  stopifnot(nrow(weights) == n, all(is.finite(weights)),
            length(penalty) %in% c(1L, p), all(is.finite(penalty)),
            all(penalty >= 0), length(cap) == 1L, !is.na(cap), cap >= 0)
  old <- length(model$obj)
  zero <- function(nr, nc) Matrix::Matrix(0, nr, nc, sparse = TRUE)
  old_A <- cbind(Matrix::Matrix(model$A, sparse = TRUE), zero(nrow(model$A), p))
  w <- cbind(Matrix::Matrix(t(weights), sparse = TRUE), zero(p, old - n))
  model$A <- rbind(old_A, cbind(w, -Matrix::Diagonal(p)),
                  cbind(-w, -Matrix::Diagonal(p)))
  model$obj <- c(model$obj, -rep(penalty, length.out = p))
  model$rhs <- c(model$rhs, rep(0, 2L * p))
  model$sense <- c(model$sense, rep("<", 2L * p))
  model$vtype <- c(model$vtype, rep("C", p))
  model$lb <- c(model$lb, rep(0, p))
  model$ub <- c(model$ub, rep(cap, p))
  model
}

match_stage_one <- function(
    X, A1,
    lambda = c(0.1, 0.1),
    time_limit = 100,
    scale_X = TRUE,
    target_X1_mean = NULL,
    ratio = c(1, 1),
    diagnose = TRUE,
    cap1 = NULL,
    cap2 = NULL,
    balance_extra = NULL,
    return_model = FALSE,
    work_limit = NULL,
    log_file = NULL
) {
  stopifnot(is.matrix(X), length(A1) == nrow(X))
  stopifnot(is.numeric(lambda), length(lambda) == 2L,
            all(is.finite(lambda)), all(lambda >= 0))
  stopifnot(is.numeric(ratio), length(ratio) == 2L,
            all(is.finite(ratio)), all(ratio > 0))
  if (any(ratio != floor(ratio))) {
    stop("ratio must contain two positive integers (treated:control).")
  }

  n <- nrow(X)
  p <- ncol(X)
  A1 <- as.integer(A1)
  if (anyNA(A1) || any(!A1 %in% 0:1)) {
    stop("A1 must be a binary vector without missing values.")
  }

  if (!is.null(target_X1_mean) &&
      (!is.numeric(target_X1_mean) || length(target_X1_mean) != p ||
       any(!is.finite(target_X1_mean)))) {
    stop("target_X1_mean must be NULL or a finite numeric vector of length ", p, ".")
  }

  if (scale_X) {
    X_center <- colMeans(X)
    X_scale <- apply(X, 2, sd)
    X_scale[!is.finite(X_scale) | X_scale == 0] <- 1
    X_work <- sweep(sweep(X, 2, X_center, "-"), 2, X_scale, "/")
    target_work <- if (is.null(target_X1_mean)) {
      NULL
    } else {
      (target_X1_mean - X_center) / X_scale
    }
  } else {
    X_work <- X
    target_work <- target_X1_mean
  }

  nvars <- n + 2L * p
  rows <- list()
  rhs <- numeric()
  sense <- character()

  add_row <- function(coef, sense_value = "<", rhs_value = 0) {
    rows[[length(rows) + 1L]] <<- coef
    sense <<- c(sense, sense_value)
    rhs <<- c(rhs, rhs_value)
  }

  alpha <- ratio[1]
  beta <- ratio[2]
  rho <- beta / alpha

  for (j in seq_len(p)) {
    xj <- X_work[, j]
    target_j <- if (is.null(target_work)) mean(xj) else target_work[j]
    balance_weight <- rho * A1 * xj - (1 - A1) * xj
    target_weight <- xj - target_j

    row <- numeric(nvars)
    row[seq_len(n)] <- balance_weight
    row[n + j] <- -1
    add_row(row)

    row <- numeric(nvars)
    row[seq_len(n)] <- -balance_weight
    row[n + j] <- -1
    add_row(row)

    row <- numeric(nvars)
    row[seq_len(n)] <- target_weight
    row[n + p + j] <- -1
    add_row(row)

    row <- numeric(nvars)
    row[seq_len(n)] <- -target_weight
    row[n + p + j] <- -1
    add_row(row)
  }

  # Enforce treated:control count ratio alpha:beta.
  row <- numeric(nvars)
  row[seq_len(n)] <- beta * A1 - alpha * (1 - A1)
  add_row(row, "=", 0)

  upper <- rep(Inf, nvars)
  validate_cap <- function(cap, name) {
    if (is.null(cap)) return(rep(Inf, p))
    if (length(cap) == 1L) cap <- rep(cap, p)
    if (!is.numeric(cap) || length(cap) != p ||
        any(!is.finite(cap)) || any(cap < 0)) {
      stop(name, " must be NULL, a nonnegative scalar, or a finite vector of length ", p, ".")
    }
    cap
  }
  upper[n + seq_len(p)] <- validate_cap(cap1, "cap1")
  upper[n + p + seq_len(p)] <- validate_cap(cap2, "cap2")

  model <- list(
    A = Matrix::Matrix(do.call(rbind, rows), sparse = TRUE),
    obj = c(rep(1, n), rep(-lambda[1], p), rep(-lambda[2], p)),
    modelsense = "max",
    rhs = rhs,
    sense = sense,
    vtype = c(rep("B", n), rep("C", 2L * p)),
    lb = rep(0, nvars),
    ub = upper
  )
  extra <- standardize_balance_features(balance_extra, n, scale_X)
  model <- add_balance_constraints(
    model, n, sweep(extra, 1L, rho * A1 - (1 - A1), "*"),
    lambda[1], if (is.null(cap1)) Inf else cap1[1]
  )
  if (return_model) return(model)
  solver_params <- matching_solver_control(time_limit, work_limit, log_file)
  if (is.null(work_limit)) solver_params$InfUnbdInfo <- as.integer(diagnose)
  result <- gurobi::gurobi(model, solver_params)

  if (is.null(result$x)) {
    if (diagnose) {
      try(gurobi::gurobi_write(model, "model.lp"), silent = TRUE)
      message("No solution. Wrote model.lp. Consider relaxing penalties, caps, or ratio.")
    }
    stop("Gurobi returned no solution.")
  }

  checked <- check_matching_solution(model, result, n)
  if (!checked$valid) stop("Stage-1 incumbent failed independent feasibility check.")
  solution <- result$x
  list(
    result = result,
    feasibility_check = checked,
    solver_params = solver_params,
    matched_index = which(solution[seq_len(n)] > 0.5),
    s = solution[seq_len(n)],
    delta1 = solution[n + seq_len(p)],
    delta2 = solution[n + p + seq_len(p)],
    rhs_used = rhs,
    sense_used = sense,
    ratio = ratio,
    lambda = lambda,
    scale_X = scale_X,
    target_X1_mean = target_X1_mean,
    target_X1_work = target_work
  )
}

match_stage_two <- function(
    X1, X2, A1, A2,
    index1, index3,
    target_X1_mean = NULL,
    target_X2_a1_mean = NULL,
    target_X2_a0_mean = NULL,
    ratios = list(
      stage1    = c(1, 1),   # trt:ctrl for A1
      stage2_a1 = c(1, 1),   # trt:ctrl within A1=1 branch for A2
      stage2_a0 = c(1, 1)    # trt:ctrl within A1=0 branch for A2
    ),
    lambda1 = 0.1, # Stage-1: T ≈ C on X1
    lambda2 = 0.1, # Stage-1: M ≈ W on X1
    lambda3X = 5,  # Stage-2 (A1=1): T ≈ C on X1
    lambda4X = 5,  # Stage-2 (A1=0): T ≈ C on X1
    lambda3Z = 5,  # Stage-2 (A1=1): T ≈ C on X2
    lambda4Z = 5,  # Stage-2 (A1=0): T ≈ C on X2
    C_bal = 5,
    C_tar = 5,
    time_limit = 500,
    scale_X = TRUE,
    balance_extra_stage1 = NULL,
    balance_extra_stage2 = NULL,
    lambda_extra_a1 = 3,
    lambda_extra_a0 = 0.1,
    return_model = FALSE,
    work_limit = NULL,
    log_file = NULL
) {
  # --------- Basic checks ---------
  stopifnot(is.matrix(X1), is.matrix(X2))
  n1 <- nrow(X1)
  p1 <- ncol(X1)
  p2 <- ncol(X2)
  stopifnot(nrow(X2) == n1, length(A1) == n1, length(A2) == n1)

  validate_target <- function(x, p, name) {
    if (!is.null(x) &&
        (!is.numeric(x) || length(x) != p || any(!is.finite(x)))) {
      stop(name, " must be NULL or a finite numeric vector of length ", p, ".")
    }
  }
  validate_target(target_X1_mean, p1, "target_X1_mean")
  validate_target(target_X2_a1_mean, p2, "target_X2_a1_mean")
  validate_target(target_X2_a0_mean, p2, "target_X2_a0_mean")
  if (xor(is.null(target_X2_a1_mean), is.null(target_X2_a0_mean))) {
    stop("target_X2_a1_mean and target_X2_a0_mean must be supplied together.")
  }
  stopifnot(is.numeric(C_bal), length(C_bal) == 1L,
            is.finite(C_bal), C_bal >= 0)
  stopifnot(is.numeric(C_tar), length(C_tar) == 1L,
            is.finite(C_tar), C_tar >= 0)

  ratio_names <- c("stage1", "stage2_a1", "stage2_a0")
  if (!is.list(ratios) || !all(ratio_names %in% names(ratios))) {
    stop("ratios must contain stage1, stage2_a1, and stage2_a0.")
  }
  validate_count_ratio <- function(x, name) {
    if (!is.numeric(x) || length(x) != 2L || any(!is.finite(x)) ||
        any(x <= 0) || any(x != floor(x))) {
      stop(name, " must contain two positive integers (treated:control).")
    }
    as.integer(x)
  }
  ratios <- lapply(ratios[ratio_names], function(x) x)
  ratios$stage1 <- validate_count_ratio(ratios$stage1, "ratios$stage1")
  ratios$stage2_a1 <- validate_count_ratio(
    ratios$stage2_a1, "ratios$stage2_a1"
  )
  ratios$stage2_a0 <- validate_count_ratio(
    ratios$stage2_a0, "ratios$stage2_a0"
  )
  
  ratio_count1  <- ratios$stage1[1]    / ratios$stage1[2]
  ratio_count21 <- ratios$stage2_a1[1] / ratios$stage2_a1[2]
  ratio_count20 <- ratios$stage2_a0[1] / ratios$stage2_a0[2]
  rho1  <- ratios$stage1[2]    / ratios$stage1[1]
  rho21 <- ratios$stage2_a1[2] / ratios$stage2_a1[1]
  rho20 <- ratios$stage2_a0[2] / ratios$stage2_a0[1]
  
  validate_stage1_index <- function(index, name, expected_a1) {
    if (!is.numeric(index) || anyNA(index) ||
        any(!is.finite(index)) || any(index != floor(index)) ||
        any(index < 1L | index > n1)) {
      stop(name, " must contain valid row indices for the analysis sample.")
    }
    index <- sort(unique(as.integer(index)))
    if (length(index) > 0L && any(A1[index] != expected_a1)) {
      stop(name, " contains observations from the wrong A1 branch.")
    }
    index
  }

  index1 <- validate_stage1_index(index1, "index1", 1)
  index3 <- validate_stage1_index(index3, "index3", 0)
  sel_idx <- sort(unique(c(index1, index3)))
  nn <- length(sel_idx)

  if (nn == 0) stop("sel_idx is empty.")

  # Sequential matching: a unit can enter stage 2 only if stage 1 retained it.
  stage1_selected <- integer(n1)
  stage1_selected[sel_idx] <- 1L
  
  if (scale_X) {
    X1_center <- colMeans(X1)
    X1_scale <- apply(X1, 2, sd)
    X1_scale[!is.finite(X1_scale) | X1_scale == 0] <- 1
    X1 <- sweep(sweep(X1, 2, X1_center, "-"), 2, X1_scale, "/")

    X2_center <- colMeans(X2)
    X2_scale <- apply(X2, 2, sd)
    X2_scale[!is.finite(X2_scale) | X2_scale == 0] <- 1
    X2 <- sweep(sweep(X2, 2, X2_center, "-"), 2, X2_scale, "/")

    if (!is.null(target_X1_mean)) {
      target_X1_mean <- (target_X1_mean - X1_center) / X1_scale
    }
    if (!is.null(target_X2_a1_mean)) {
      target_X2_a1_mean <- (target_X2_a1_mean - X2_center) / X2_scale
      target_X2_a0_mean <- (target_X2_a0_mean - X2_center) / X2_scale
    }
  }
  
  # --------- Target means for X2 in each branch ---------
  if (!is.null(target_X2_a1_mean)) {
    ap1_z <- target_X2_a1_mean
    ap0_z <- target_X2_a0_mean
  } else {
    # Backward-compatible internal targets when no external sample is supplied.
    dat_sub <- data.frame(A1_m = A1[sel_idx], X1[sel_idx, , drop = FALSE])
    fit_subset <- stats::glm(A1_m ~ ., data = dat_sub, family = stats::binomial())

    X1_sel <- as.matrix(X1[sel_idx, , drop = FALSE])
    X_design <- cbind(1, X1_sel)
    prop_subset <- plogis(X_design %*% stats::coef(fit_subset))

    prop11 <- rep(0.1, n1)
    prop11[sel_idx] <- prop_subset

    ap1_z <- numeric(p2)
    ap0_z <- numeric(p2)
    for (k in seq_len(p2)) {
      x2k <- X2[, k]
      w1 <- 1 / prop11[index1]
      w0 <- 1 / (1 - prop11[index3])
      ap1_z[k] <- sum(w1 * x2k[index1]) / sum(w1)
      ap0_z[k] <- sum(w0 * x2k[index3]) / sum(w0)
    }
  }
  
  # --------- External or internally constructed target for X1 ---------
  X1_colmean <- if (is.null(target_X1_mean)) colMeans(X1) else target_X1_mean
  
  # --------- Collect rows for constraint matrix ---------
  A_rows <- list()
  sense  <- character()
  rhs    <- numeric()
  
  push_row <- function(coef_z, coef_s, sense_char = "<", rhs_val = 0) {
    A_rows[[length(A_rows) + 1L]] <<- c(coef_z, coef_s)
    sense <<- c(sense, sense_char)
    rhs   <<- c(rhs, rhs_val)
  }
  
  # --------- Variable layout ----------
  # Decision vector:
  # Balance and target-preservation discrepancies use separate bounded slacks.
  n <- n1
  off_z        <- 0L
  off_s1_bal   <- n
  off_s1_tar   <- off_s1_bal + p1
  off_s21X_bal <- off_s1_tar + p1
  off_s20X_bal <- off_s21X_bal + p1
  off_s21Z_bal <- off_s20X_bal + p1
  off_s21Z_tar <- off_s21Z_bal + p2
  off_s20Z_bal <- off_s21Z_tar + p2
  off_s20Z_tar <- off_s20Z_bal + p2
  n_var        <- off_s20Z_tar + p2

  lb <- rep(0, n_var)
  ub <- c(
    stage1_selected,
    rep(C_bal, p1), rep(C_tar, p1),
    rep(C_bal, p1),
    rep(C_bal, p1),
    rep(C_bal, p2), rep(C_tar, p2),
    rep(C_bal, p2), rep(C_tar, p2)
  )
  
  zeros_s <- function() numeric(n_var - n1)
  
  # =========================================================
  # Stage 1 on X1
  # (1) T ≈ C
  # (2) M ≈ target-population benchmark for contemporaneous X1
  # =========================================================
  for (j in seq_len(p1)) {
    xj <- X1[, j]
    
    # T ≈ C
    W1 <- rho1 * A1 * xj - (1 - A1) * xj
    
    # M ≈ W
    W1m <- xj - X1_colmean[j]
    
    # |sum z_i * W1_i| <= s1_j
    svec <- zeros_s()
    svec[(off_s1_bal - n1) + j] <- -1
    push_row(W1,  svec, "<", 0)
    push_row(-W1, svec, "<", 0)
    
    # |sum z_i * W1m_i| <= s2_j
    svec <- zeros_s()
    svec[(off_s1_tar - n1) + j] <- -1
    push_row(W1m,  svec, "<", 0)
    push_row(-W1m, svec, "<", 0)
  }
  
  # =========================================================
  # Stage 2, A1 = 1 branch, on prior X1
  # Treatment balance uses the complete history available at decision 2.
  # Target preservation remains indexed by contemporaneous X2, as in (3)-(4).
  # =========================================================
  for (j in seq_len(p1)) {
    xj <- X1[, j]
    
    W21 <- rho21 * A1 * A2 * xj - A1 * (1 - A2) * xj
    
    svec_bal <- zeros_s()
    svec_bal[(off_s21X_bal - n1) + j] <- -1
    push_row(W21,  svec_bal, "<", 0)
    push_row(-W21, svec_bal, "<", 0)

  }
  
  # =========================================================
  # Stage 2, A1 = 1 branch, on X2
  # (1) T ≈ C within branch
  # (2) branch matched overall ≈ weighted target ap1_z
  # =========================================================
  for (k in seq_len(p2)) {
    zk <- X2[, k]
    
    W22  <- rho21 * A1 * A2 * zk - A1 * (1 - A2) * zk
    W22m <- A1 * (zk - ap1_z[k])
    
    svec_bal <- zeros_s()
    svec_bal[(off_s21Z_bal - n1) + k] <- -1
    push_row(W22,  svec_bal, "<", 0)
    push_row(-W22, svec_bal, "<", 0)

    svec_tar <- zeros_s()
    svec_tar[(off_s21Z_tar - n1) + k] <- -1
    push_row(W22m,  svec_tar, "<", 0)
    push_row(-W22m, svec_tar, "<", 0)
  }
  
  # =========================================================
  # Stage 2, A1 = 0 branch, on prior X1
  # Treatment balance uses the complete history available at decision 2.
  # =========================================================
  for (j in seq_len(p1)) {
    xj <- X1[, j]
    
    W23 <- rho20 * (1 - A1) * A2 * xj - (1 - A1) * (1 - A2) * xj
    
    svec_bal <- zeros_s()
    svec_bal[(off_s20X_bal - n1) + j] <- -1
    push_row(W23,  svec_bal, "<", 0)
    push_row(-W23, svec_bal, "<", 0)

  }
  
  # =========================================================
  # Stage 2, A1 = 0 branch, on X2
  # (1) T ≈ C within branch
  # (2) branch matched overall ≈ weighted target ap0_z
  # =========================================================
  for (k in seq_len(p2)) {
    zk <- X2[, k]
    
    W24  <- rho20 * (1 - A1) * A2 * zk - (1 - A1) * (1 - A2) * zk
    W24m <- (1 - A1) * (zk - ap0_z[k])
    
    svec_bal <- zeros_s()
    svec_bal[(off_s20Z_bal - n1) + k] <- -1
    push_row(W24,  svec_bal, "<", 0)
    push_row(-W24, svec_bal, "<", 0)

    svec_tar <- zeros_s()
    svec_tar[(off_s20Z_tar - n1) + k] <- -1
    push_row(W24m,  svec_tar, "<", 0)
    push_row(-W24m, svec_tar, "<", 0)
  }
  
  # --------- Hard ratio constraints ---------
  add_ratio_eq <- function(lhs_mask, rhs_mask, r) {
    coef <- lhs_mask - r * rhs_mask
    push_row(coef, rep(0, n_var - n), sense_char = "=", rhs_val = 0)
  }
  
  add_ratio_eq(A1,               (1 - A1),                 ratio_count1)
  add_ratio_eq(A1 * A2,          A1 * (1 - A2),            ratio_count21)
  add_ratio_eq((1 - A1) * A2,    (1 - A1) * (1 - A2),      ratio_count20)
  
  # --------- Bind constraint matrix ---------
  A_mat <- do.call(rbind, A_rows)
  
  # --------- Objective vector ---------
  rep_len_num <- function(x, len) {
    if (length(x) == 1L) {
      rep(x, len)
    } else {
      stopifnot(length(x) == len)
      x
    }
  }
  
  lam_s1_bal <- rep_len_num(lambda1,  p1)
  lam_s1_tar <- rep_len_num(lambda2,  p1)
  lam_s21X   <- rep_len_num(lambda3X, p1)
  lam_s20X   <- rep_len_num(lambda4X, p1)
  lam_s21Z   <- rep_len_num(lambda3Z, p2)
  lam_s20Z   <- rep_len_num(lambda4Z, p2)
  
  obj <- c(
    rep(1, n1),
    -lam_s1_bal, -lam_s1_tar,
    -lam_s21X,
    -lam_s20X,
    -lam_s21Z, -lam_s21Z,
    -lam_s20Z, -lam_s20Z
  )
  
  # --------- Model ---------
  M <- list(
    A = A_mat,
    obj = obj,
    modelsense = "max",
    rhs = rhs,
    sense = sense,
    vtype = c(rep("B", n1), rep("C", n_var - n1)),
    lb = lb,
    ub = ub
  )
  
  extra1 <- standardize_balance_features(balance_extra_stage1, n1, scale_X)
  extra2 <- standardize_balance_features(balance_extra_stage2, n1, scale_X)
  weights_extra <- cbind(
    sweep(extra1, 1L, rho1 * A1 - (1 - A1), "*"),
    sweep(extra2, 1L, A1 * (rho21 * A2 - (1 - A2)), "*"),
    sweep(extra2, 1L, (1 - A1) * (rho20 * A2 - (1 - A2)), "*")
  )
  M <- add_balance_constraints(M, n1, weights_extra,
    c(rep(lambda1, ncol(extra1)), rep(lambda_extra_a1, ncol(extra2)),
      rep(lambda_extra_a0, ncol(extra2))), C_bal)
  if (return_model) return(M)
  params <- matching_solver_control(time_limit, work_limit, log_file)
  
  res <- gurobi::gurobi(M, params)

  if (is.null(res$x)) {
    stop(
      "Second-stage matching returned no feasible incumbent; check C_bal, ",
      "C_tar, the exact ratio constraints, and the solver budget."
    )
  }
  
  checked <- check_matching_solution(M, res, n1)
  if (!checked$valid) stop("Stage-2 incumbent failed independent feasibility check.")
  # --------- Extract solution ---------
  z_hat <- res$x[1:n1]
  matched_index <- which(z_hat > 0.5)
  nesting_ok <- all(matched_index %in% sel_idx)
  if (!nesting_ok) {
    stop("Sequential matching constraint was violated by the returned solution.")
  }
  
  get_vals <- function(offset, len) res$x[(offset + 1):(offset + len)]
  s1_bal_vals   <- get_vals(off_s1_bal, p1)
  s1_tar_vals   <- get_vals(off_s1_tar, p1)
  s21X_bal_vals <- get_vals(off_s21X_bal, p1)
  s20X_bal_vals <- get_vals(off_s20X_bal, p1)
  s21Z_bal_vals <- get_vals(off_s21Z_bal, p2)
  s21Z_tar_vals <- get_vals(off_s21Z_tar, p2)
  s20Z_bal_vals <- get_vals(off_s20Z_bal, p2)
  s20Z_tar_vals <- get_vals(off_s20Z_tar, p2)
  
  # --------- Return ---------
  list(
    matched_index = matched_index,
    feasibility_check = checked,
    solver_params = params,
    stage1_matched_index = sel_idx,
    nesting_ok = nesting_ok,
    n_stage1 = length(sel_idx),
    n_stage2 = length(matched_index),
    slacks = list(
      s1_X1 = s1_bal_vals,
      s2_X1 = s1_tar_vals,
      s3_X1 = s21X_bal_vals,
      s4_X1 = s20X_bal_vals,
      s3_X2 = pmax(s21Z_bal_vals, s21Z_tar_vals),
      s4_X2 = pmax(s20Z_bal_vals, s20Z_tar_vals),
      balance = list(
        stage1_X1 = s1_bal_vals,
        stage2_A1_1_X1 = s21X_bal_vals,
        stage2_A1_0_X1 = s20X_bal_vals,
        stage2_A1_1_X2 = s21Z_bal_vals,
        stage2_A1_0_X2 = s20Z_bal_vals
      ),
      target = list(
        stage1_X1 = s1_tar_vals,
        stage2_A1_1_X2 = s21Z_tar_vals,
        stage2_A1_0_X2 = s20Z_tar_vals
      )
    ),
    result = res,
    offsets = list(
      off_z = off_z,
      off_s1_bal = off_s1_bal,
      off_s1_tar = off_s1_tar,
      off_s21X_bal = off_s21X_bal,
      off_s20X_bal = off_s20X_bal,
      off_s21Z_bal = off_s21Z_bal,
      off_s21Z_tar = off_s21Z_tar,
      off_s20Z_bal = off_s20Z_bal,
      off_s20Z_tar = off_s20Z_tar
    ),
    ap1_z = ap1_z,
    ap0_z = ap0_z,
    target_X1_mean = X1_colmean,
    ratios = ratios,
    reference_probabilities = c(
      stage1 = ratios$stage1[1] / sum(ratios$stage1),
      stage2_a1 = ratios$stage2_a1[1] / sum(ratios$stage2_a1),
      stage2_a0 = ratios$stage2_a0[1] / sum(ratios$stage2_a0)
    ),
    C_bal = C_bal,
    C_tar = C_tar,
    used_external_targets = !is.null(target_X2_a1_mean)
  )
}

