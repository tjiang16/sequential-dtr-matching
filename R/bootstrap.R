# Randomness and fixed-design Hajek resampling ----
longitudinal_boot_integer <- function(x, name, lower = 0L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > .Machine$integer.max || x != floor(x))
    stop(name, " must be one integer >= ", lower, ".", call. = FALSE)
  as.integer(x)
}

longitudinal_boot_rng <- function(seed, code) {
  seed <- longitudinal_boot_integer(seed, "seed")
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  force(code)
}

longitudinal_boot_keys <- function(A, strata = NULL, source_id = NULL, active = NULL) {
  if (is.matrix(A) || is.data.frame(A)) { n <- nrow(A); K <- ncol(A) }
  else if (is.list(A) && length(A)) { n <- length(A[[1L]]); K <- length(A) }
  else stop("A must be an n-by-K binary matrix or a list of K vectors.", call. = FALSE)
  if (!n || !K) stop("A must have at least one row and stage.", call. = FALSE)
  A <- longitudinal_binary_matrix(A, n, K, "A")
  if (is.null(strata)) strata <- rep("1", n)
  if (length(strata) != n || !is.atomic(strata) || !is.null(dim(strata)) || anyNA(strata) ||
      (is.numeric(strata) && any(!is.finite(strata))) || any(!nzchar(trimws(as.character(strata)))))
    stop("strata must contain one nonmissing label per row.", call. = FALSE)
  strata <- as.character(strata)
  if (is.null(source_id)) source_id <- seq_len(n)
  if (!is.atomic(source_id) || !is.null(dim(source_id)) || length(source_id) != n || anyNA(source_id) ||
      (is.numeric(source_id) && any(!is.finite(source_id))) || any(!nzchar(trimws(as.character(source_id)))))
    stop("source_id must contain one nonmissing original-subject identifier per row.", call. = FALSE)
  source_id <- as.character(source_id)
  active <- longitudinal_inference_active(A, active, longitudinal_inference_branches(A))
  path <- apply(A, 1L, paste0, collapse = "")
  # Use integer stratum labels to avoid collisions from punctuation in names.
  cell <- paste(match(strata, unique(strata)), path, sep = ":")
  first <- !duplicated(source_id)
  if (any(cell != cell[first][match(source_id, source_id[first])]))
    stop("Copies of one source_id must share their stratum and full observed path.", call. = FALSE)
  list(n = n, K = K, A = A, strata = strata, source_id = source_id,
       active = active, path = path, cell = cell)
}

make_longitudinal_bootstrap_plan <- function(A, strata = NULL, B = 1000L,
    seed = 1L, source_id = NULL, active = NULL) {
  keys <- longitudinal_boot_keys(A, strata, source_id, active)
  B <- longitudinal_boot_integer(B, "B", 2L)
  seed <- longitudinal_boot_integer(seed, "seed")
  # Preserve the seed stream used by previously saved analyses.
  seeds <- longitudinal_boot_rng(seed, sample.int(2000000000L, 3L * B + 2L))[seq_len(B)]
  groups <- split(seq_len(keys$n), factor(keys$cell, levels = unique(keys$cell)))
  indices <- matrix(NA_integer_, keys$n, B)
  for (b in seq_len(B)) {
    indices[, b] <- longitudinal_boot_rng(seeds[b], unname(unlist(lapply(groups,
      function(i) i[sample.int(length(i), length(i), replace = TRUE)]), use.names = FALSE)))
  }
  structure(c(keys, list(version = 2L, B = B, seed = seed, draw_seeds = seeds,
                         indices = indices)), class = "longitudinal_bootstrap_plan")
}

validate_longitudinal_bootstrap_plan <- function(plan, A, strata = NULL,
    source_id = NULL, active = NULL, B = NULL) {
  keys <- longitudinal_boot_keys(A, strata, source_id, active)
  if (!inherits(plan, "longitudinal_bootstrap_plan") ||
      !(identical(plan$version, 1L) || identical(plan$version, 2L)))
    stop("Unsupported Hajek bootstrap plan")
  n_boot <- longitudinal_boot_integer(plan$B, "plan$B", 2L)
  if (!is.null(B) && longitudinal_boot_integer(B, "B", 2L) != n_boot)
    stop("B does not match the supplied plan.", call. = FALSE)
  for (field in c("n", "K", "A", "strata", "source_id", "active", "cell"))
    if (!identical(plan[[field]], keys[[field]]))
      stop("plan differs from the current ordered design: ", field, ".", call. = FALSE)
  if (!is.matrix(plan$indices) || !identical(dim(plan$indices), c(keys$n, n_boot)) ||
      !is.numeric(plan$indices) || any(!is.finite(plan$indices)) ||
      any(plan$indices != floor(plan$indices)) || any(plan$indices < 1 | plan$indices > keys$n))
    stop("Invalid bootstrap row indices in plan.", call. = FALSE)
  expected <- table(factor(keys$cell, levels = unique(keys$cell)))
  for (b in seq_len(n_boot))
    if (!identical(table(factor(keys$cell[plan$indices[, b]], levels = unique(keys$cell))), expected))
      stop("Plan draw ", b, " changes stratum-by-path cell sizes.", call. = FALSE)
  invisible(TRUE)
}

longitudinal_boot_contrasts <- function(contrasts, regimes) {
  if (is.null(contrasts)) return(NULL)
  if (!is.matrix(contrasts) || !is.numeric(contrasts) || !nrow(contrasts) ||
      ncol(contrasts) != length(regimes) || any(!is.finite(contrasts)) ||
      is.null(rownames(contrasts)) || anyNA(rownames(contrasts)) ||
      any(!nzchar(rownames(contrasts))) || anyDuplicated(rownames(contrasts)) ||
      is.null(colnames(contrasts)) || anyDuplicated(colnames(contrasts)) ||
      !setequal(colnames(contrasts), regimes))
    stop("contrasts must be a finite numeric matrix with distinct named rows and one named column per regime.", call. = FALSE)
  contrasts[, regimes, drop = FALSE]
}

longitudinal_boot_summary <- function(point, draws, valid, conf_level, multiplicity,
                                     ci_method, allow_partial, label = "regime") {
  B <- nrow(draws); B_valid <- sum(valid)
  B_failed <- sum(!valid)
  usable <- B_valid >= 2L && (all(valid) || allow_partial)
  summary_status <- if (all(valid) && B_valid >= 2L) "complete" else
    if (usable) "partial" else "incomplete"
  G <- length(point)
  covariance <- matrix(NA_real_, G, G, dimnames = list(names(point), names(point)))
  se <- bootmean <- lower <- upper <- rep(NA_real_, G)
  interval <- longitudinal_interval_settings(conf_level, multiplicity)
  if (usable) {
    z <- draws[valid, , drop = FALSE]
    covariance <- stats::cov(z)
    se <- sqrt(diag(covariance)); bootmean <- colMeans(z)
    if (any(!is.finite(covariance)) || any(!is.finite(se)) || any(!is.finite(bootmean)))
      stop("Bootstrap covariance or mean is not numerically representable.", call. = FALSE)
    if (ci_method == "normal") {
      critical <- interval$critical
      lower <- point - critical * se; upper <- point + critical * se
    } else {
      intervals <- vapply(seq_len(G), function(j)
        stats::quantile(z[, j], c(interval$tail_probability, 1 - interval$tail_probability), names = FALSE, type = 7), numeric(2L))
      lower <- intervals[1L, ]; upper <- intervals[2L, ]
    }
  }
  if (usable && (any(!is.finite(lower)) || any(!is.finite(upper)) || any(!is.finite(bootmean - point))))
    stop("Bootstrap interval or bias is not numerically representable.", call. = FALSE)
  result <- data.frame(label = names(point), estimate = unname(point),
    bootstrap_mean = unname(bootmean), bootstrap_bias = unname(bootmean - point),
    bootstrap_variance = unname(diag(covariance)), bootstrap_se = unname(se),
    ci_lower = unname(lower), ci_upper = unname(upper), conf_level = conf_level,
    multiplicity = multiplicity, ci_method = ci_method, B_requested = B,
    B_valid = B_valid, B_failed = B_failed, summary_status = summary_status,
    row.names = NULL)
  names(result)[1L] <- label
  list(summary = result, covariance = covariance)
}


bootstrap_hajek <- function(Y, A, strata, rules, B = 1000L, q_ref = NULL, ratios = NULL,
    seed = 1L, source_id = seq_along(Y), plan = NULL, contrasts = NULL,
    conf_level = .95, multiplicity = 1L, ci_method = c("normal", "percentile"),
    allow_partial = FALSE, active = NULL) {
  ci_method <- match.arg(ci_method)
  d <- prepare_longitudinal_inference(Y, A, strata, rules, q_ref, ratios, active)
  multiplicity <- longitudinal_boot_integer(multiplicity, "multiplicity", 1L)
  longitudinal_interval_settings(conf_level, multiplicity)
  if (!is.logical(allow_partial) || length(allow_partial) != 1L || is.na(allow_partial))
    stop("allow_partial must be TRUE or FALSE")
  C <- longitudinal_boot_contrasts(contrasts, names(d$rules))
  if (is.null(plan)) {
    plan <- make_longitudinal_bootstrap_plan(d$A, d$strata, B, seed, source_id, d$active)
  } else {
    validate_longitudinal_bootstrap_plan(plan, d$A, d$strata, source_id, d$active,
                                        if (missing(B)) NULL else B)
  }
  B <- plan$B
  fit <- function(i) {
    estimate_hajek_longitudinal(d$Y[i], d$A[i, , drop = FALSE], d$strata[i],
      lapply(d$rules, function(r) r[i, , drop = FALSE]), q_ref = d$q_ref,
      variance = FALSE, active = d$active[i, , drop = FALSE])
  }
  extract <- function(fitted) {
    z <- fitted$estimates
    if (!identical(z$regime, names(d$rules)) || any(!is.finite(z$estimate)))
      stop("Invalid or misaligned regime estimates")
    stats::setNames(z$estimate, z$regime)
  }
  point_fit <- fit(seq_len(d$n))
  point <- extract(point_fit)
  draws <- matrix(NA_real_, B, length(point), dimnames = list(NULL, names(point)))
  errors <- character(B)
  warnings <- vector("list", B)
  for (b in seq_len(B)) {
    draws[b, ] <- tryCatch(withCallingHandlers(extract(fit(plan$indices[, b])),
      warning = function(w) {
        warnings[[b]] <<- c(warnings[[b]], conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) {
        errors[b] <<- conditionMessage(e)
        rep(NA_real_, length(point))
      })
  }
  valid <- rowSums(!is.finite(draws)) == 0L
  summarize <- function(estimates, samples, label)
    longitudinal_boot_summary(estimates, samples, valid, conf_level, multiplicity,
                              ci_method, allow_partial, label)
  overall <- summarize(point, draws, "regime")
  contrast_result <- NULL
  if (!is.null(C)) {
    cp <- stats::setNames(drop(C %*% point), rownames(C))
    cd <- draws %*% t(C)
    if (any(!is.finite(cp)) || any(!is.finite(cd[valid, , drop = FALSE])))
      stop("Bootstrap contrast is not numerically representable")
    contrast_result <- c(list(coefficients = C, point = cp, draws = cd),
                         summarize(cp, cd, "contrast"))
  }
  structure(list(estimator = "hajek", point = point, point_fit = point_fit,
    draws = draws, status = ifelse(valid, "ok", "error"), errors = errors, warnings = warnings,
    covariance = overall$covariance, summary = overall$summary, contrasts = contrast_result,
    plan = plan, complete = all(valid), B_requested = B, B_valid = sum(valid),
    B_failed = sum(!valid), allow_partial = allow_partial, design_fixed = TRUE,
    interval_method = ci_method), class = "longitudinal_bootstrap")
}
