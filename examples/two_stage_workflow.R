# Two-stage workflow on synthetic data. Sourcing only defines the function.
# Rscript examples/two_stage_workflow.R                 # inspect models only
# Rscript examples/two_stage_workflow.R --solve         # bounded Gurobi solves
# Rscript examples/two_stage_workflow.R --solve --bootstrap # 20 illustrative draws

two_stage_workflow_example <- local({
  source_files <- vapply(sys.frames(), function(frame) {
    value <- get0("ofile", envir = frame, inherits = FALSE)
    if (is.character(value) && length(value) == 1L) value else ""
  }, character(1L))
  source_files <- source_files[nzchar(source_files)]
  script <- if (length(source_files)) tail(source_files, 1L) else {
    arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (!length(arg)) stop("Run this example with Rscript or source().")
    sub("^--file=", "", arg[1L])
  }
  script <- gsub("~+~", " ", script, fixed = TRUE)
  repo <- dirname(dirname(normalizePath(script, mustWork = TRUE)))

  function(solve = FALSE, bootstrap = FALSE, bootstrap_B = 20L) {
    for (flag in list(solve, bootstrap))
      if (!is.logical(flag) || length(flag) != 1L || is.na(flag))
        stop("solve and bootstrap must each be TRUE or FALSE")
    if (bootstrap && !solve) stop("Bootstrap requires an explicitly solved design: use --solve --bootstrap")
    api <- new.env(parent = environment())
    sys.source(file.path(repo, "load.R"), api)
    api$load_sequential_design(repo, api)
    bootstrap_B <- api$longitudinal_boot_integer(bootstrap_B, "bootstrap_B", 2L)

    dat <- api$longitudinal_boot_rng(20261202L, {
      # Repeated profiles keep the optimization small and provide support for
      # both decisions. Unequal path frequencies force a nonempty unmatched pool.
      # This is an illustrative dataset, not the paper's data-generating model.
      profiles <- 16L
      x <- rnorm(profiles); v <- rnorm(profiles); u <- rnorm(profiles)
      paths <- as.matrix(expand.grid(A1 = 0:1, A2 = 0:1))
      copies <- c(6L, 4L, 3L, 2L)
      blocks <- lapply(seq_len(nrow(paths)), function(j) {
        ii <- rep(seq_len(profiles), each = copies[j])
        a1 <- rep(paths[j, 1L], length(ii)); a2 <- rep(paths[j, 2L], length(ii))
        z <- .3 * x[ii] + .2 * a1 + u[ii]
        data.frame(x = x[ii], v = v[ii], z = z, A1 = a1, A2 = a2)
      })
      data <- do.call(rbind, blocks)
      n <- nrow(data)
      A <- as.matrix(data[c("A1", "A2")])
      X <- list(as.matrix(data[c("x", "v")]), as.matrix(data["z"]))
      d1 <- as.integer(data$x > 0); d2 <- as.integer(data$z > 0)
      rules <- list(always = matrix(1L, n, 2L), never = matrix(0L, n, 2L),
                    dynamic = cbind(d1, d2), reverse_dynamic = cbind(1L - d1, 1L - d2))
      extra <- list(cbind(d1 = d1, d1_x = d1 * data$x),
                    cbind(d1 = d1, d1_x = d1 * data$x,
                          d2 = d2, d2_z = d2 * data$z))
      # Exactly the cumulative raw history plus the extras used by the design.
      # Add no intercept/plain action columns: the external fitter adds those.
      basis <- list(cbind(X[[1L]], extra[[1L]]),
                    cbind(X[[1L]], X[[2L]], extra[[2L]]))
      basis <- lapply(basis, function(m) { rownames(m) <- as.character(seq_len(n)); m })
      Y <- 2 + data$x + .2 * data$v + .5 * data$z +
        data$A1 + .8 * data$A2 + rnorm(n, sd = .5)
      list(X = X, A = A, rules = rules, extra = extra, basis = basis, Y = Y)
    })
    inputs <- list(X = dat$X, A = dat$A, rules = dat$rules, S = 2L,
                   balance_features = dat$extra, ratios = c(1L, 1L))
    matching_control <- list(lambda_balance = .1, lambda_target = .1,
      C_bal = 8, C_tar = 5,
      solver_control = list(TimeLimit = 5, Threads = 1L, Seed = 0L, OutputFlag = 0L))
    strata_control <- list(lambda_balance = 1, lambda_ratio = 1, lambda_regime = 1,
      b_fol_min = .5, b_cell_min = .5, C_rat = 1, C_reg_count = 4,
      size_bounds = .5, max_iter = 3L, time_limit = 5, solver_threads = 1L,
      seed = 1L, verbose = FALSE)

    # Inspection models use all rows, because no selection has been solved yet.
    # They are not fitted matched samples or achieved balance statistics.
    input_design <- api$prepare_longitudinal_design(dat$X, dat$A,
      balance_features = dat$extra, rules = dat$rules, ratios = c(1L, 1L))
    targets <- NULL
    matching_models <- lapply(seq_len(2L), function(k) {
      built <- api$build_longitudinal_match_model(input_design, k,
        selected = seq_len(input_design$n), targets = targets,
        lambda_balance = .1, lambda_target = .1, C_bal = 8, C_tar = 5)
      targets <<- built$targets
      built
    })
    strata_model <- do.call(api$stratify_longitudinal,
      c(inputs, strata_control, list(return_model = TRUE)))
    models <- c(matching_models, list(strata_model))
    model_summary <- data.frame(step = c("Matching stage 1", "Matching stage 2", "Stratification"),
      variables = vapply(models, function(z) length(z$model$obj), integer(1L)),
      constraints = vapply(models, function(z) nrow(z$model$A), integer(1L)))
    out <- list(inputs = inputs, history_bases = dat$basis, Y = dat$Y,
      matching_control = matching_control, strata_control = strata_control,
      matching_models = matching_models, stratification_model = strata_model,
      model_summary = model_summary, design = NULL, diagnostics = NULL,
      hajek = NULL, augmented = NULL, comparison = NULL, bootstrap = NULL)
    if (!solve) return(out)

    design <- do.call(api$run_longitudinal_design,
      c(inputs, list(matching = matching_control, stratification = strata_control)))
    unmatched <- setdiff(seq_along(dat$Y), design$matched_index)
    if (length(unmatched) <= ncol(dat$basis[[2L]]) + 3L)
      stop("Too few unmatched rows for this example's OLS basis; inspect the design before estimating")
    diagnostics <- api$diagnose_saved_longitudinal_design(design, S = 2L)
    hajek <- api$analyze_longitudinal_design(design, dat$Y, S = 2L, method = "hajek")
    augmented <- api$analyze_longitudinal_design(design, dat$Y, S = 2L,
      method = "augmented", history_bases = dat$basis)
    fields <- c("regime", "estimate", "variance", "ci_lower", "ci_upper")
    comparison <- merge(hajek$estimates[fields], augmented$estimates[fields],
      by = "regime", suffixes = c("_hajek", "_augmented"), sort = FALSE)
    out$design <- design; out$diagnostics <- diagnostics
    out$hajek <- hajek; out$augmented <- augmented; out$comparison <- comparison
    if (bootstrap) out$bootstrap <- api$analyze_longitudinal_design(design, dat$Y, S = 2L,
      method = "bootstrap", history_bases = dat$basis,
      control = list(B = bootstrap_B, seed = 20261203L))
    out
  }
})

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  unknown <- setdiff(args, c("--solve", "--bootstrap"))
  if (length(unknown)) stop("Unknown option: ", paste(unknown, collapse = ", "))
  result <- two_stage_workflow_example(solve = "--solve" %in% args,
    bootstrap = "--bootstrap" %in% args)
  if (is.null(result$design)) {
    cat("Synthetic two-stage inspection; no optimization or estimation was performed.\n")
    print(result$model_summary, row.names = FALSE)
    cat("Use --solve for matching, two strata, SMDs and external OLS inference.\n")
  } else {
    cat("Original:", length(result$Y), "Matched:", length(result$design$matched_index),
        "Unmatched training:", length(result$augmented$outcome_fit$training_ids), "\n")
    cat("SMDs use original eligible-group denominators, held fixed before/after matching.\n")
    print(result$diagnostics$balance_summary, row.names = FALSE)
    print(result$comparison, row.names = FALSE)
    if (!is.null(result$bootstrap)) {
      cat("Illustrative bootstrap draws:", result$bootstrap$B_valid, "/", result$bootstrap$B_requested,
          "complete:", result$bootstrap$complete, "\n")
      print(result$bootstrap$summary, row.names = FALSE)
      cat("This small draw count demonstrates the interface, not simulation coverage.\n")
    }
  }
}
