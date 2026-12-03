# Appendix C.6, K=2 or K=3: eligibility, design models and diagnostics.
# Rscript /absolute/path/to/sequential_design/examples/stopped_design_diagnostics.R
# Optional CLI flags: --k=2, --solve, --output-dir=/absolute/new/report/path
# Default: illustrative fixed selection/strata; no optimizer or file writes.
# source() defines stopped_design_diagnostics_example() without executing it.

stopped_design_diagnostics_example <- local({
  source_files <- vapply(sys.frames(), function(frame) {
    value <- get0("ofile", envir = frame, inherits = FALSE)
    if (is.character(value) && length(value) == 1L) value else ""
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  script <- if (length(source_files)) tail(source_files, 1L) else {
    arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (!length(arg)) stop("Run this example with Rscript or source().")
    sub("^--file=", "", arg[1L])
  }
  script <- gsub("~+~", " ", script, fixed = TRUE)
  module_path <- dirname(dirname(normalizePath(script, mustWork = TRUE)))

  function(K = 3L, solve = FALSE, output_dir = NULL) {
    if (!is.numeric(K) || length(K) != 1L || is.na(K) || !K %in% 2:3)
      stop("K must be 2 or 3.")
    if (!is.logical(solve) || length(solve) != 1L || is.na(solve))
      stop("solve must be TRUE or FALSE.")
    if (!is.null(output_dir) && (!is.character(output_dir) || length(output_dir) != 1L ||
        is.na(output_dir) || !nzchar(output_dir))) stop("output_dir must be a nonempty directory path.")
    K <- as.integer(K)
    api <- new.env(parent = environment())
    sys.source(file.path(module_path, "load.R"), envir = api)
    api$load_sequential_design(module_path, envir = api)

    # Treatment 1 ends future decisions. The padded observed paths are
    # 10/01/00 or 100/010/001/000. Counts give a 1:1 ratio at every ELIGIBLE
    # branch, with repeated covariate profiles to support two strata.
    patterns <- if (K == 2L) rbind(c(1L, 0L), c(0L, 1L), c(0L, 0L)) else
      rbind(c(1L, 0L, 0L), c(0L, 1L, 0L), c(0L, 0L, 1L), c(0L, 0L, 0L))
    counts <- if (K == 2L) c(16L, 8L, 8L) else c(32L, 16L, 8L, 8L)
    A <- patterns[rep(seq_len(nrow(patterns)), counts), , drop = FALSE]
    n <- nrow(A); h <- rep(seq_len(8L), length.out = n)
    active <- matrix(TRUE, n, K)
    for (k in 2:K) active[, k] <- rowSums(A[, seq_len(k - 1L), drop = FALSE]) == 0L
    X <- lapply(seq_len(K), function(k) {
      value <- cbind(marker = as.numeric(h %% 2L), measurement = h^k)
      # This example's later measurements are unavailable after stopping.
      # Use a prespecified finite zero placeholder; do not delete these rows.
      if (k > 1L) value[!active[, k], ] <- 0
      value
    })
    early <- matrix(0L, n, K); early[, 1L] <- 1L
    rules <- list(early = early, never = matrix(0L, n, K))
    ratios <- rep(list(c(1L, 1L)), K)
    inputs <- list(X = X, A = A, rules = rules, S = 2L, ratios = ratios, active = active)
    design <- api$prepare_longitudinal_design(X, A, rules = rules, ratios = ratios, active = active)

    # Inspection models retain every input row; these are model objects,
    # not claims that an optimization has selected or stratified the sample.
    selected <- seq_len(n); targets <- NULL; matching_models <- vector("list", K)
    for (k in seq_len(K)) {
      matching_models[[k]] <- api$build_longitudinal_match_model(
        design, k, selected, targets, C_bal = 0, C_tar = 0)
      targets <- matching_models[[k]]$targets
    }
    stratification_model <- do.call(api$stratify_longitudinal,
      c(inputs, list(return_model = TRUE, kmeans_nstart = 1L, C_rat = 0, C_reg_count = 0)))
    model_summary <- do.call(rbind, lapply(seq_len(K), function(k) {
      model <- matching_models[[k]]$model
      data.frame(step = paste("Matching stage", k), observations = n,
        variables = length(model$obj), constraints = nrow(model$A),
        observed_branches = sum(lengths(design$branches[seq_len(k)])),
        eligible_branches = sum(lengths(design$eligible_branches[seq_len(k)])))
    }))
    model <- stratification_model$model
    model_summary <- rbind(model_summary, data.frame(step = "Stratification", observations = n,
      variables = length(model$obj), constraints = nrow(model$A),
      observed_branches = sum(lengths(design$branches)),
      eligible_branches = sum(lengths(design$eligible_branches))))

    if (solve) {
      fit <- do.call(api$run_longitudinal_design, c(inputs, list(
        matching = list(C_bal = 0, C_tar = 0,
          solver_control = list(TimeLimit = 5, Threads = 1L, Seed = 0L, OutputFlag = 0L)),
        stratification = list(max_iter = 5L, time_limit = 5, solver_threads = 1L,
          kmeans_nstart = 1L, C_rat = 0, C_reg_count = 0, seed = 1L, verbose = FALSE))))
      selected <- fit$matched_index
      strata <- fit$partitions[["2"]]$stratum
      diagnostics <- api$diagnose_saved_longitudinal_design(fit, S = 2L)
      mode <- "optimizer_fitted_synthetic_design"
      label <- paste("MODE: optimizer-fitted synthetic design. Actual bounded solver calls were used;",
        "the diagnostic report and saved solver history describe the returned incumbent.",
        "These synthetic results are not manuscript simulation or application results.")
    } else {
      fit <- NULL
      strata <- 1L + as.integer(h > 4L)
      diagnostics <- api$diagnose_longitudinal_design(X, A, matched_index = selected,
        strata = strata, rules = rules, ratios = ratios, active = active,
        target_means = targets, C_rat = 0, C_reg_count = 0)
      mode <- "illustrative_fixed_selection_and_strata"
      label <- paste("MODE: illustrative fixed selection and fixed strata; no optimizer was called.",
        "All synthetic input rows were retained by construction, and strata were assigned from the profile index.",
        "Model construction and diagnostics do not establish that an optimization produced this design.",
        "These are demonstration outputs, not manuscript simulation or application results.")
    }
    stopped <- rowSums(!active) > 0L
    retention <- data.frame(mode = mode, K = K, original_n = n,
      selected_n = length(selected), stopped_original_n = sum(stopped),
      stopped_selected_n = sum(stopped[selected]),
      always_eligible_original_n = sum(!stopped),
      always_eligible_selected_n = sum(!stopped[selected]))
    eligibility <- data.frame(row_id = seq_len(n), selected = seq_len(n) %in% selected,
      stopped_before_final_decision = stopped, observed_path = apply(A, 1L, paste0, collapse = ""))
    for (k in seq_len(K)) eligibility[[paste0("active_stage", k)]] <- active[, k]
    eligibility$stratum <- NA_integer_; eligibility$stratum[selected] <- as.integer(strata)
    # Include the mode in the report itself, not only the console output.
    diagnostics$interpretation <- c(label, diagnostics$interpretation)
    diagnostics$example_retention <- retention
    diagnostics$example_eligibility <- eligibility
    diagnostics$example_models <- cbind(mode = mode, model_summary)
    if (!solve) {
      stopifnot(sum(stopped[selected]) == sum(stopped),
        isTRUE(diagnostics$checks$passed[diagnostics$checks$check == "regime_followers"]))
    }
    exported <- if (!is.null(output_dir)) api$write_longitudinal_diagnostics(diagnostics, output_dir) else NULL
    list(mode = mode, interpretation = label, inputs = inputs, selected = selected, strata = strata,
      matching_models = matching_models, stratification_model = stratification_model,
      model_summary = model_summary, retention = retention, diagnostics = diagnostics,
      fit = fit, exported_files = exported)
  }
})

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  known <- args %in% c("--solve", "--k=2", "--k=3") | startsWith(args, "--output-dir=")
  if (any(!known)) stop("Unknown option: ", paste(args[!known], collapse = ", "))
  k_arg <- grep("^--k=", args, value = TRUE)
  out_arg <- grep("^--output-dir=", args, value = TRUE)
  if (length(k_arg) > 1L || length(out_arg) > 1L) stop("Supply K and output directory at most once.")
  example <- stopped_design_diagnostics_example(
    K = if (length(k_arg)) as.integer(sub("^--k=", "", k_arg)) else 3L,
    solve = "--solve" %in% args,
    output_dir = if (length(out_arg)) sub("^--output-dir=", "", out_arg) else NULL)
  cat(example$interpretation, "\n\n")
  print(example$retention, row.names = FALSE)
  print(example$model_summary, row.names = FALSE)
  print(example$diagnostics$checks, row.names = FALSE)
  if (length(example$exported_files)) cat("\nReports written to:", dirname(example$exported_files[1L]), "\n")
}
