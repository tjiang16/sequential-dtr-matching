# Compare S using synthetic, explicitly fixed partitions by default.
# Rscript sequential_design/examples/compare_strata.R --output-dir=/absolute/new/path
# Add --solve to request actual matching/stratification with a Gurobi license.
# source() defines the example without executing it.

compare_strata_example <- local({
  source_files <- vapply(sys.frames(), function(frame) {
    value <- get0("ofile", envir = frame, inherits = FALSE)
    if (is.character(value) && length(value) == 1L) value else ""
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  script <- if (length(source_files)) tail(source_files, 1L) else {
    arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (!length(arg)) stop("Run this example with Rscript or source().")
    sub("^--file=", "", arg[1L])
  }
  script <- gsub("~+~", " ", script, fixed = TRUE)
  module_path <- dirname(dirname(normalizePath(script, mustWork = TRUE)))

  function(solve = FALSE, output_dir = NULL) {
    if (!is.logical(solve) || length(solve) != 1L || is.na(solve))
      stop("solve must be TRUE or FALSE")
    api <- new.env(parent = environment())
    sys.source(file.path(module_path, "load.R"), api)
    api$load_sequential_design(module_path, api)
    source(file.path(module_path, "examples", "stopped_design_diagnostics.R"), local = api)
    fixture <- api$stopped_design_diagnostics_example(K = 3L)
    args <- fixture$inputs
    args$S <- c(1L, 2L, 4L, 8L)
    mode <- if (solve) "synthetic_optimizer_fitted" else "synthetic_fixed_partitions_no_optimizer"
    if (solve) {
      design_fit <- do.call(api$run_longitudinal_design, c(args, list(
        on_error = "continue",
        matching = list(C_bal = 0, C_tar = 0,
          solver_control = list(TimeLimit = 5, Threads = 1L, Seed = 0L, OutputFlag = 0L)),
        stratification = list(max_iter = 5L, time_limit = 5, solver_threads = 1L,
          kmeans_nstart = 1L, C_rat = 0, C_reg_count = 0, seed = 1L))))
    } else {
      # These are externally specified illustrative partitions, not solver output.
      # Keeping all rows lets the user inspect how support changes with S.
      d <- api$prepare_longitudinal_design(args$X, args$A, rules = args$rules,
        ratios = args$ratios, scale = FALSE, active = args$active)
      md <- api$prepare_longitudinal_design(args$X, args$A, rules = args$rules,
        ratios = args$ratios, active = args$active)
      h <- rep(seq_len(8L), length.out = nrow(args$A))
      partitions <- setNames(lapply(args$S, function(s) list(
        stratum = 1L + (h - 1L) %/% (8L / s), design = md,
        b_fol_min = .25, b_cell_min = .75, size_bounds = .75,
        C_rat = 0, C_reg_count = 0,
        status = "ILLUSTRATIVE_FIXED_PARTITION", stop_reason = NA_character_,
        history = data.frame())), as.character(args$S))
      design_fit <- list(input = d, matched_index = seq_len(d$n),
        matching = list(targets = tail(fixture$matching_models, 1L)[[1L]]$targets,
                        stages = list()),
        partitions = partitions, control = list(S = args$S),
        candidate_status = data.frame(S = args$S, status = "ok",
          feasible_incumbent = NA, stringsAsFactors = FALSE))
    }
    # 0.20 is an explicit DEMONSTRATION tolerance, not a scientific default.
    # Omitting this argument produces a comparison without recommending S.
    result <- api$compare_longitudinal_strata(design_fit, homogeneity_tolerance = .20)
    label <- if (solve) paste(
      "MODE: synthetic optimizer-fitted design; successful limited-budget solves do not certify global optimality.",
      "These are not manuscript simulation or application results.") else paste(
      "MODE: illustrative fixed selection and partitions on synthetic data; no optimizer was called.",
      "Support failures and homogeneity values describe these fixed partitions only.",
      "These are not manuscript simulation or application results.")
    result$interpretation <- c(label,
      "The example's homogeneity_tolerance=0.20 is chosen to demonstrate the interface; it is not a default or manuscript-prescribed cutoff.",
      result$interpretation)
    result$summary$example_mode <- mode
    result$candidate_status$example_mode <- mode
    cat(label, "\n\n")
    api$print.longitudinal_strata_comparison(result)
    exported <- if (is.null(output_dir)) NULL else
      api$write_longitudinal_comparison(result, output_dir)
    invisible(list(design = design_fit, comparison = result, exported_files = exported))
  }
})

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (any(!(args %in% "--solve" | startsWith(args, "--output-dir="))))
    stop("Use --solve and/or --output-dir=/absolute/new/path")
  path <- grep("^--output-dir=", args, value = TRUE)
  if (length(path) > 1L) stop("Supply output-dir at most once")
  compare_strata_example(solve = "--solve" %in% args,
    output_dir = if (length(path)) sub("^--output-dir=", "", path) else NULL)
}
