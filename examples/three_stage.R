# A standalone, illustrative K=3 example, independent of the simulation preset.
# From any working directory:
#   Rscript /absolute/path/to/sequential_design/examples/three_stage.R
# Add --no-extra to omit the optional balance-feature matrices.
# Add --solve only when you explicitly want bounded Gurobi optimization.
# Sourcing this file defines three_stage_example() without running it.

three_stage_example <- local({
  # Find this file whether invoked by Rscript or source(), including when the
  # caller's working directory is outside the repository.
  source_files <- vapply(sys.frames(), function(frame) {
    value <- get0("ofile", envir = frame, inherits = FALSE)
    if (is.character(value) && length(value) == 1L) value else ""
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  script <- if (length(source_files)) {
    tail(source_files, 1L)
  } else {
    arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (!length(arg)) stop("Run this example with Rscript or source().")
    sub("^--file=", "", arg[1L])
  }
  script <- gsub("~+~", " ", script, fixed = TRUE)
  module_path <- dirname(dirname(normalizePath(script, mustWork = TRUE)))

  function(solve = FALSE, include_extra_features = TRUE) {
    if (!is.logical(solve) || length(solve) != 1L || is.na(solve) ||
        !is.logical(include_extra_features) || length(include_extra_features) != 1L ||
        is.na(include_extra_features))
      stop("solve and include_extra_features must each be TRUE or FALSE.")
    api <- new.env(parent = environment())
    sys.source(file.path(module_path, "load.R"), envir = api)
    api$load_sequential_design(module_path, envir = api)

    # Every binary treatment path appears with both marker profiles and four
    # replicates. This supplies two complete followers per relevant cell in a
    # possible two-stratum allocation, including for the dynamic regime below.
    rows <- expand.grid(A1 = 0:1, A2 = 0:1, A3 = 0:1,
                        marker = c(-1, 1), replicate = seq_len(4L))
    n <- nrow(rows)
    A <- as.matrix(rows[c("A1", "A2", "A3")])
    z <- rows$marker
    r <- (rows$replicate - 2.5) / 4

    # Covariate dimensions can differ across decision points: 2, 3, then 1.
    # Each block uses only covariates and treatments observed before its decision.
    X <- list(
      cbind(marker = z, baseline = r),
      cbind(marker = -z, interim = 0.5 * z + r + 0.2 * A[, 1],
            prior_exposure = A[, 1]),
      cbind(marker = z + 0.1 * A[, 1] - 0.1 * A[, 2])
    )

    # Rules are evaluated n-by-K decisions, with arbitrary caller-chosen names.
    # The marker rule assigns paths 101 and 010 to the two marker profiles.
    rules <- list(
      always_treat = matrix(1L, nrow = n, ncol = 3L),
      marker_rule = cbind(as.integer(X[[1]][, "marker"] > 0),
                          as.integer(X[[2]][, "marker"] > 0),
                          as.integer(X[[3]][, "marker"] > 0))
    )

    # Optional caller-specified balance bases. Replace these matrices with any
    # finite row-aligned numeric features; they do not alter clustering distance.
    extra <- if (include_extra_features) list(
      cbind(baseline_squared = X[[1]][, "baseline"]^2),
      cbind(marker_interim = X[[2]][, "marker"] * X[[2]][, "interim"]),
      NULL
    ) else NULL
    ratios <- list(c(1L, 1L), c(1L, 1L), c(1L, 1L))
    inputs <- list(X = X, A = A, rules = rules, S = 2L,
                   balance_features = extra, ratios = ratios)

    design <- api$prepare_longitudinal_design(
      X, A, rules = rules, balance_features = extra, ratios = ratios)
    selected <- seq_len(n)
    targets <- NULL
    matching_models <- vector("list", design$K)
    for (k in seq_len(design$K)) {
      matching_models[[k]] <- api$build_longitudinal_match_model(
        design, k = k, selected = selected, targets = targets)
      targets <- matching_models[[k]]$targets
      # No optimization occurs in inspection mode. Keep all input rows at every
      # stage while carrying already established targets forward unchanged.
    }
    stratification_model <- do.call(api$stratify_longitudinal,
                                    c(inputs, list(return_model = TRUE)))
    model_summary <- do.call(rbind, lapply(seq_len(design$K), function(k) {
      model <- matching_models[[k]]$model
      data.frame(step = paste("Matching stage", k), observations = n,
                  variables = length(model$obj), constraints = nrow(model$A),
                  branch_comparisons = sum(lengths(design$branches[seq_len(k)])))
    }))
    model <- stratification_model$model
    model_summary <- rbind(model_summary,
      data.frame(step = "Stratification", observations = n,
                  variables = length(model$obj), constraints = nrow(model$A),
                  branch_comparisons = sum(lengths(design$branches))))

    fit <- if (solve) do.call(api$run_longitudinal_design, c(inputs, list(
      matching = list(solver_control = list(TimeLimit = 5, Threads = 1L,
                                             Seed = 0L, OutputFlag = 0L)),
      stratification = list(max_iter = 5L, time_limit = 5, solver_threads = 1L,
                             seed = 1L, verbose = FALSE)
    ))) else NULL
    list(inputs = inputs, matching_models = matching_models,
         stratification_model = stratification_model,
         model_summary = model_summary, fit = fit)
  }
})

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  unknown <- setdiff(args, c("--solve", "--no-extra"))
  if (length(unknown)) stop("Unknown option: ", paste(unknown, collapse = ", "))
  example <- three_stage_example(solve = "--solve" %in% args,
                                 include_extra_features = !"--no-extra" %in% args)
  cat("Illustrative K=3 data: 64 rows; covariate dimensions 2, 3, 1; two regimes.\n")
  cat("This example is independent of the simulation preset.\n")
  if ("--solve" %in% args) {
    cat("Explicit solve completed; retained rows:", length(example$fit$matched_index), "\n")
  } else {
    cat("Inspection mode: no solver was called.\n")
    cat("All input rows are used in each model; matching targets are carried forward.\n")
    cat("The models below are inspection objects, not a fitted matched sample.\n")
  }
  print(example$model_summary, row.names = FALSE)
}
