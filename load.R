# Generic definitions only: no simulation settings or solver execution.
load_sequential_design <- function(path, envir = parent.frame()) {
  path <- normalizePath(path, mustWork = TRUE)
  files <- c("validation.R", "features.R", "matching.R", "stratification.R",
             "diagnostics.R", "workflow.R", "longitudinal_input.R",
             "longitudinal_matching.R", "longitudinal_stratification.R",
             "longitudinal_workflow.R", "longitudinal_estimators.R",
             "longitudinal_augmentation.R", "longitudinal_augmented_variance.R",
             "external_outcomes_two_stage.R",
             "longitudinal_bootstrap.R", "longitudinal_bootstrap_checkpoint.R",
             "longitudinal_analysis.R", "longitudinal_diagnostics.R",
             "longitudinal_comparison.R")
  for (file in files) sys.source(file.path(path, "R", file), envir = envir)
  invisible(envir)
}

# Explicit opt-in to the final simulation preset and its input adapters.
load_simulation_design <- function(path, envir = parent.frame()) {
  load_sequential_design(path, envir)
  for (file in c("preset.R", "adapters.R"))
    sys.source(file.path(path, "simulation", file), envir = envir)
  invisible(envir)
}

