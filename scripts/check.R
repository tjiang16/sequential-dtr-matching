#!/usr/bin/env Rscript
# Install the current source into a temporary library, then test that installation.
# No Gurobi solve, research inputs, package download, or cluster submission.
main <- function() {
  entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  entry <- gsub("~+~", " ", entry, fixed = TRUE)
  root <- dirname(dirname(normalizePath(entry, mustWork = TRUE)))
  args <- commandArgs(TRUE)
  if (length(setdiff(args, c("--installed", "--release", "--help"))))
    stop("Unknown option; use --help")
  if ("--help" %in% args) {
    cat("Rscript scripts/check.R [--installed] [--release]\n",
        "By default installs this source into a temporary library and checks that installed package.\n",
        "--installed checks the package already selected by .libPaths(), without reinstalling.\n",
        "--release additionally requires complete, consistent license/citation/version metadata.\n",
        "Runs portable mathematical/interface tests and installed examples; no Gurobi solve.\n", sep = "")
    return(invisible(NULL))
  }
  if (getRversion() < "4.1.0") stop("R >= 4.1.0 is required")
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("Install Matrix before checking the package: install.packages('Matrix')")
  if (!file.exists(file.path(root, "DESCRIPTION"))) stop("Package DESCRIPTION is missing")
  description <- read.dcf(file.path(root, "DESCRIPTION"))
  if (description[1L, "Package"] != "sequentialDTRmatching") stop("Unexpected package name")

  if ("--release" %in% args) {
    needed <- c("LICENSE", "CITATION.cff", "VERSION")
    missing <- needed[!file.exists(file.path(root, needed))]
    if (length(missing)) stop("Release metadata is not complete: ", paste(missing, collapse = ", "))
    citation <- readLines(file.path(root, "CITATION.cff"), warn = FALSE)
    for (field in c("cff-version:", "title:", "authors:", "version:", "repository-code:"))
      if (!any(startsWith(citation, field))) stop("CITATION.cff is missing ", field)
    if (any(grepl("TODO|TBD|PLACEHOLDER|example[.]com|YOUR_", citation)))
      stop("Replace unfinished citation metadata before release")
    cff_version <- trimws(sub("^version:", "", citation[startsWith(citation, "version:")]))
    cff_version <- gsub("^[\"']|[\"']$", "", cff_version)
    version <- trimws(readLines(file.path(root, "VERSION"), warn = FALSE))
    if (!identical(version, as.character(description[1L, "Version"])) ||
        !identical(cff_version, version)) stop("DESCRIPTION, VERSION and CITATION.cff versions differ")
  }

  old_libs <- .libPaths()
  old_r_libs <- Sys.getenv("R_LIBS", unset = NA_character_)
  on.exit({
    .libPaths(old_libs)
    if (is.na(old_r_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_r_libs)
  }, add = TRUE)
  if (!"--installed" %in% args) {
    temp_library <- tempfile("sequentialDTRmatching-check-library-")
    dir.create(temp_library)
    on.exit(unlink(temp_library, recursive = TRUE), add = TRUE)
    install_log <- tempfile("sequentialDTRmatching-install-")
    on.exit(unlink(install_log), add = TRUE)
    status <- system2(file.path(R.home("bin"), "R"),
      c("CMD", "INSTALL", "--no-multiarch", "-l", shQuote(temp_library), shQuote(root)),
      stdout = install_log, stderr = install_log)
    if (status != 0L) {
      cat(paste(readLines(install_log, warn = FALSE), collapse = "\n"), "\n")
      stop("Package installation failed (exit ", status, ")")
    }
    .libPaths(c(temp_library, old_libs))
    cat("PASS: current source installed into an isolated temporary R library.\n")
  }
  # Fresh child processes must use the same installation, including libraries
  # selected by R CMD check or an external test harness.
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  if (!requireNamespace("sequentialDTRmatching", quietly = TRUE))
    stop("Install sequentialDTRmatching, or omit --installed")
  installed <- system.file(package = "sequentialDTRmatching")
  if (as.character(utils::packageVersion("sequentialDTRmatching")) != description[1L, "Version"])
    stop("The installed package version differs from this source")
  cat("Installed package: ", installed, "\n", sep = "")
  if ("gurobi" %in% loadedNamespaces()) stop("Package loading unexpectedly loaded Gurobi")

  suites <- c("test_package_interface.R", "run_tests.R", "test_longitudinal.R",
    "test_longitudinal_estimators.R", "test_longitudinal_augmentation.R",
    "test_longitudinal_augmented_variance.R", "test_external_two_stage.R",
    "test_longitudinal_analysis.R", "test_longitudinal_diagnostics.R",
    "test_longitudinal_comparison.R", "test_longitudinal_stopped_design.R",
    "test_longitudinal_bootstrap.R", "test_longitudinal_bootstrap_checkpoint.R",
    "test_two_stage_workflow.R")
  examples <- c("external_augmented.R", "two_stage_workflow.R", "three_stage.R",
                "stopped_design_diagnostics.R", "compare_strata.R")
  programs <- c(setNames(file.path(root, "tests", suites), paste0("tests/", suites)),
                setNames(file.path(installed, "examples", examples), paste0("installed examples/", examples)))
  total_groups <- 0L
  for (label in names(programs)) {
    script <- programs[[label]]
    if (!file.exists(script)) stop("Required check/example is missing: ", label)
    output <- tempfile("dtr-check-")
    before <- proc.time()[["elapsed"]]
    status <- system2(file.path(R.home("bin"), "Rscript"),
      c("--vanilla", shQuote(script)), stdout = output, stderr = output)
    lines <- readLines(output, warn = FALSE)
    unlink(output)
    elapsed <- proc.time()[["elapsed"]] - before
    if (status != 0L) {
      cat(paste(tail(lines, 80L), collapse = "\n"), "\n")
      stop("Check failed: ", label, " (exit ", status, ")")
    }
    n_pass <- sum(grepl("^PASS:", lines))
    total_groups <- total_groups + n_pass
    cat("PASS: ", label, " (", n_pass, " assertions/groups reported; ",
        format(round(elapsed, 2), trim = TRUE), " s)\n", sep = "")
    skipped <- lines[grepl("SKIP", lines, fixed = TRUE)]
    if (length(skipped)) cat(paste(skipped, collapse = "\n"), "\n")
  }
  cat("PASS: all ", length(programs), " test/example programs completed (", total_groups,
      " reported test groups).\n", sep = "")
  cat("R ", as.character(getRversion()), "; Matrix ", as.character(utils::packageVersion("Matrix")), ".\n", sep = "")
  cat("No real Gurobi solve, research dataset, cluster submission or network request was used.\n")
}
main()
