#!/usr/bin/env Rscript
# One license-free check entry. Does not run matching or contact Gurobi.
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
entry <- gsub("~+~", " ", entry, fixed=TRUE)
root <- dirname(dirname(normalizePath(entry, mustWork=TRUE)))
args <- commandArgs(TRUE)
if (length(setdiff(args, c("--release", "--help")))) stop("Unknown option; use --help")
if ("--help" %in% args) {
  cat("Rscript scripts/check.R [--release]\n",
      "Runs all portable mathematical/interface tests and examples; no Gurobi solve.\n",
      "--release additionally requires completed LICENSE and CITATION.cff files.\n", sep="")
  quit(status=0L)
}
if (getRversion() < "4.1.0") stop("R >= 4.1.0 is required")
if (!requireNamespace("Matrix", quietly=TRUE))
  stop("Install the Matrix package before running design checks: install.packages('Matrix')")
if ("--release" %in% args) {
  needed <- c("LICENSE", "CITATION.cff")
  missing <- needed[!file.exists(file.path(root, needed))]
  if (length(missing)) stop("Release metadata is not complete: ", paste(missing,collapse=", "))
  citation <- readLines(file.path(root,"CITATION.cff"), warn=FALSE)
  for (field in c("cff-version:", "title:", "authors:", "version:", "repository-code:"))
    if (!any(startsWith(citation, field))) stop("CITATION.cff is missing ",field)
  if (any(grepl("TODO|TBD|PLACEHOLDER|example[.]com|YOUR_",citation)))
    stop("Replace unfinished citation metadata before release")
}
rscripts <- unlist(lapply(c("R", "simulation", "tests", "examples", "scripts"), function(d)
  list.files(file.path(root,d),pattern="[.]R$",recursive=TRUE,full.names=TRUE)))
rscripts <- c(file.path(root,"load.R"),rscripts)
invisible(lapply(rscripts, parse))
api <- new.env(parent=globalenv())
sys.source(file.path(root,"load.R"),api)
api$load_sequential_design(root,api)
expected <- c("match_longitudinal", "stratify_longitudinal", "run_longitudinal_design",
 "estimate_hajek_longitudinal", "estimate_augmented_longitudinal",
 "estimate_augmented_variance_longitudinal", "fit_external_outcomes_two_stage",
 "predict_external_outcomes_two_stage", "bootstrap_external_two_stage",
 "analyze_longitudinal_design", "diagnose_saved_longitudinal_design")
stopifnot(all(vapply(expected,function(nm)is.function(get0(nm,api,inherits=FALSE)),logical(1L))))
if ("gurobi" %in% loadedNamespaces()) stop("Definition loading unexpectedly loaded Gurobi")
cat("PASS: ",length(rscripts)," R files parse; all documented core interfaces load.\n",sep="")

suites <- c("run_tests.R", "test_longitudinal.R", "test_longitudinal_estimators.R",
 "test_longitudinal_augmentation.R", "test_longitudinal_augmented_variance.R",
 "test_external_two_stage.R", "test_longitudinal_analysis.R",
 "test_longitudinal_diagnostics.R", "test_longitudinal_comparison.R",
 "test_longitudinal_stopped_design.R", "test_longitudinal_bootstrap.R",
 "test_longitudinal_bootstrap_checkpoint.R", "test_two_stage_workflow.R")
examples <- c("external_augmented.R", "two_stage_workflow.R", "three_stage.R",
              "stopped_design_diagnostics.R", "compare_strata.R")
programs <- c(file.path("tests",suites),file.path("examples",examples))
results <- vector("list",length(programs))
for (i in seq_along(programs)) {
  script <- file.path(root,programs[i])
  if (!file.exists(script)) stop("Required check/example is missing: ",programs[i])
  output <- tempfile("dtr-check-")
  before <- proc.time()[["elapsed"]]
  status <- system2(file.path(R.home("bin"),"Rscript"),
    c("--vanilla",shQuote(script)),stdout=output,stderr=output)
  lines <- readLines(output,warn=FALSE);unlink(output)
  elapsed <- proc.time()[["elapsed"]]-before
  if (status != 0L) {
    cat(paste(tail(lines,60L),collapse="\n"),"\n")
    stop("Check failed: ",programs[i]," (exit ",status,")")
  }
  n_pass <- sum(grepl("^PASS:",lines))
  cat("PASS: ",programs[i]," (",n_pass," assertions/groups reported; ",
      format(round(elapsed,2),trim=TRUE)," s)\n",sep="")
  skipped <- lines[grepl("SKIP",lines,fixed=TRUE)]
  if (length(skipped)) cat(paste(skipped,collapse="\n"),"\n")
  results[[i]] <- c(program=programs[i],groups=n_pass,seconds=elapsed)
}
cat("PASS: all ",length(programs)," test/example programs completed.\n",sep="")
cat("R ",as.character(getRversion()),"; Matrix ",as.character(utils::packageVersion("Matrix")),".\n",sep="")
cat("No real Gurobi solve, research dataset, cluster submission or network request was used.\n")
