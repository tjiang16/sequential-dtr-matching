#!/usr/bin/env Rscript
# Exercise the installed package interface from a clean R session.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
source(file.path(tests_dir, "helpers.R"))

set.seed(514L)
seed_before <- .Random.seed
wd_before <- getwd()
gurobi_before <- "gurobi" %in% loadedNamespaces()
library(sequentialDTRmatching)
ns <- asNamespace("sequentialDTRmatching")
public <- getNamespaceExports("sequentialDTRmatching")
required <- c("match_longitudinal", "stratify_longitudinal", "run_longitudinal_design",
  "estimate_hajek_longitudinal", "estimate_augmented_longitudinal",
  "estimate_augmented_variance_longitudinal", "fit_external_outcomes_two_stage",
  "predict_external_outcomes_two_stage", "bootstrap_external_two_stage",
  "analyze_longitudinal_design", "diagnose_saved_longitudinal_design")

test("Installed public functions are package closures with documented exports", {
  assert(all(required %in% public), "A documented function is not exported")
  for (name in required) {
    fun <- getExportedValue("sequentialDTRmatching", name)
    assert(is.function(fun) && identical(environment(fun), ns), "Export is not an installed package function")
    assert(length(utils::help(name, package = "sequentialDTRmatching")) > 0L, "Export has no installed help page")
  }
  assert(!"external_two_stage_subset" %in% public, "An internal helper was exposed as public API")
})

test("Attaching the installed package leaves RNG, working directory and solver untouched", {
  equal(.Random.seed, seed_before, "Package loading changed the RNG")
  assert(identical(getwd(), wd_before), "Package loading changed the working directory")
  assert(gurobi_before || !"gurobi" %in% loadedNamespaces(), "Package loading required Gurobi")
})

test("Installed citation and examples are available without the source checkout", {
  cite <- utils::citation("sequentialDTRmatching")
  assert(inherits(cite, "bibentry") && length(cite) >= 1L, "Installed citation missing")
  for (name in c("external_augmented.R", "two_stage_workflow.R", "three_stage.R",
                 "stopped_design_diagnostics.R", "compare_strata.R"))
    assert(nzchar(system.file("examples", name, package = "sequentialDTRmatching")), "Installed example missing")
})
