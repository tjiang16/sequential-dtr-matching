#!/usr/bin/env Rscript
# Portable checks use inspection models and an explicitly constructed toy split.
# --solve additionally exercises the real Gurobi workflow on synthetic data.
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests")
args <- commandArgs(trailingOnly = TRUE)
if (length(setdiff(args, "--solve"))) stop("Only the optional --solve argument is supported")

api <- load_module(repo)
set.seed(7101L)
seed_before <- .Random.seed
namespace_before <- "gurobi" %in% loadedNamespaces()
files_before <- list.files(repo, recursive = TRUE, all.files = TRUE)
scope <- new.env(parent = globalenv())
source(file.path(repo, "examples", "two_stage_workflow.R"), local = scope)

test("Sourcing the example defines a function without running a study", {
  assert(is.function(scope$two_stage_workflow_example), "Example function missing")
  assert(identical(.Random.seed, seed_before), "Sourcing changed random state")
  assert(identical(list.files(repo, recursive = TRUE, all.files = TRUE), files_before), "Sourcing wrote files")
  assert(namespace_before || !"gurobi" %in% loadedNamespaces(), "Sourcing loaded Gurobi")
})

a <- scope$two_stage_workflow_example()
b <- scope$two_stage_workflow_example()
test("Default execution only inspects reproducible models and preserves RNG", {
  assert(is.null(a$design) && is.null(a$augmented) && is.null(a$bootstrap), "Default execution fitted models")
  equal(a$model_summary, b$model_summary, "Inspection dimensions changed")
  equal(a$inputs, b$inputs, "Synthetic inputs changed")
  equal(a$Y, b$Y, "Synthetic outcomes changed")
  assert(identical(.Random.seed, seed_before), "Default execution changed caller RNG")
  assert(namespace_before || !"gurobi" %in% loadedNamespaces(), "Default execution loaded Gurobi")
  assert(length(a$matching_models) == 2L && nrow(a$model_summary) == 3L, "Missing decision or stratification model")
})

test("Full outcome bases contain exactly the supplied design history and extras", {
  expected <- list(cbind(a$inputs$X[[1L]], a$inputs$balance_features[[1L]]),
    cbind(a$inputs$X[[1L]], a$inputs$X[[2L]], a$inputs$balance_features[[2L]]))
  for (k in 1:2) {
    equal(unname(a$history_bases[[k]]), unname(expected[[k]]), "Basis omitted or added design terms")
    assert(identical(rownames(a$history_bases[[k]]), as.character(seq_along(a$Y))), "Basis IDs differ from original rows")
    assert(!any(colnames(a$history_bases[[k]]) %in% c("Y", "A1", "A2", "(Intercept)")), "Unexpected outcome/action/intercept in caller basis")
  }
})

test("A transparent balanced toy split supports external OLS and analytic inference", {
  # NOT a solver result: choose two copies of each profile from each path.
  # This checks input support without claiming optimization or fitted balance.
  copies <- c(6L, 4L, 3L, 2L); profiles <- 16L
  offsets <- c(0L, cumsum(profiles * copies)[-length(copies)])
  selected <- unlist(lapply(seq_along(copies), function(j)
    offsets[j] + unlist(lapply(seq_len(profiles), function(k)
      (k - 1L) * copies[j] + 1:2))), use.names = FALSE)
  remaining <- setdiff(seq_along(a$Y), selected)
  aligned <- function(m) { rownames(m) <- as.character(seq_along(a$Y)); m }
  data <- list(id = seq_along(a$Y), A = aligned(a$inputs$A),
    rules = lapply(a$inputs$rules, aligned), Y = a$Y, history_bases = a$history_bases)
  train <- api$external_two_stage_subset(data, remaining)
  target <- api$external_two_stage_subset(data, selected)
  fit <- api$fit_external_outcomes_two_stage(train, target)
  assert(length(train$id) > 0L && !length(intersect(train$id, target$id)), "Pools overlap or have no training sample")
  assert(fit$shared_model_stage2$rank == 10L, "Toy external stage2 model is not identified")
  assert(all(vapply(fit$models_stage1, function(z) z$n_train == length(remaining), TRUE)), "Stage1 training rows differ")
  strata <- rep(1:2, length.out = length(selected))
  z <- api$estimate_augmented_variance_longitudinal(target$Y, target$A, strata,
    target$rules, fit$predictions, q_ref = c(.5, .5))
  assert(all(is.finite(z$estimates$variance)) && all(z$estimates$variance >= 0), "Unsupported toy analytic variance")
  assert(nrow(z$estimates) == 4L, "Missing regime in illustrative inference")
})

test("Bootstrap and solving require explicit valid choices", {
  expect_error(scope$two_stage_workflow_example(bootstrap = TRUE), "requires an explicitly solved design")
  expect_error(scope$two_stage_workflow_example(solve = NA), "TRUE or FALSE")
  expect_error(scope$two_stage_workflow_example(bootstrap_B = 1L), "bootstrap_B")
})

if ("--solve" %in% args) {
  real <- scope$two_stage_workflow_example(solve = TRUE, bootstrap = TRUE, bootstrap_B = 5L)
  test("Real bounded Gurobi design feeds SMD, external OLS and both intervals", {
    idx <- real$design$matched_index
    training <- setdiff(seq_along(real$Y), idx)
    assert(length(training) > 10L, "Insufficient real unmatched training sample")
    assert(identical(real$augmented$outcome_fit$training_ids, as.character(training)), "Wrong real training complement")
    assert(nrow(real$comparison) == 4L && all(is.finite(real$comparison$variance_augmented)), "Real inference is incomplete")
    assert(nrow(real$diagnostics$balance) > 0L, "No real SMD diagnostics")
    assert(real$bootstrap$complete && real$bootstrap$B_valid == 5L, "Illustrative refitted bootstrap failed")
  })
} else cat("SKIP: real Gurobi workflow requires explicit --solve and an available license.\n")
cat("Two-stage workflow checks passed. Inspection/fixed-split checks are not optimizer validation.\n")
