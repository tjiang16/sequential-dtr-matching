#!/usr/bin/env Rscript
# Small actual resumable-bootstrap tests. Checkpoints live only in a temporary
# directory, removed at exit; production checkpoints/cluster jobs are untouched.
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests")
api <- load_module(module_dir)
count_tests <- 0L
test <- function(name, code) { force(code); count_tests <<- count_tests + 1L; cat("PASS:", name, "\n") }
root <- tempfile("longitudinal-bootstrap-tests-"); dir.create(root)
invisible(reg.finalizer(environment(), function(e) unlink(root, recursive = TRUE), onexit = TRUE))
K <- 2L; per_path <- 24L
A <- as.matrix(expand.grid(rep(list(0:1), K)))[rep(1:4, each = per_path), ]
n <- nrow(A); h <- rep(seq_len(per_path), 4L)
strata <- rep(1:2, length.out = n); Y <- 2 + h / 24 + A[, 1] + 2 * A[, 2] + sin(h) / 10
X <- list(cbind(x = h / 24), cbind(z = h / 30 + A[, 1] / 10))
rules <- list(one = matrix(1L, n, K), zero = matrix(0L, n, K))
plan <- api$make_longitudinal_bootstrap_plan(A, strata, B = 6L, folds = 2L, seed = 712L)
C <- matrix(c(1, -1), 1L, dimnames = list("difference", names(rules)))
args <- list(Y = Y, A = A, strata = strata, rules = rules, X = X, plan = plan, contrasts = C)
full <- do.call(api$bootstrap_longitudinal, args)
assert(full$complete, paste(full$errors, collapse = "; "))
dir <- file.path(root, "resume")

test("initialize-only saves one immutable plan and point without running draws", {
  init <- do.call(api$bootstrap_longitudinal, c(args, list(draw_ids = integer(), checkpoint_dir = dir)))
  assert(init$B_valid == 0L && init$B_failed == 0L && init$B_pending == plan$B, "Pending counts wrong")
  assert(all(init$status == "pending") && all(is.na(init$summary$ci_lower)), "Premature interval")
  meta <- readRDS(file.path(dir, "experiment.rds"))
  equal(meta$identity$plan, plan, "Plan changed")
  equal(meta$point, full$point, "Point changed")
  assert(!any(grepl("attempt_", list.files(dir, recursive = TRUE))), "Initialization ran a draw")
})
test("partial restart and read-only snapshot distinguish pending from errors", {
  x <- do.call(api$bootstrap_longitudinal, c(args, list(draw_ids = 1:2, checkpoint_dir = dir)))
  assert(x$B_valid == 2L && x$B_failed == 0L && x$B_pending == 4L, "Chunk counts wrong")
  assert(all(is.na(x$summary$bootstrap_se)), "Strict incomplete summary used available draws")
  paths <- list.files(dir, recursive = TRUE, full.names = TRUE)
  before <- unname(tools::md5sum(paths))
  snapshot <- api$read_longitudinal_bootstrap_checkpoint(dir, allow_partial = TRUE)
  assert(all(snapshot$summary$summary_status == "partial"), "Partial snapshot unlabeled")
  equal(unname(tools::md5sum(paths)), before, "Read-only summary changed files")
})
test("completed draw files are reused unchanged and completion equals one-shot fits", {
  before_files <- list.files(dir, pattern = "attempt_", recursive = TRUE, full.names = TRUE)
  before <- unname(tools::md5sum(before_files))
  resumed <- do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = dir)))
  assert(resumed$complete && resumed$B_pending == 0L, "Resume incomplete")
  equal(resumed$draws, full$draws, "Chunked draws differ")
  equal(resumed$summary, full$summary, "Chunked summary differs")
  equal(resumed$contrasts$summary, full$contrasts$summary, "Paired contrast differs")
  equal(unname(tools::md5sum(before_files)), before, "Completed files overwritten")
  assert(all(resumed$attempts == 1L), "Completed draws refitted")
  expect_error(do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = dir, resume = FALSE))), "resume=FALSE")
})
test("resume rejects changed outcomes, plan, rows, model specification and runtime", {
  changed <- args; changed$Y[1] <- changed$Y[1] + 1
  expect_error(do.call(api$bootstrap_longitudinal, c(changed, list(checkpoint_dir = dir))), "identity mismatch")
  changed <- args; changed$plan <- api$make_longitudinal_bootstrap_plan(A, strata, B = 6L, folds = 2L, seed = 713L)
  expect_error(do.call(api$bootstrap_longitudinal, c(changed, list(checkpoint_dir = dir))), "identity mismatch")
  changed <- args; changed$q_ref <- c(.4, .5)
  expect_error(do.call(api$bootstrap_longitudinal, c(changed, list(checkpoint_dir = dir))), "identity mismatch")
  changed <- args; changed$X[[1]][1, 1] <- 0.123
  expect_error(do.call(api$bootstrap_longitudinal, c(changed, list(checkpoint_dir = dir))), "identity mismatch")
  # Runtime changes are checked as identity fields, not silently combined.
  alt <- full; alt$experiment_identity$runtime$R <- "other-version"
  expect_error(api$merge_longitudinal_bootstrap(list(full, alt), duplicates = "identical"), "runtimes")
})
test("separate in-memory chunks merge deterministically; duplicates require opt-in", {
  a <- do.call(api$bootstrap_longitudinal, c(args, list(draw_ids = c(1L, 3L, 5L))))
  b <- do.call(api$bootstrap_longitudinal, c(args, list(draw_ids = c(2L, 4L, 6L))))
  merged <- api$merge_longitudinal_bootstrap(list(b, a))
  equal(merged$draws, full$draws, "Merged draws differ")
  equal(merged$summary, full$summary, "Merged SE/CI differs")
  equal(merged$contrasts$summary, full$contrasts$summary, "Merged contrast differs")
  expect_error(api$merge_longitudinal_bootstrap(list(a, a)), "Duplicate")
  same <- api$merge_longitudinal_bootstrap(list(a, a), duplicates = "identical")
  equal(same$identical_duplicate_draw_ids, c(1L, 3L, 5L), "Duplicate report missing")
  conflict <- a; conflict$draws[1L, 1L] <- conflict$draws[1L, 1L] + 1
  expect_error(api$merge_longitudinal_bootstrap(list(a, conflict), duplicates = "identical"), "conflicting")
})
test("failure is not retried automatically; explicit retry appends an audit attempt", {
  failure <- TRUE
  learner <- function(x, y, context) {
    if (failure && anyDuplicated(context$source_id)) stop("Transient fit failure for retry test")
    list(mean = mean(y))
  }
  predictor <- function(model, newx, context) rep(model$mean, nrow(newx))
  custom <- c(args, list(learner = learner, predictor = predictor,
                        model_id = "test-mean/v1", model_config = list(learner = "mean")))
  path <- file.path(root, "retry")
  first <- do.call(api$bootstrap_longitudinal, c(custom, list(checkpoint_dir = path, draw_ids = 1L)))
  assert(first$status[1L] == "error", "Expected failed resample fit")
  file <- file.path(path, "draws", "draw_00000001", "attempt_00000001.rds")
  hash <- unname(tools::md5sum(file))
  failure <- FALSE
  still_failed <- do.call(api$bootstrap_longitudinal, c(custom, list(checkpoint_dir = path, draw_ids = 1L)))
  assert(still_failed$status[1L] == "error" && still_failed$attempts[1L] == 1L, "Failure automatically retried")
  retried <- do.call(api$bootstrap_longitudinal, c(custom, list(checkpoint_dir = path, draw_ids = 1L, retry_failed = TRUE)))
  assert(retried$status[1L] == "ok" && retried$attempts[1L] == 2L, "Retry not appended")
  equal(unname(tools::md5sum(file)), hash, "Failed attempt overwritten")
  assert(retried$attempt_history[[1L]][[1L]]$status == "error", "Failure history lost")
  equal(retried$plan$indices[, 1L], plan$indices[, 1L], "Retry changed bootstrap sample")
})
test("custom checkpoint models require declared identity and configuration is checked", {
  learner <- function(x, y, context) list(mean = mean(y))
  predictor <- function(model, newx, context) rep(model$mean, nrow(newx))
  custom <- c(args, list(learner = learner, predictor = predictor))
  expect_error(do.call(api$bootstrap_longitudinal, c(custom, list(draw_ids = 1L))), "model_id")
  expect_error(do.call(api$bootstrap_longitudinal, c(custom, list(draw_ids = integer(), model_id = "mean/v1"))), "model_config")
  path <- file.path(root, "custom")
  do.call(api$bootstrap_longitudinal, c(custom, list(checkpoint_dir = path, draw_ids = integer(),
    model_id = "mean/v1", model_config = list(parameter = 1L))))
  expect_error(do.call(api$bootstrap_longitudinal, c(custom, list(checkpoint_dir = path, draw_ids = integer(),
    model_id = "mean/v1", model_config = list(parameter = 2L)))), "identity mismatch")
  expect_error(do.call(api$bootstrap_longitudinal, c(custom, list(draw_ids = integer(),
    model_id = "mean/v1", model_config = list(hidden = new.env())))), "ordinary serializable")
  # Preset factories can attach transparent, serializable model metadata.
  attr(learner, "bootstrap_model_id") <- "mean-attribute/v1"
  attr(learner, "bootstrap_model_config") <- list(method = "mean", version = 1L)
  auto <- args; auto$learner <- learner; auto$predictor <- predictor
  value <- do.call(api$bootstrap_longitudinal, c(auto, list(draw_ids = integer(), checkpoint_dir = file.path(root, "attributes"))))
  equal(value$experiment_identity$model$id, "mean-attribute/v1", "Callback metadata ignored")
})
test("busy locks prevent concurrent same-draw writes and recovery is explicit", {
  path <- file.path(root, "locks")
  do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = path, draw_ids = integer())))
  where <- file.path(path, "draws", "draw_00000001"); dir.create(where, recursive = TRUE)
  lock <- file.path(where, ".draw.lock"); dir.create(lock)
  writeLines("test simulated inactive worker", file.path(lock, "owner.txt"))
  blocked <- do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = path, draw_ids = 1L)))
  assert(blocked$status[1L] == "pending" && 1L %in% blocked$busy_draw_ids, "Lock was bypassed")
  assert(!file.exists(file.path(where, "attempt_00000001.rds")), "Concurrent write occurred")
  expect_error(api$recover_longitudinal_bootstrap_locks(path, 1L), "Confirm")
  api$recover_longitudinal_bootstrap_locks(path, 1L, confirm_inactive = TRUE)
  resumed <- do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = path, draw_ids = 1L)))
  assert(resumed$status[1L] == "ok" && !dir.exists(lock), "Recovered draw did not run")
  equal(resumed$draws[1L, ], full$draws[1L, ], "Recovered draw changed")
})
test("ordinary R interruption releases locks and preserves already completed draws", {
  path <- file.path(root, "interrupt")
  do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = path, draw_ids = integer())))
  meta <- api$longitudinal_boot_checkpoint_metadata(path)
  interrupted <- tryCatch(api$longitudinal_boot_run_checkpoint(
    list(dir = path, metadata = meta), 1:3, FALSE, function(b) {
      if (b == 2L) stop(structure(list(message = "simulated preemption", call = NULL), class = c("interrupt", "condition")))
      list(status = "ok", estimate = full$draws[b, ], error = "", warnings = character())
    }), interrupt = identity)
  assert(inherits(interrupted, "interrupt"), "Interrupt was swallowed")
  snapshot <- api$read_longitudinal_bootstrap_checkpoint(path)
  assert(snapshot$status[1L] == "ok" && snapshot$status[2L] == "pending", "Interrupt lost or invented results")
  assert(!dir.exists(file.path(path, "draws", "draw_00000002", ".draw.lock")), "Owned lock survived R interrupt")
  done <- do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = path)))
  equal(done$draws, full$draws, "Post-interrupt replay differs")
})
if (.Platform$OS.type != "windows") test("two actual local workers commit independent draw files to one experiment", {
  path <- file.path(root, "workers")
  do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = path, draw_ids = integer())))
  first <- parallel::mcparallel(do.call(api$bootstrap_longitudinal,
    c(args, list(checkpoint_dir = path, draw_ids = c(1L, 3L, 5L)))), mc.set.seed = FALSE)
  second <- parallel::mcparallel(do.call(api$bootstrap_longitudinal,
    c(args, list(checkpoint_dir = path, draw_ids = c(2L, 4L, 6L)))), mc.set.seed = FALSE)
  workers <- parallel::mccollect(list(first, second))
  assert(all(vapply(workers, inherits, logical(1L), "longitudinal_bootstrap")), "Local worker failed")
  done <- api$read_longitudinal_bootstrap_checkpoint(path)
  assert(done$complete && all(done$attempts == 1L), "Concurrent workers lost or duplicated draws")
  equal(done$draws, full$draws, "Concurrent draw values differ")
  equal(done$contrasts$summary, full$contrasts$summary, "Concurrent contrast interval differs")
}) else cat("SKIP: local forked worker test is unavailable on Windows.\n")
test("half-written temporary files are ignored; corrupt committed records fail loudly", {
  path <- file.path(root, "atomic")
  do.call(api$bootstrap_longitudinal, c(args, list(checkpoint_dir = path, draw_ids = 1L)))
  where <- file.path(path, "draws", "draw_00000002"); dir.create(where, recursive = TRUE)
  writeLines("unfinished bytes", file.path(where, ".unfinished-injected"))
  snapshot <- api$read_longitudinal_bootstrap_checkpoint(path)
  assert(snapshot$status[2L] == "pending", "Uncommitted data treated as a draw")
  writeLines("corrupt", file.path(where, "attempt_00000001.rds"))
  expect_error(api$read_longitudinal_bootstrap_checkpoint(path))
})
test("resummary can change CI/contrasts without changing saved scientific draws", {
  snapshot <- api$read_longitudinal_bootstrap_checkpoint(dir, ci_method = "percentile", multiplicity = 3L)
  direct <- api$summarize_longitudinal_bootstrap(full, ci_method = "percentile", multiplicity = 3L)
  equal(snapshot$summary, direct$summary, "Read-only percentile summary mismatch")
  equal(snapshot$draws, full$draws, "Resummary modified draws")
  expect_error(api$bootstrap_longitudinal(Y, A, strata, rules, estimator = "hajek", plan = plan, draw_ids = c(1, 1)), "distinct")
})
unlink(root, recursive = TRUE)
cat("All", count_tests, "longitudinal bootstrap checkpoint groups passed.\n")
