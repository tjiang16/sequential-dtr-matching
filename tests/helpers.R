# Shared test infrastructure. These tests never call a real solver or alter a package.

assert <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
}
equal <- function(actual, expected, message) {
  detail <- all.equal(actual, expected, tolerance = 1e-12)
  if (!isTRUE(detail)) stop(message, ": ", paste(detail, collapse = "; "), call. = FALSE)
}
expect_error <- function(code, pattern = NULL) {
  result <- tryCatch(force(code), error = identity)
  assert(inherits(result, "error"), "Expected an error")
  if (!is.null(pattern)) assert(grepl(pattern, conditionMessage(result), fixed = TRUE),
                               paste("Unexpected error:", conditionMessage(result)))
  result
}
test <- function(name, code) {
  force(code)
  cat("PASS:", name, "\n")
}

# Expose installed bindings to test helpers without sourcing production files.
# Function closures keep their real package namespace; mocks clone only the
# functions they exercise and never modify that namespace.
load_module <- function(module_dir = NULL, simulation = FALSE) {
  ns <- asNamespace("sequentialDTRmatching")
  bindings <- ls(ns, all.names = TRUE)
  bindings <- bindings[!bindings %in% c(".__NAMESPACE__.", ".__S3MethodsTable__.", ".packageName")]
  destination <- list2env(mget(bindings, ns, inherits = FALSE), parent = ns)
  if (simulation) {
    for (file in c("preset.R", "adapters.R")) {
      path <- system.file("simulation", file, package = "sequentialDTRmatching", mustWork = TRUE)
      sys.source(path, envir = destination)
    }
  }
  destination
}

with_bindings <- function(fun, bindings) {
  cloned <- fun
  scope <- list2env(bindings, parent = environment(fun))
  environment(cloned) <- scope
  cloned
}

capture_dependency <- function(fun, dependency, arguments, returned) {
  captured <- NULL
  spy <- function(...) {
    arguments <- as.list(match.call())[-1L]
    captured <<- lapply(arguments, eval, envir = parent.frame())
    returned
  }
  formals(spy) <- formals(get(dependency, envir = environment(fun), inherits = TRUE))
  output <- do.call(with_bindings(fun, setNames(list(spy), dependency)), arguments)
  list(arguments = captured, output = output)
}

# Clone API closures into one private environment to intercept a core call even
# when a simulation convenience wrapper delegates through the generic workflow.
# Neither the loaded API nor any package namespace is changed.
capture_api_dependency <- function(api, fun, dependency, arguments, returned) {
  captured <- NULL
  scope <- new.env(parent = environment(fun))
  for (name in ls(api, all.names = TRUE)) {
    value <- get(name, envir = api, inherits = FALSE)
    if (is.function(value)) environment(value) <- scope
    assign(name, value, envir = scope)
  }
  spy <- function(...) {
    arguments <- as.list(match.call())[-1L]
    captured <<- lapply(arguments, eval, envir = parent.frame())
    returned
  }
  formals(spy) <- formals(get(dependency, envir = api, inherits = FALSE))
  assign(dependency, spy, envir = scope)
  cloned <- fun
  environment(cloned) <- scope
  output <- do.call(cloned, arguments)
  list(arguments = captured, output = output)
}

# Give positionally supplied arguments their formal names for semantic call
# comparison. The simulation refactor may name arguments that were positional.
normalize_core_call <- function(captured, core) {
  call <- as.call(c(list(as.name(".core")), captured$arguments))
  arguments <- as.list(match.call(definition = core, call = call))[-1L]
  captured$arguments <- arguments[names(formals(core))[names(formals(core)) %in% names(arguments)]]
  captured
}

generic_fixture <- function() {
  f <- fixture()
  X1 <- f$X[, 1:2, drop = FALSE]
  X2 <- f$Z[, 1:3, drop = FALSE]
  colnames(X1) <- c("age_basis", "baseline_score")
  colnames(X2) <- c("biomarker", "trend", "response")
  rules <- setNames(f$rules[c("dynamic1", "dynamic2")], c("early", "threshold"))
  list(X1 = X1, X2 = X2, A1 = f$data$A1, A2 = f$data$A2,
       rules = rules, selected = f$selected, strata = f$strata)
}

load_definitions <- function(path, names, destination) {
  for (expr in parse(path, keep.source = FALSE)) {
    if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
        is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% names)
      eval(expr, envir = destination)
  }
  invisible(destination)
}

fixture <- function() {
  # All four observed paths have identical distributions, with 16 observations each.
  # Each dynamic rule has eight full-path followers in each relevant A1 branch.
  h <- rep(seq_len(16L), 4L)
  data <- data.frame(A1 = rep(c(0L, 0L, 1L, 1L), each = 16L),
                     A2 = rep(c(0L, 1L, 0L, 1L), each = 16L))
  for (j in seq_len(5L)) {
    data[[paste0("X", j)]] <- sin(h / (j + 1)) + h * j / 40
    data[[paste0("Z", j)]] <- cos(h / (j + 2)) - h * j / 50
  }
  d1 <- as.integer(h %% 2L)
  d2 <- as.integer(((h - 1L) %/% 2L) %% 2L)
  rules <- list(static1 = list(A1 = rep(1L, 64L), A2 = rep(1L, 64L)),
                static4 = list(A1 = rep(0L, 64L), A2 = rep(0L, 64L)),
                dynamic1 = list(A1 = d1, A2 = d2),
                dynamic2 = list(A1 = 1L - d1, A2 = 1L - d2))
  list(data = data, rules = rules,
       X = as.matrix(data[paste0("X", 1:5)]),
       Z = as.matrix(data[paste0("Z", 1:5)]),
       selected = which(h <= 12L), strata = 1L + as.integer(h > 8L))
}

stage_one_args <- function(f, extra = NULL) {
  list(X = f$X, A1 = f$data$A1, cap1 = 1000, cap2 = 1000,
       balance_extra = extra, target_X1_mean = colMeans(f$X), diagnose = FALSE)
}
stage_two_args <- function(f, extra1 = NULL, extra2 = NULL) {
  list(X1 = f$X, X2 = f$Z, A1 = f$data$A1, A2 = f$data$A2,
       index1 = intersect(f$selected, which(f$data$A1 == 1L)),
       index3 = intersect(f$selected, which(f$data$A1 == 0L)),
       target_X1_mean = colMeans(f$X),
       target_X2_a1_mean = colMeans(f$Z), target_X2_a0_mean = colMeans(f$Z),
       C_bal = 1000, C_tar = 1000, balance_extra_stage1 = extra1,
       balance_extra_stage2 = extra2)
}
stratification_args <- function(f, extra1 = NULL, extra2 = NULL) {
  list(X1 = f$X, X2 = f$Z, A1 = f$data$A1, A2 = f$data$A2,
       regime_rules = f$rules, S = 2L, max_iter = 4L, verbose = FALSE,
       kmeans_nstart = 2L, balance_extra_stage1 = extra1,
       balance_extra_stage2 = extra2)
}

# Rewrites ONLY a cloned closure: namespaced Gurobi calls become a supplied test
# double and its library() call becomes NULL. Production functions, package
# namespaces, source files, and installed packages are never changed.
with_fake_solver <- function(fun, solver = function(...) stop("Unexpected solver call")) {
  rewrite <- function(expr) {
    if (missing(expr)) return(quote(expr = ))
    if (!is.call(expr)) return(expr)
    if (identical(expr[[1L]], as.name("library")) && length(expr) >= 2L &&
        identical(expr[[2L]], as.name("gurobi"))) return(quote(NULL))
    if (identical(expr[[1L]], as.name("requireNamespace")) && length(expr) >= 2L &&
        identical(expr[[2L]], "gurobi")) return(quote(TRUE))
    head <- expr[[1L]]
    if (is.call(head) && identical(head[[1L]], as.name("::")) &&
        identical(head[[2L]], as.name("gurobi"))) {
      expr[[1L]] <- if (identical(head[[3L]], as.name("gurobi")))
        as.name(".test_solver") else as.name(".test_forbidden_solver_io")
    }
    for (i in seq_along(expr)) expr[i] <- list(rewrite(expr[[i]]))
    expr
  }
  cloned <- fun
  body(cloned) <- rewrite(body(fun))
  scope <- new.env(parent = environment(fun))
  scope$.test_solver <- solver
  scope$.test_forbidden_solver_io <- function(...) stop("Unexpected Gurobi side effect in a test")
  environment(cloned) <- scope
  cloned
}

# Separate feasibility oracle: checks each row by its declared relation, every
# bound, and every variable marked binary; it does not call production checks.
assert_feasible <- function(model, solution, tolerance = 1e-8) {
  assert(length(solution) == length(model$obj) && all(is.finite(solution)),
         "Solution is missing, wrong-sized, or nonfinite")
  value <- as.vector(model$A %*% solution)
  for (i in seq_along(value)) {
    valid <- switch(model$sense[i],
      "=" = abs(value[i] - model$rhs[i]) <= tolerance,
      "<" = value[i] <= model$rhs[i] + tolerance,
      ">" = value[i] >= model$rhs[i] - tolerance,
      stop("Unknown constraint sense"))
    assert(valid, paste("Infeasible row", i))
  }
  assert(all(solution >= model$lb - tolerance), "Lower bound violated")
  assert(all(solution <= model$ub + tolerance), "Upper bound violated")
  binary <- which(model$vtype == "B")
  assert(all(solution[binary] >= -tolerance & solution[binary] <= 1 + tolerance),
         "Binary range violated")
  assert(all(abs(solution[binary] - round(solution[binary])) <= tolerance),
         "Integrality violated")
  invisible(TRUE)
}

# Supply a specified combinatorial choice, then fill the independent nonnegative
# discrepancy slacks from the matrix. This is not an optimization algorithm.
complete_slacks <- function(model, binary) {
  indices <- which(model$vtype == "B")
  assert(length(binary) == length(indices), "Wrong number of binary choices")
  answer <- numeric(length(model$obj))
  answer[indices] <- binary
  continuous <- which(model$vtype != "B")
  lhs <- as.vector(model$A %*% answer)
  for (j in continuous) {
    column <- as.numeric(model$A[, j])
    rows <- which(column != 0)
    assert(all(column[rows] == -1 & model$sense[rows] == "<"),
           "Test fixture requires independent nonnegative discrepancy slacks")
    answer[j] <- max(c(0, lhs[rows] - model$rhs[rows]))
  }
  assert_feasible(model, answer)
  answer
}

fake_incumbent <- function(binary, status = "TIME_LIMIT") {
  function(model, params) {
    x <- complete_slacks(model, binary)
    list(x = x, status = status, objval = sum(model$obj * x), mipgap = .05,
         runtime = .01, work = .02, nodecount = 1)
  }
}

rename_map <- c(
  main8_features = "build_regime_balance_features",
  main8_standardize_extra = "standardize_balance_features",
  estimate_potential_means_multi_slack = "match_stage_one",
  match_two_stage_multi = "match_stage_two",
  stratify_TC_center_regime = "stratify_sample",
  main8_matching_solver_params = "matching_solver_control",
  main8_check_matching_solution = "check_matching_solution",
  main8_matching_diagnostics = "extract_matching_diagnostics",
  main8_extend_matching_model = "add_balance_constraints",
  main8_grid_wss_ratio = "within_total_ss_ratio",
  main8_grid_homogeneity = "stratification_diagnostics",
  main8_grid_support_spec = "follower_support_requirements",
  main8_grid_error_status = "classify_design_error")

# Parse/evaluate requested function definitions only, never the canonical driver.
load_canonical <- function(source_root) {
  alternatives <- c(
    file.path(source_root, "main8_ll_1000_allS_cluster/engine/matching/engine/vendor"),
    file.path(source_root, "engine/matching/engine/vendor"), source_root)
  roots <- alternatives[file.exists(file.path(alternatives, "main8_ll.R"))]
  assert(length(roots) > 0L, "Canonical vendor files not found at source root")
  vendor <- roots[1L]
  destination <- new.env(parent = globalenv())
  for (filename in c("main8_ll.R", "main8_support.R", "main8_grid.R")) {
    for (expr in parse(file.path(vendor, filename), keep.source = FALSE)) {
      if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
          is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% names(rename_map))
        eval(expr, envir = destination)
    }
  }
  assert(all(vapply(names(rename_map), exists, logical(1), envir = destination,
                    inherits = FALSE)), "Some canonical definitions were not found")
  attr(destination, "vendor_dir") <- vendor
  destination
}

normalized_ast <- function(fun) {
  # Round-trip strips srcref attributes, while preserving executable R syntax.
  expr <- parse(text = paste(deparse(fun, width.cutoff = 500L), collapse = "\n"),
                keep.source = FALSE)[[1L]]
  rewrite <- function(x) {
    if (missing(x)) return(quote(expr = ))
    if (is.symbol(x)) {
      key <- as.character(x)
      if (key %in% names(rename_map)) return(as.name(rename_map[[key]]))
      return(x)
    }
    if (is.character(x)) {
      x[x == "main8_no_incumbent"] <- "design_no_incumbent"
      return(gsub("manuscript v6", "support specification", x, fixed = TRUE))
    }
    if (is.call(x) || is.pairlist(x) || is.expression(x)) {
      for (i in seq_along(x)) x[i] <- list(rewrite(x[[i]]))
    }
    x
  }
  rewrite(expr)
}
