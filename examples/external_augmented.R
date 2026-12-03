# Minimal external two-stage OLS -> matched prediction -> analytic inference.
# Rscript examples/external_augmented.R; synthetic fixed design, no optimization.
external_augmented_example <- local({
  paths <- vapply(sys.frames(), function(f) {
    p <- get0("ofile", f, inherits = FALSE)
    if (is.character(p) && length(p) == 1L) p else ""
  }, character(1L))
  paths <- paths[nzchar(paths)]
  script <- if (length(paths)) tail(paths, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  script <- gsub("~+~", " ", script, fixed = TRUE)
  module <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
  function() {
    api <- new.env(parent = environment())
    sys.source(file.path(module, "load.R"), api)
    api$load_sequential_design(module, api)
    pools <- api$longitudinal_boot_rng(20261202L, {
      make_pool <- function(n, prefix) {
        ids <- paste0(prefix, seq_len(n))
        A <- as.matrix(expand.grid(A1 = 0:1, A2 = 0:1))[rep(1:4, each = n / 4), ]
        x <- rnorm(n); v <- rnorm(n)
        z <- .4 * x + .3 * A[, 1L] + rnorm(n)
        aligned <- function(m) { rownames(m) <- ids; m }
        # Basis stage 1 is baseline-only. Stage 2 retains observed history.
        # Exclude intercept and plain action columns: the fitter adds them once.
        bases <- list(aligned(cbind(x = x, v = v)),
                      aligned(cbind(x = x, v = v, z = z)))
        rules <- list(always = aligned(matrix(1, n, 2)),
          never = aligned(matrix(0, n, 2)),
          dynamic = aligned(cbind(as.numeric(x > 0), as.numeric(z > 0))))
        list(id = ids, A = aligned(A), history_bases = bases, rules = rules,
          Y = 2 + x + .2 * v + .5 * z + A[, 1L] + .8 * A[, 2L] +
            .3 * x * z + rnorm(n, sd = .5))
      }
      list(train = make_pool(320L, "unmatched_"), target = make_pool(160L, "matched_"))
    })
    strata <- rep(1:2, length.out = length(pools$target$id))
    # Target Y and strata never enter outcome fitting; IDs must be disjoint.
    fit <- api$fit_external_outcomes_two_stage(pools$train, pools$target)
    common <- list(Y = pools$target$Y, A = pools$target$A, strata = strata,
                   rules = pools$target$rules, q_ref = c(.5, .5))
    augmented <- do.call(api$estimate_augmented_variance_longitudinal,
      c(common, list(predictions = fit$predictions)))
    hajek <- do.call(api$estimate_hajek_longitudinal, common)
    comparison <- merge(hajek$estimates[, c("regime", "estimate", "variance")],
      augmented$estimates[, c("regime", "estimate", "variance")], by = "regime",
      suffixes = c("_hajek", "_augmented"), sort = FALSE)
    list(train = pools$train, target = pools$target, strata = strata, fit = fit,
         augmented = augmented, hajek = hajek, comparison = comparison)
  }
})
if (sys.nframe() == 0L) {
  result <- external_augmented_example()
  cat("Synthetic two-stage example; external all-row OLS, fixed strata, analytic variances.\n")
  print(result$comparison, row.names = FALSE)
  cat("No matching, simulation rerun, tuning, bootstrap or output files.\n")
}
