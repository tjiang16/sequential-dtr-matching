# Settings used by the final simulation design runs.
# Core function defaults are preserved; this preset supplies production settings.

simulation_design_config <- function() {
  list(
    S = c(3L, 5L, 10L, 15L, 20L),
    matching = list(
      C_bal = 8, C_tar = 5, stage1_lambda = c(.1, .1),
      stage2_lambda = c(X_a1 = 3, X_a0 = .1, Z_a1 = 1.5, Z_a0 = .1),
      extra_lambda = c(stage1 = .1, stage2_a1 = 3, stage2_a0 = .1),
      solver = list(stage1 = 50, stage2 = 200)),
    stratification = list(
      max_iter = 20L, tol = .01, time_limit = 120,
      lambda_tc1 = 5, lambda_tc2a = 80, lambda_tc2b = 30,
      lambda_ratio = 5, lambda_regime = 50,
      b_fol_min = .25, C_reg_count = 5, b_cell_min = .75, C_rat = 1,
      kmeans_nstart = 20L, size_bounds = .75, solver_threads = 1L))
}

# Evaluate the four prespecified simulation rules on observed histories.
# These are decision vectors for design, not potential-outcome calculations.
simulation_regime_rules <- function(data) {
  n <- nrow(data)
  list(
    static1 = list(A1 = rep(1L, n), A2 = rep(1L, n)),
    static4 = list(A1 = rep(0L, n), A2 = rep(0L, n)),
    dynamic1 = list(A1 = as.integer(data$X1 < .6 & data$X2 < .6),
                    A2 = as.integer(data$Z3 < .3)),
    dynamic2 = list(A1 = as.integer(data$X3 < .25),
                    A2 = as.integer(data$Z3 < .2)))
}
