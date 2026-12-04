# Final simulation choices. Generic algorithms never reference these names,
# thresholds, column selections, feature counts or production budgets.

simulation_balance_features <- function(data, rules = simulation_regime_rules(data)) {
  build_regime_balance_features(
    X1 = as.matrix(data[paste0("X", 1:5)]),
    H2 = as.matrix(data[c(paste0("X", 1:5), paste0("Z", 1:5))]),
    A1 = data$A1, rules = rules, regimes = c("dynamic1", "dynamic2"))
}

simulation_matching_control <- function(cfg) {
  list(
    stage_one = list(lambda = cfg$stage1_lambda, ratio = c(1, 1),
      cap1 = cfg$C_bal, cap2 = cfg$C_tar, work_limit = cfg$solver$stage1,
      log_file = "matching_stage1.log"),
    stage_two = list(
      ratios = list(stage1 = c(1, 1), stage2_a1 = c(1, 1), stage2_a0 = c(1, 1)),
      lambda1 = cfg$stage1_lambda[1], lambda2 = cfg$stage1_lambda[2],
      lambda3X = cfg$stage2_lambda[["X_a1"]], lambda4X = cfg$stage2_lambda[["X_a0"]],
      lambda3Z = cfg$stage2_lambda[["Z_a1"]], lambda4Z = cfg$stage2_lambda[["Z_a0"]],
      C_bal = cfg$C_bal, C_tar = cfg$C_tar,
      lambda_extra_a1 = cfg$extra_lambda[["stage2_a1"]],
      lambda_extra_a0 = cfg$extra_lambda[["stage2_a0"]],
      work_limit = cfg$solver$stage2, log_file = "matching_stage2.log"))
}

simulation_stratification_control <- function(config) {
  control <- list(w_X1 = rep(1, 5), w_X2 = rep(1, 5),
    ratio_stage1 = c(1, 1), ratio_stage2_a1 = c(1, 1), ratio_stage2_a0 = c(1, 1),
    cumulative_history = TRUE, verbose = TRUE)
  if (!is.list(config) || (length(config) &&
      (is.null(names(config)) || anyNA(names(config)) || any(!nzchar(names(config))) ||
       anyDuplicated(names(config))))) stop("config must be a uniquely named list")
  for (name in names(config)) control[name] <- config[name]
  control
}

simulation_match_stage_one <- function(d, f, cfg) {
  run_stage_one_matching(as.matrix(d[paste0("X", 1:5)]), d$A1, f$stage1,
                         simulation_matching_control(cfg)$stage_one)
}

simulation_match_stage_two <- function(d, f, idx1, cfg) {
  run_stage_two_matching(as.matrix(d[paste0("X", 1:5)]),
    as.matrix(d[paste0("Z", 1:5)]), d$A1, d$A2, idx1, f,
    simulation_matching_control(cfg)$stage_two)
}

simulation_stratification <- function(d, rules, features, S, config, seed) {
  run_stratification(as.matrix(d[paste0("X", 1:5)]),
    as.matrix(d[paste0("Z", 1:5)]), d$A1, d$A2, rules, features, S,
    simulation_stratification_control(config), seed)
}

run_simulation_design <- function(data, rules = simulation_regime_rules(data),
    S = config$S, config = simulation_design_config(), seed = 1L) {
  features <- simulation_balance_features(data, rules)
  fit <- run_sequential_design(
    X1 = as.matrix(data[paste0("X", 1:5)]), X2 = as.matrix(data[paste0("Z", 1:5)]),
    A1 = data$A1, A2 = data$A2, rules = rules, S = S, features = features,
    matching = simulation_matching_control(config$matching),
    stratification = simulation_stratification_control(config$stratification), seed = seed)
  fit$config <- config
  fit
}
