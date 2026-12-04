\name{stratify_longitudinal}
\alias{stratify_longitudinal}
\alias{build_longitudinal_strata_model}
\title{Common Constrained Stratification of a Matched Sample}
\description{
Partition the supplied individuals into common strata, balancing covariates and
reference treatment ratios while maintaining regime-follower support. The
runner alternates constrained assignments with center updates.
}
\usage{
stratify_longitudinal(X, A, rules = NULL, S, balance_features = NULL,
  ratios = NULL, lambda_balance = 5, lambda_ratio = 5,
  lambda_regime = 10, b_fol_min = 0.25, b_cell_min = 0.75,
  C_rat = 1, C_reg_count = 5, size_bounds = 0.75,
  weights = NULL, cumulative_history = TRUE, max_iter = 20L,
  tol = 0.01, time_limit = 120, solver_threads = 1L,
  kmeans_nstart = 20L, seed = 1L, verbose = FALSE,
  solver = NULL, return_model = FALSE, active = NULL)

build_longitudinal_strata_model(design, S, centers,
  lambda_balance = 5, lambda_ratio = 5, lambda_regime = 10,
  b_fol_min = 0.25, b_cell_min = 0.75, C_rat = 1,
  C_reg_count = 5, size_bounds = 0.75)
}
\arguments{
\item{X, A, rules, balance_features, ratios, weights, cumulative_history, active}{
Inputs as in \code{\link{prepare_longitudinal_design}}, restricted to the same
matched rows in the same order. Covariates are standardized by the runner.}
\item{S}{Positive integer number of strata.}
\item{lambda_balance, lambda_ratio}{Nonnegative imbalance and treatment-ratio
penalties. Scalars apply throughout; stage/branch lists allow separate penalties.
Balance penalties can be feature-specific inside stage entries.}
\item{lambda_regime}{Nonnegative penalty for stratum-specific regime reference
weight discrepancies. Scalar, or one value per regime; named values must match
\code{names(rules)}.}
\item{b_fol_min}{Fraction in \eqn{(0,1]} defining each relevant branch's per-stratum
complete-follower lower bound as \code{max(2, floor(b_fol_min * total / S))}.}
\item{b_cell_min}{Fraction in \eqn{(0,1]} defining each observed branch's
per-stratum size lower bound as \code{max(1, floor(b_cell_min * total / S))}.}
\item{C_rat}{Nonnegative upper bound on absolute branch-stratum discrepancies
between treated count and reference-probability times branch-stratum size.}
\item{C_reg_count}{Nonnegative upper bound on regime reference-weight discrepancy
slacks, measured relative to the matched-sample reference-weight mean.}
\item{size_bounds}{\code{NULL} for minimum size one, or a positive numeric
value. The first element defines minimum stratum size as
\code{max(1, floor(size_bounds[1] * n / S))}; no upper size bound is imposed.}
\item{max_iter}{Maximum number of assignment/center-update iterations.}
\item{tol}{Stop when the maximum squared center displacement is smaller than
this nonnegative threshold.}
\item{time_limit}{Positive solver time limit in seconds for each assignment solve.}
\item{solver_threads}{Positive integer number of solver threads.}
\item{kmeans_nstart}{Positive number of initializations for the preliminary
k-means centers when there are enough distinct rows.}
\item{seed}{Nonnegative integer seed for initialization. The caller's random
number state is restored.}
\item{verbose}{Whether to print iteration and solver progress.}
\item{solver}{\code{NULL} for Gurobi, or a supplied
\code{function(model, params)} returning an incumbent vector \code{x} and
optional solver diagnostics.}
\item{return_model}{Return the first prepared assignment model instead of
calling the solver. This mode needs no Gurobi installation or license.}
\item{design}{Prepared matched-sample inputs from
\code{\link{prepare_longitudinal_design}}.}
\item{centers}{Finite numeric \code{S} by \code{ncol(design$Phi)} matrix of
fixed centers for the model builder.}
}
\details{
This function stratifies exactly the rows supplied; it does not perform matching.
Use \code{\link{run_longitudinal_design}} to coordinate matching and row subsetting.
The strata are shared across all supplied regimes.

The assignment model uses weighted branch-specific covariate geometry, treatment
balance, treatment-ratio and regime-weight penalties, and support safeguards.
An infeasible support request or invalid/missing solver incumbent raises an error.
A feasible limited solve can be returned and is not an optimality certificate.
Reaching the iteration budget does not establish center convergence.
}
\value{
The runner returns \code{stratum} in supplied-row order, binary \code{assignment},
updated \code{centers}, \code{status}, objective/distance/penalty components,
\code{history}, \code{stop_reason}, \code{iterations}, prepared \code{design},
model \code{metadata}, and balance, support, ratio and regime-weight diagnostics.
The final updated-center objective is distinct from the last fixed-center
assignment objective, also retained in the result.

The builder and \code{return_model = TRUE} return a list containing
\code{model}, \code{metadata}, \code{design} and \code{centers}, without solving.
}
\seealso{\code{\link{run_longitudinal_design}},
\code{\link{diagnose_longitudinal_design}}}
