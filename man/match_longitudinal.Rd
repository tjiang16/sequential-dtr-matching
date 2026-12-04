\name{match_longitudinal}
\alias{match_longitudinal}
\alias{build_longitudinal_match_model}
\title{Sequential Matching with Nested Selected Samples}
\description{
Construct and solve stage-specific mixed-integer matching models, preserving
previously selected samples and carried-forward covariate targets. The model
builder supports inspection without invoking an optimizer.
}
\usage{
match_longitudinal(X, A, balance_features = NULL, ratios = NULL,
  target_means = NULL, lambda_balance = 0.1, lambda_target = 0.1,
  C_bal = 5, C_tar = 5, scale = TRUE,
  solver_control = list(Threads = 1L, Seed = 0L, OutputFlag = 0L,
    WorkLimit = 200), solver = NULL, active = NULL)

build_longitudinal_match_model(design, k, selected, targets = NULL,
  lambda_balance = 0.1, lambda_target = 0.1, C_bal = 5, C_tar = 5)
}
\arguments{
\item{X, A, balance_features, ratios, scale, active}{Aligned covariates,
actions, additional features, treated:control count ratios, scaling flag and
eligibility indicators, as in \code{\link{prepare_longitudinal_design}}.
Matching uses cumulative covariate history.}
\item{target_means, targets}{Optional raw contemporaneous covariate targets:
a list of up to \eqn{K} stage entries, each a named list of observed prefix
branches containing vectors of covariate means. Stage entries may be named
\code{stage1}, \code{stage2}, etc. Branch names are \code{root} at stage one and
binary prefix strings thereafter. Unspecified current-stage targets use the
previously selected sample. At later stages, the builder requires the frozen
targets returned by the preceding builder for all relevant earlier branches.}
\item{lambda_balance, lambda_target}{Finite nonnegative objective penalties
for treatment-group imbalance and target discrepancies. Each is scalar or a
length-\eqn{K} stage list; a stage entry may contain a scalar, feature-specific
vector or named branch list. A global named branch list may instead use keys
such as \code{root}, \code{01}, or \code{k3/01}.}
\item{C_bal, C_tar}{Finite nonnegative scalar upper bounds on balance and
target discrepancy slacks.}
\item{solver_control}{Named solver parameters shared across stages, or a list
of stage-specific parameter lists. Defaults include a work budget. Supplying
\code{TimeLimit} replaces the default \code{WorkLimit}; explicitly supplying
both is rejected.}
\item{solver}{\code{NULL} to use \code{gurobi::gurobi}, requiring a separate
installation and license, or a function \code{function(model, params)} that
returns a solver-style list containing the incumbent vector \code{x}.}
\item{design}{A list returned by \code{\link{prepare_longitudinal_design}}.}
\item{k}{Integer stage index between one and \code{design$K}.}
\item{selected}{Distinct original-sample row indices eligible for this stage,
or a logical selection vector of length \code{design$n}. At stage one use all
rows; later stages use the preceding selected rows.}
}
\details{
Targets for a new stage are computed before that stage's optimization. Earlier
stage targets and branch identities are carried forward without recomputation.
Later stages cannot reintroduce previously excluded individuals. Outcomes are
not inputs to matching.

The runner checks returned incumbents against constraints, bounds and binary
integrality. A feasible incumbent at a solver limit can be accepted; feasibility
is not a certificate of global optimality. Empty, invalid or missing incumbents
raise an error. Default budgets and penalties describe software defaults, not
a recommendation for every scientific setting.
}
\value{
\code{match_longitudinal} returns final original-row \code{matched_index},
per-stage \code{stages}, frozen \code{targets} (also \code{target_means}), and
\code{design}. Stage entries include selected indices, selection values,
slacks, target values, constraint metadata, solver diagnostics and feasibility
checks.

\code{build_longitudinal_match_model} returns the sparse solver \code{model},
updated \code{targets} and \code{targets_scaled}, and constraint/variable
\code{metadata}; it does not call a solver.
}
\seealso{\code{\link{prepare_longitudinal_design}},
\code{\link{run_longitudinal_design}}, \code{\link{stratify_longitudinal}}}
