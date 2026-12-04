\name{diagnose_longitudinal_design}
\alias{diagnose_longitudinal_design}
\alias{diagnose_saved_longitudinal_design}
\alias{write_longitudinal_diagnostics}
\alias{print.longitudinal_diagnostics}
\alias{summary.longitudinal_diagnostics}
\title{Covariate Balance, Support and Design Diagnostics}
\description{
Describe balance before and after matching and within strata, along with
branch support, regime followers, reference weights, target preservation and
within-stratum homogeneity. No outcomes are used.
}
\usage{
diagnose_longitudinal_design(X, A, matched_index = NULL, strata = NULL,
  rules = NULL, balance_features = NULL, ratios = NULL, active = NULL,
  target_means = NULL, reference_index = NULL, weights = NULL,
  cumulative_history = TRUE, smd_threshold = 0.1,
  b_fol_min = 0.25, b_cell_min = 0.75, size_bounds = 0.75,
  C_rat = NULL, C_reg_count = NULL)

diagnose_saved_longitudinal_design(design_fit, S = NULL,
  reference_index = NULL, smd_threshold = 0.1)

write_longitudinal_diagnostics(x, path, overwrite = FALSE)

\method{print}{longitudinal_diagnostics}(x, ...)
\method{summary}{longitudinal_diagnostics}(object, ...)
}
\arguments{
\item{X, A, rules, balance_features, ratios, active, weights, cumulative_history}{
Full-cohort aligned inputs as in \code{\link{prepare_longitudinal_design}}.
Diagnostics use raw covariates and the supplied additional basis terms.}
\item{matched_index}{Distinct original-cohort row indices defining the matched
sample, or an aligned logical selection vector. \code{NULL} selects all rows.}
\item{strata}{Optional nonmissing stratum labels in \code{matched_index}
order, not full-cohort order. If omitted, within-stratum checks are unassessed.}
\item{target_means}{Optional frozen stage/branch target list, such as
\code{design_fit$matching$targets}. Targets are raw contemporaneous covariate
means used for descriptive target-preservation comparisons.}
\item{reference_index}{Original-cohort rows defining the reference population
for before-matching comparisons and fixed SMD denominators; \code{NULL} uses
all original rows. May be numeric indices or a logical selection vector.}
\item{smd_threshold}{Finite nonnegative threshold for summarizing the number
of features whose absolute SMD exceeds the threshold.}
\item{b_fol_min, b_cell_min, size_bounds, C_rat, C_reg_count}{Support fractions,
stratum-size bound and optional ratio/regime-weight discrepancy caps corresponding
to \code{\link{stratify_longitudinal}}. Supplied settings determine what is
assessed; these are descriptive checks, not inferred proof assumptions.}
\item{design_fit}{Saved result of \code{\link{run_longitudinal_design}},
including original inputs, matching and partitions.}
\item{S}{One saved partition; optional if exactly one exists.}
\item{x, object}{A \code{longitudinal_diagnostics} result.}
\item{path}{Output directory for diagnostic CSV tables and a \file{README.txt}.
Created recursively if needed.}
\item{overwrite}{Whether to overwrite already existing diagnostic output files.}
\item{...}{Additional arguments, currently unused.}
}
\details{
For each stage and observed treatment-prefix branch, the SMD denominator is
the square root of the average of the two treatment-group sample variances
in the original eligible reference rows. That same denominator is reused for
reference, matched and all stratum comparisons. An absent treatment group or
undefined/zero denominator yields \code{NA} with an explanatory status; inspect
raw mean differences too. Target standardized differences instead use the
full reference sample SD for that stage.

The saved-design wrapper validates alignment and uses the original design's
settings. Its descriptive SMDs cover cumulative raw history plus supplied
stage-specific extra features, including when stratification itself used a
contemporaneous-only balance basis. It also adds optimization discrepancy,
matching-slack and solver-history tables. The optimization tables retain the
actual fitted basis.

Support diagnostics include full-regime follower counts and weighted effective
sample sizes. Missing regime inputs mean regime support is unassessed, not
passed. These checks do not verify reference-assignment assumptions, causal
identification, working-model correctness or population representativeness.
}
\value{
The diagnostic functions return an object of class
\code{longitudinal_diagnostics}. Fields include original/reference/matched
sample sizes, \code{matched_index}, \code{balance} (feature-level SMDs),
\code{balance_summary} (including maximum and mean absolute SMDs),
\code{target_preservation}, branch \code{support}, \code{follower_support},
\code{regime_weights}, \code{homogeneity}, \code{stratum_sizes}, \code{checks}
and interpretation notes. The saved-design wrapper adds
\code{optimization_balance}, \code{optimization_ratio},
\code{optimization_regime_weights}, \code{matching_slacks} and
\code{solver_history}.

\code{print} returns the object invisibly; \code{summary} returns sample,
checks, balance, followers and homogeneity summaries. The writer returns the
normalized output file paths invisibly.
}
\examples{
A <- as.matrix(expand.grid(A1 = 0:1, A2 = 0:1))[rep(1:4, each = 12), ]
x <- rep(seq_len(12), 4)
X <- list(cbind(x = x), cbind(z = sin(x)))
rules <- list(always = matrix(1, nrow(A), 2))
d <- diagnose_longitudinal_design(X, A,
  strata = rep(rep(1:2, each = 6), 4), rules = rules)
d$balance_summary
summary(d)$sample
}
\seealso{\code{\link{compare_longitudinal_strata}},
\code{\link{run_longitudinal_design}}}
