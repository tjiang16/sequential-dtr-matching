\name{estimate_hajek_longitudinal}
\alias{estimate_hajek_longitudinal}
\alias{estimate_augmented_longitudinal}
\alias{estimate_augmented_variance_longitudinal}
\title{Reference-Weighted Hajek and Sequentially Augmented Regime Means}
\description{
Estimate regime means on a fixed matched and stratified sample. The augmented
interfaces accept supplied working-function predictions; they do not fit models.
Analytic intervals use the manuscript's reference-assignment variance formulas.
}
\usage{
estimate_hajek_longitudinal(Y, A, strata, rules, q_ref = NULL,
  ratios = NULL, conf_level = 0.95, multiplicity = 1L,
  variance = TRUE, active = NULL)

estimate_augmented_longitudinal(Y, A, strata, rules, predictions,
  q_ref = NULL, ratios = NULL, active = NULL)

estimate_augmented_variance_longitudinal(Y, A, strata, rules,
  predictions, q_ref = NULL, ratios = NULL, active = NULL,
  conf_level = 0.95, multiplicity = 1L)
}
\arguments{
\item{Y}{Complete finite numeric outcome vector for the matched evaluation
sample, in the same order as every other evaluation input.}
\item{A}{Observed binary actions for that sample, as an \eqn{n} by \eqn{K}
matrix/data frame or list of \eqn{K} vectors.}
\item{strata}{One nonmissing stratum label per evaluation individual.}
\item{rules}{Uniquely named nonempty list of \eqn{n} by \eqn{K} binary regime
actions evaluated on the evaluation individuals' observed histories.}
\item{q_ref}{Length-\eqn{K} vector of fixed reference-design treatment
probabilities strictly between zero and one. If omitted, derive from
\code{ratios}, or use one half at every stage when both are omitted. These are
not estimated observational propensity scores.}
\item{ratios}{Optional treated:control count ratios, as described in
\code{\link{prepare_longitudinal_design}}. If both \code{ratios} and
\code{q_ref} are supplied, they must agree.}
\item{conf_level}{Confidence level strictly between zero and one.}
\item{multiplicity}{Positive integer divisor for the normal-interval tail
probability: use critical probability
\code{1 - (1 - conf_level) / (2 * multiplicity)}. The default one gives ordinary
marginal intervals; no joint covariance matrix is estimated.}
\item{variance}{Whether the Hajek interface also evaluates its analytic
variance and normal confidence interval. If \code{FALSE}, those columns are
\code{NA} and variance-cell support checks are not applied.}
\item{active}{Optional predictable, absorbing eligibility matrix with the
same dimensions as \code{A}. Inactive observed and regime actions must be zero.
See \code{\link{prepare_longitudinal_design}}.}
\item{predictions}{Named list with exactly the names in \code{rules}. Each
element is a finite numeric \eqn{n} by \eqn{K} matrix of the regime's backward
working-function predictions, ordered from stage one to stage \eqn{K}. Rows
must align with \code{Y}; these interfaces cannot detect a row permutation
from IDs.}
}
\details{
The Hajek estimator normalizes full-regime reference weights within each
stratum, then aggregates using observed stratum-size shares. Augmentation adds
the stratum mean of the first-stage prediction and normalized sequential
residual corrections. Correction \eqn{k} uses individuals following the regime
through stage \eqn{k}, with terminal residual outcome \code{Y}.

Positive prefix-follower weight totals are required for every regime and
stratum. Analytic variance additionally requires both observed treatments in
each eligible branch-stratum cell and at least two complete followers in each
regime-relevant variance cell. Unsupported inputs raise an error; no weight
trimming or automatic cell merging is performed.

The augmented variance is the fixed-working-function Section 4.4 formula.
All-zero supplied working predictions recover the Hajek point estimate and
variance. Intervals condition on the matched sample and strata under the
reference design and do not include extra working-model fitting uncertainty,
matching selection, target-moment estimation or stratum construction.
Observational double robustness and coverage of a population regime mean are
not implied by use of these reference probabilities.
}
\value{
All three interfaces return a list with regime-level \code{estimates},
\code{by_stratum}, \code{q_ref}, \code{n} and \code{K}.

The point-only augmented result includes \code{plugin}, \code{total_correction}
and comparison \code{hajek} columns, plus a \code{corrections} table by regime,
stratum and stage. The two analytic interfaces add \code{variance}, \code{se},
\code{ci_lower}, \code{ci_upper} and \code{sigma2} to the estimate table, plus
\code{cell_details}, \code{realized_fractions}, and \code{inference} metadata.
\code{variance} estimates the variance of the mean; \code{sigma2} is its
\eqn{n}-scaled counterpart. Augmented analytic results additionally include
\code{stage_details} and \code{residual_centers}. The Hajek result's
\code{matched_estimate} is the normalized full-follower estimate without
stratification, while \code{estimate} is the stratified estimate.
}
\examples{
# Balanced fixed design with enough followers in every cell; no optimizer.
A <- as.matrix(expand.grid(A1 = 0:1, A2 = 0:1))[rep(1:4, each = 12), ]
x <- rep(seq_len(12) / 12, 4)
Y <- 1 + x + A[, 1] + 0.5 * A[, 2]
strata <- rep(rep(1:2, each = 6), 4)
rules <- list(always = matrix(1, nrow(A), 2), never = matrix(0, nrow(A), 2))
h <- estimate_hajek_longitudinal(Y, A, strata, rules)
zero <- lapply(rules, function(z) z * 0)
a <- estimate_augmented_variance_longitudinal(Y, A, strata, rules, zero)
stopifnot(isTRUE(all.equal(h$estimates$estimate, a$estimates$estimate)),
          isTRUE(all.equal(h$estimates$variance, a$estimates$variance)))
a$estimates
}
\seealso{\code{\link{fit_external_outcomes_two_stage}},
\code{\link{analyze_longitudinal_design}}, \code{\link{bootstrap_external_two_stage}}}
