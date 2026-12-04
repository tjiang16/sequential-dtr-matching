\name{bootstrap_external_two_stage}
\alias{bootstrap_external_two_stage}
\title{Independent Training and Matched-Sample Bootstrap with Model Refitting}
\description{
Independently resample a fixed unmatched training pool and a fixed matched
evaluation pool, refitting all backward OLS models in every draw. Return
normal intervals centered on the original augmented estimate.
}
\usage{
bootstrap_external_two_stage(train, target, strata, B = 1000L,
  q_ref = NULL, ratios = NULL, seed = 1L, plan = NULL,
  conf_level = 0.95)
}
\arguments{
\item{train, target}{Disjoint two-stage input lists described in
\code{\link{fit_external_outcomes_two_stage}}. Both require finite \code{Y}
for this function. Original source IDs must be unique within each pool.
Evaluation outcomes enter estimation, not working-model training.}
\item{strata}{Nonmissing stratum labels in \code{target$id} order.}
\item{B}{Integer number of bootstrap draws, at least two.}
\item{q_ref, ratios}{Fixed reference probabilities or treated:control ratios,
as in \code{\link{estimate_hajek_longitudinal}}. If both are supplied they
must agree.}
\item{seed}{Integer seed used when generating a new resampling plan. The
caller's random number state is restored. Ignored if \code{plan} is supplied.}
\item{plan}{\code{NULL} to generate a plan, or a prior returned \code{plan}
with identical source IDs, evaluation actions, strata and \code{B}. Its
\code{training_indices} and \code{target_indices} matrices have one column per
draw; matched indices must preserve the original stratum-by-observed-path cells.}
\item{conf_level}{Confidence level strictly between zero and one.}
}
\details{
Each draw samples the unmatched training pool with replacement at its original
size. Independently, it samples evaluation individuals with replacement within
each original stratum-by-observed \code{(A1, A2)} cell, keeping cell sizes fixed.
Repeated source IDs are preserved in resampled copies. The shared second-stage
OLS and every first-stage continuation regression are refitted in each draw.

The bootstrap standard error is the sample standard deviation of the draw
estimates. The interval is the original point estimate plus or minus a normal
critical value times this standard error, not a percentile interval or an
interval centered on the bootstrap mean. Each failed draw remains in
\code{errors}; any failure withholds final bootstrap standard errors and
intervals instead of silently discarding or replacing the draw.

Matching, strata, basis definitions, regime rules and reference probabilities
are fixed. The procedure does not repeat design construction or automatically
account for the difference between matched-sample and population regime means.
This in-memory interface supplies no checkpoint/resume or cluster submission.
Its random stream need not equal a frozen paper-specific bootstrap computation.
}
\value{
A list with the original analytic \code{point} result and \code{outcome_fit},
regime-level \code{summary} (original estimate, bootstrap SE and normal interval),
a \code{B}-by-regime \code{draws} matrix, the source-ID-bound \code{plan},
per-draw \code{errors}, \code{B_requested}, \code{B_valid}, logical
\code{complete}, and \code{specification}. Inspect \code{complete} and
\code{errors} before interpreting intervals.
}
\seealso{\code{\link{fit_external_outcomes_two_stage}},
\code{\link{estimate_augmented_variance_longitudinal}}}
