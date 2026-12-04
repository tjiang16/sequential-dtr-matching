\name{fit_external_outcomes_two_stage}
\alias{fit_external_outcomes_two_stage}
\alias{predict_external_outcomes_two_stage}
\title{Fit All-Unmatched Backward OLS Models and Predict Matched Individuals}
\description{
Fit a shared second-stage outcome regression and regime-specific first-stage
continuation regressions on all individuals in an external training pool.
Generate regime predictions on a disjoint evaluation pool for augmented inference.
}
\usage{
fit_external_outcomes_two_stage(train, target)
predict_external_outcomes_two_stage(fit, target)
}
\arguments{
\item{train}{List with \code{id}, \code{A}, \code{rules}, \code{history_bases}
and \code{Y}, describing the unmatched training individuals. See Details.}
\item{target}{List with \code{id}, \code{A}, \code{rules} and
\code{history_bases} for the matched evaluation individuals. Its \code{Y}, if
present, is ignored by fitting and prediction. Source IDs must be disjoint from
the training IDs; basis columns and regime names must match training.}
\item{fit}{Result of \code{fit_external_outcomes_two_stage}.}
}
\details{
Both decisions must be active for every individual. Each pool's \code{id} is
a nonempty vector of source identifiers. \code{A} is a finite numeric binary
two-column matrix. \code{rules} is a uniquely named list of binary two-column
regime-action matrices. \code{history_bases} is a list of two complete finite
numeric predecision matrices; all matrix row names must equal
\code{as.character(id)} in order. Training \code{Y} is a finite numeric vector
in that order.

Basis column names must be unique and cannot be \code{(Intercept)}, \code{A1}
or \code{A2}; exclude the intercept and plain action columns because the fitter
adds them once. Supply all intended matching/stratification basis terms
explicitly. Stage-one predictors use baseline information; stage-two predictors
use information available before the second decision. Existing history/rule
terms are retained; extra action-by-basis interactions are not generated.

One shared OLS model fits \code{Y ~ B2 + A1 + A2} on all training rows. For each
regime, replace only current \code{A2} with its rule in the prediction matrix,
retaining observed past \code{A1} and the predecision history. Those training
predictions form a pseudo-outcome, regressed on \code{B1 + A1} using the same
all-unmatched rows. First-stage regime predictions replace only \code{A1}.
Second-stage information enters the first-stage response, not its predictors.

Every regression is unpenalized and must have full column rank and more training
rows than columns. Rank deficiencies and failed numerical checks raise errors;
there is no ridge fallback, cross-fitting, follower filtering, dropped column
fallback or prediction clipping. All matched outcomes are reserved for final
estimation. The caller defines the disjoint pools; the saved-design wrapper
\code{\link{analyze_longitudinal_design}} obtains them from matched indices.
}
\value{
The fitter returns a list containing \code{shared_model_stage2},
\code{models_stage1} named by regime, \code{training_ids}, \code{evaluation_ids},
\code{training_pseudo_outcomes}, \code{basis_names}, \code{specification} and
\code{predictions}. Each regression records coefficients, feature names, rank,
number of training rows and its normal-equation residual check.

The predictor returns the same structure as \code{fit$predictions}: a named
regime list of evaluation-row-by-two matrices with columns \code{stage1} and
\code{stage2}. These matrices can be passed to
\code{\link{estimate_augmented_variance_longitudinal}}.
}
\examples{
# The installed example uses synthetic disjoint pools and needs no Gurobi.
example_env <- new.env()
sys.source(system.file("examples", "external_augmented.R",
                      package = "sequentialDTRmatching", mustWork = TRUE),
           envir = example_env)
e <- example_env$external_augmented_example()
fit <- fit_external_outcomes_two_stage(e$train, e$target)
pred <- predict_external_outcomes_two_stage(fit, e$target)
result <- estimate_augmented_variance_longitudinal(
  e$target$Y, e$target$A, e$strata, e$target$rules, pred,
  q_ref = c(0.5, 0.5))
result$estimates
stopifnot(length(intersect(fit$training_ids, fit$evaluation_ids)) == 0)
}
\seealso{\code{\link{bootstrap_external_two_stage}},
\code{\link{analyze_longitudinal_design}}}
