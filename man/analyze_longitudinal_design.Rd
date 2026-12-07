\name{analyze_longitudinal_design}
\alias{analyze_longitudinal_design}
\title{Attach Outcome Analysis to a Saved Common Design}
\description{
Use saved matched indices and strata to compute Hajek or augmented inference.
The current augmented default trains two-stage OLS on the full cohort's unmatched
complement and predicts the matched rows.
}
\usage{
analyze_longitudinal_design(design_fit, Y, S = NULL,
  method = c("hajek", "augmented", "bootstrap"), control = list(), history_bases = NULL,
  predictions = NULL, prediction_ids = NULL)
}
\arguments{
\item{design_fit}{Completed result of \code{\link{run_longitudinal_design}},
including the full-cohort \code{input}, \code{matching}, original-row
\code{matched_index}, and saved \code{partitions}.}
\item{Y}{Complete finite outcome vector in the original full-cohort input-row
order, including matched and unmatched individuals.}
\item{S}{One saved partition to use. May be omitted when exactly one partition exists.}
\item{method}{Use \code{"hajek"} or \code{"augmented"} for point estimates
and analytic inference. Use \code{"bootstrap"} for fixed-design resampling.}
\item{control}{Named arguments for the selected method. For bootstrap,
\code{estimator = "augmented"} is the default. Set \code{estimator = "hajek"}
to resample matched rows alone. Both accept \code{B}, \code{seed},
\code{conf_level} and a compatible \code{plan} for the same design.
The Hajek bootstrap also accepts \code{multiplicity}, \code{ci_method}
(\code{"normal"} or \code{"percentile"}), \code{contrasts} (a numeric
matrix with named rows and one named column per regime), and
\code{allow_partial} (default \code{FALSE}).}
\item{history_bases}{For automatic external fitting, list of two complete
predecision numeric basis matrices in full-cohort order, with row names
\code{as.character(seq_along(Y))}. Include the intended matching/stratification
features, excluding intercept and plain action columns. The fitter does not
substitute raw \code{X} when this argument is omitted.}
\item{predictions}{Optional supplied working predictions for
\code{method = "augmented"}: named regime list of matched-row-by-stage
matrices. This route supports general \eqn{K} without the two-stage fitter.
Do not combine with \code{history_bases}; supplied predictions cannot be reused
for a bootstrap that requires refitting.}
\item{prediction_ids}{Required with supplied \code{predictions}; must equal
\code{design_fit$matched_index} in order, after character conversion.}
}
\details{
The wrapper checks agreement of original inputs, matching records, selected
rows, eligibility, saved partitions and regime actions. It subsets outcomes
once using the saved original-row matched indices. Default external fitting
requires two active decisions, full-cohort rules, at least one unmatched row,
and sufficient full-rank training information.

The unmatched training indices are the complement of \code{matched_index}.
Every working regression uses all those unmatched rows. Matched outcomes are
reserved for final estimation. The backward procedure is detailed in
\code{\link{fit_external_outcomes_two_stage}}.
}
\value{
The selected estimator/bootstrap result, with \code{design_link} recording
matched original-row indices, selected \code{S}, and original/matched sizes.
Current analytic augmentation also returns \code{outcome_fit} (\code{NULL}
for externally supplied predictions) and \code{prediction_ids}. See the direct
estimator and bootstrap help pages for their result fields.

The Hajek bootstrap resamples within each stratum and observed treatment
path, using the same row indices for all regimes. It returns \code{point},
\code{draws}, \code{summary}, \code{covariance}, optional \code{contrasts},
and the reusable \code{plan}. Check \code{complete}, \code{B_valid}
and \code{errors} before using intervals. Failed draws remain in place.
Partial summaries require explicit opt-in and at least two valid draws.
}
\seealso{\code{\link{run_longitudinal_design}},
\code{\link{fit_external_outcomes_two_stage}},
\code{\link{bootstrap_external_two_stage}},
\code{\link{estimate_hajek_longitudinal}}}
