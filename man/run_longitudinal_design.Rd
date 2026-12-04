\name{run_longitudinal_design}
\alias{run_longitudinal_design}
\title{Run One Common Matching Followed by Candidate Stratifications}
\description{
Construct an outcome-blind matched sample once, then stratify those same
individuals for one or more candidate numbers of strata.
}
\usage{
run_longitudinal_design(X, A, rules = NULL, S, balance_features = NULL,
  ratios = NULL, matching = list(), stratification = list(),
  active = NULL, on_error = c("stop", "continue"))
}
\arguments{
\item{X, A, rules, balance_features, ratios, active}{Full-cohort row-aligned
design inputs as in \code{\link{prepare_longitudinal_design}}.}
\item{S}{One or more distinct positive integers giving candidate numbers of strata.}
\item{matching}{Named additional controls passed to \code{\link{match_longitudinal}},
such as penalties, caps, target means and solver controls. Do not repeat the
common input arguments.}
\item{stratification}{Named additional controls passed to
\code{\link{stratify_longitudinal}}, such as support bounds and solve budgets.
Do not repeat the common input arguments or \code{S}.}
\item{on_error}{\code{"stop"} stops at a failed stratification;
\code{"continue"} records candidate-specific failures and continues with other
requested \code{S} values. Matching and common malformed-input failures still stop.}
}
\details{
No outcomes are used in constructing the design. All row-aligned inputs are
subset to the selected individuals together. The saved \code{input} contains
the full cohort and full-cohort regime rules, which are required to fit working
models later on unmatched individuals. Candidate partitions share the same
matched sample.
}
\value{
A list with original-cohort \code{matched_index}, the \code{matching} result,
\code{partitions} named by successful \code{S} values, full-cohort prepared
\code{input}, a \code{candidate_status} data frame retaining all requested
candidates, matching \code{warnings}, and saved \code{control} settings.
Each partition's \code{stratum} follows the order of \code{matched_index}.
}
\seealso{\code{\link{match_longitudinal}}, \code{\link{stratify_longitudinal}},
\code{\link{analyze_longitudinal_design}}, \code{\link{compare_longitudinal_strata}}}
