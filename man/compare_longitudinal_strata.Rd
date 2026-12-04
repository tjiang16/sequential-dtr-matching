\name{compare_longitudinal_strata}
\alias{compare_longitudinal_strata}
\alias{write_longitudinal_comparison}
\alias{print.longitudinal_strata_comparison}
\alias{summary.longitudinal_strata_comparison}
\title{Compare Saved Candidate Numbers of Strata on One Matched Sample}
\description{
Compare support, covariate balance and homogeneity across already constructed
candidate partitions. Optionally identify a homogeneity plateau subject to
explicitly supplied admissibility requirements. No outcomes or new solves are used.
}
\usage{
compare_longitudinal_strata(design_fit, reference_index = NULL,
  smd_threshold = 0.1, min_followers = NULL, min_ess = NULL,
  max_abs_smd = NULL, homogeneity_tolerance = NULL)

write_longitudinal_comparison(x, path, overwrite = FALSE)

\method{print}{longitudinal_strata_comparison}(x, ...)
\method{summary}{longitudinal_strata_comparison}(object, ...)
}
\arguments{
\item{design_fit}{Saved \code{\link{run_longitudinal_design}} result retaining
one matched sample, original inputs and candidate partitions/statuses.}
\item{reference_index}{Original-cohort rows defining fixed reference SMD
denominators; \code{NULL} uses all original rows.}
\item{smd_threshold}{Nonnegative descriptive threshold used in balance
summaries; this alone does not impose a candidate-admissibility cutoff.}
\item{min_followers}{Optional nonnegative integer lower cutoff for complete
regime follower counts used in candidate support checks.}
\item{min_ess}{Optional finite nonnegative lower cutoff for weighted effective
sample size used in candidate support checks.}
\item{max_abs_smd}{Optional finite nonnegative upper cutoff for absolute SMD.
Undefined required comparisons cannot silently pass the cutoff.}
\item{homogeneity_tolerance}{Optional finite nonnegative tolerance for absolute
reductions in weighted within-stratum/total sum-of-squares ratio. If omitted,
no plateau recommendation is made. See Details.}
\item{x, object}{A \code{longitudinal_strata_comparison} result.}
\item{path}{Directory for comparison CSV tables and a \file{README.txt};
created recursively if needed.}
\item{overwrite}{Whether to replace existing comparison output files.}
\item{...}{Additional arguments, currently unused.}
}
\details{
Every requested candidate is retained in the summary, including failed or
missing partitions. Diagnostics check shared sample/input alignment. Balance
uses fixed original-reference treatment-group pooled SDs within eligible
observed-history branches. Undefined SMDs are counted; equal means with zero
reference variance are reported separately from unknown required comparisons.

Homogeneity uses the weighted \code{Phi} within/total sum-of-squares ratio on
the matched sample, with smaller values indicating greater homogeneity. Gains
are absolute reductions in that ratio, not relative percent reductions or
reductions divided by increments in \code{S}. Comparisons require the same
geometry. A plateau requires at least one larger admissible candidate, complete
assessment of all larger required candidates, and no nonmonotonic deterioration.
Assessed inadmissible candidates may be excluded. A recommendation can be
withheld when evidence is incomplete.

The result is an outcome-blind design comparison. It does not demonstrate
reference-assignment assumptions, causal identification or outcome-model
correctness. Limited solver status and iteration-budget termination are
reported without treating them as proof of optimality or convergence.
}
\value{
Object of class \code{longitudinal_strata_comparison}, with candidate-level
\code{summary}, \code{candidate_status}, per-candidate \code{diagnostics},
pairwise \code{comparisons}, \code{recommendation} (selected \code{S}, status
and reason), \code{settings}, \code{matching_warnings}, interpretation notes,
and combined detailed diagnostic tables.

\code{print} returns its input invisibly. \code{summary} returns the candidate,
comparison, recommendation and settings summaries. The writer saves tables,
recommendation and interpretation notes and returns output paths invisibly.
}
\seealso{\code{\link{diagnose_saved_longitudinal_design}},
\code{\link{run_longitudinal_design}}}
