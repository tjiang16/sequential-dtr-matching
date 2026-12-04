\name{sequentialDTRmatching-package}
\alias{sequentialDTRmatching-package}
\alias{sequentialDTRmatching}
\docType{package}
\title{Sequential Matching and Inference for Dynamic Treatment Regimes}
\description{
Construct a common matched sample and common strata for multiple dynamic
treatment regimes, estimate their means with reference-weighted Hajek and
augmented estimators, and inspect covariate balance and treatment support.
}
\details{
The public design interfaces support multiple binary decision stages.
\code{\link{fit_external_outcomes_two_stage}} implements the current
all-unmatched, unpenalized backward outcome regressions for exactly two active
decisions. The shared second-stage model uses all unmatched outcomes; each
first-stage regression uses the same training individuals with its regime's
continuation pseudo-outcome. Evaluation outcomes are not used to train models.

Analytic inference conditions on the constructed design and fixed working
functions under reference assignment. The refitted two-pool bootstrap holds
matching and strata fixed. These procedures do not automatically establish
population representativeness or observational double robustness.

Actual optimization requires a separately installed Gurobi R interface and a
valid user-configured license. Loading this package, building an optimization
model, fitting the external OLS models, and evaluating fixed-design estimates
do not call Gurobi. No application individual-level data are distributed.
}
\author{Tianyang Jiang, Mengxin Yu, Ying-Qi Zhao, Dylan Small, and Ruoqi Yu.}
\seealso{
\code{\link{run_longitudinal_design}},
\code{\link{analyze_longitudinal_design}},
\code{\link{diagnose_saved_longitudinal_design}},
\code{\link{fit_external_outcomes_two_stage}},
\code{\link{bootstrap_external_two_stage}}
}
\keyword{package}
