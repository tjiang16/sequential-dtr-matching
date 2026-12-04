\name{prepare_longitudinal_design}
\alias{prepare_longitudinal_design}
\title{Validate and Prepare Longitudinal Design Inputs}
\description{
Validate aligned stage covariates, observed actions, regime rules and eligibility;
construct standardized balance features and branch-specific clustering geometry.
This function neither selects individuals nor fits outcome models.
}
\usage{
prepare_longitudinal_design(X, A, balance_features = NULL, rules = NULL,
  ratios = NULL, scale = TRUE, weights = NULL,
  cumulative_history = TRUE, active = NULL)
}
\arguments{
\item{X}{List of \eqn{K} finite numeric matrices with the same \eqn{n} rows,
in decision order. Each matrix supplies that stage's covariate block. By default,
earlier blocks are accumulated when constructing a stage's balance basis;
do not unintentionally repeat baseline columns in every block.}
\item{A}{Observed binary treatments: an \eqn{n} by \eqn{K} matrix/data frame,
or a list of \eqn{K} row-aligned vectors.}
\item{balance_features}{\code{NULL}, or a length-\eqn{K} list of additional
predecision numeric feature matrices (or \code{NULL} elements) in the same row
order. Rule and interaction features must be supplied explicitly.}
\item{rules}{\code{NULL}, or a uniquely named list of \eqn{n} by \eqn{K}
binary regime-action matrices, evaluated on the observed histories.}
\item{ratios}{Positive integer treated:control counts, as one length-two pair,
a \eqn{K} by 2 matrix, or a list of \eqn{K} pairs. \code{NULL} means 1:1 at
every stage. For example, \code{c(1, 10)} means one treated per ten controls.}
\item{scale}{Whether to center and scale covariate blocks and additional
balance features. Constant covariate columns use scale one.}
\item{weights}{\code{NULL} for unit weights, or a length-\eqn{K} list of
finite nonnegative covariate weights. Each element is scalar or has one value
per column of the corresponding \code{X} matrix.}
\item{cumulative_history}{Whether stage balance includes all preceding
covariate blocks; if \code{FALSE}, use only the current block plus the supplied
current-stage additional features.}
\item{active}{Optional \eqn{n} by \eqn{K} eligibility indicators. Eligibility
must be constant within each observed treatment-prefix branch and remain false
once a decision has stopped. Inactive observed and regime actions must be zero.
\code{NULL} means every decision is active.}
}
\details{
Missing values, nonnumeric covariates and nonfinite values are not imputed.
All input rows must refer to the same individuals in the same order. Only
information available before each decision should enter its feature basis.
The function checks shape and alignment, but cannot infer when a supplied
covariate was measured.

Reference treatment probabilities are the treated counts divided by the sum of
treated and control counts. The clustering matrix \code{Phi} uses weighted,
branch-specific standardized covariate blocks. Additional balance features
enter the balance constraints, not \code{Phi}. For stopped designs, finite
post-stopping covariate placeholders remain caller choices; they are not
silently discarded.
}
\value{
A prepared design list with \code{n}, \code{K}, validated \code{X}, \code{A},
\code{rules}, \code{extra}, \code{active}, \code{ratios}, reference probabilities
\code{q}, observed-prefix \code{branches}, \code{eligible_branches}, centers,
scales, \code{X_scaled}, \code{balance}, \code{balance_weights}, \code{weights},
and the clustering matrix \code{Phi}. It can be supplied to the model builders.
}
\examples{
A <- as.matrix(expand.grid(A1 = 0:1, A2 = 0:1))[rep(1:4, each = 8), ]
x <- rep(seq_len(8), 4)
X <- list(cbind(x = x), cbind(z = sin(x)))
d <- prepare_longitudinal_design(X, A, ratios = c(1, 1))
c(d$n, d$K)
dim(d$Phi)
# Build the first matching model without calling an optimizer.
m <- build_longitudinal_match_model(d, k = 1, selected = seq_len(d$n))
dim(m$model$A)
}
\seealso{\code{\link{build_longitudinal_match_model}},
\code{\link{build_longitudinal_strata_model}}}
