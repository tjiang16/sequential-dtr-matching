# Working models and inference

## Fixed design and training sample

Matching and stratification are constructed without outcomes. The current two-stage augmented workflow then trains on all cohort members excluded from the matched sample and predicts the matched evaluation sample. Each working regression uses the entire unmatched training pool; it does not restrict training to observed followers of a regime.

The caller supplies complete predecision bases `B1` and `B2`, including the intended matching/stratification features. Their existing rule/covariate terms are retained. The fitter adds an intercept and observed action main effects; it does not generate additional action-by-basis interactions. All matrices must respect decision timing and the separation of training/evaluation IDs.

## Backward OLS fitting

| Stage | Regression fitted on all unmatched individuals | Prediction for regime g |
|---|---|---|
| Second stage | One shared model, `Y ~ B2 + A1 + A2` | Replace current `A2` by `g2(H2)`; preserve observed past `A1` and the predecision history |
| First stage | For each g, regress its second-stage prediction on `B1 + A1` | Replace current `A1` by `g1(H1)` |

The shared second-stage model generates each regime's predictions on both the training and evaluation pools. Its training predictions are the first-stage pseudo-responses. First-stage models have the same training rows and predictors; only the response varies by regime. Second-stage information enters that response, not the first-stage predictor set.

OLS is unpenalized and requires full column rank. There is no ridge fallback, cross-validation, cross-fitting, follower filtering, or prediction trimming. Unsupported or rank-deficient fits fail explicitly. The public fitter supports exactly two binary decisions, both active for every individual. General K-stage estimation remains available when appropriately constructed external prediction matrices are supplied.

## Point estimates and analytic intervals

The stratified augmented estimator averages first-stage predictions over all matched stratum members and adds normalized sequential residual corrections. Correction k uses matched individuals following the regime through decision k. This follower weighting in the estimator is distinct from filtering the training sample.

The analytic variance uses the Section 4.4 reference-design formula with the supplied working functions treated as fixed. Setting all working predictions to zero recovers the Hájek point estimate and variance. Confidence intervals are normal intervals centered on the original point estimate.

Analytic inference is conditional on the matched sample, strata, and working functions under the reference design. It does not add uncertainty from matching/stratification, estimating target moments, or fitting working models. Using reference probabilities instead of observational assignment probabilities does not supply the usual observational double-robustness guarantee.

## Refitted two-sample bootstrap

Each draw:

1. Independently resamples all unmatched training individuals with replacement, preserving training sample size.
2. Resamples matched evaluation individuals within the original stratum-by-observed `(A1,A2)` cells, preserving each cell's size.
3. Refits the shared second-stage model and all first-stage models, predicts the resampled evaluation rows, and calculates the augmented estimate.

The matched design, strata, basis definitions, regime definitions, and reference probabilities remain fixed. The bootstrap SE is the sample SD of the draw estimates. The reported normal interval is centered on the original estimate; it is neither a percentile interval nor an interval centered on the bootstrap mean. A failed draw is retained and prevents a final interval from being reported.

This bootstrap includes resampling variation in both fixed training and evaluation pools and the corresponding model refits. It does not reconstruct the design or automatically account for the difference between the matched-sample regime mean and a population regime mean.

## Relation to the paper implementations

The public OLS workflow follows the all-unmatched fitting procedure used in the completed Appendix A.5 rerun. The paper's application uses the same backward training/prediction structure with its separately specified ridge models and application basis. This package's external fitter implements OLS, not the application's ridge procedure.

The inference implementation and public OLS predictions were checked against original LL and NL simulation inputs; the recorded checks cover those fixtures, not a new full simulation run. Public bootstrap plans implement the same resampling procedure but do not claim the exact random stream of the frozen paper computation. Full paper reproduction archives are maintained separately from this function library.


## Installed package interface

Package installation changes loading, documentation and dependency handling, not the statistical specification above. The documented functions are exported through the package namespace and can be called after `library(sequentialDTRmatching)`. Helpers remain internal. Installation does not fit models or call Gurobi. The package's tests exercise installed functions and compare the current all-unmatched workflow with independent calculations; recorded execution results are listed in [validation](VALIDATION.md).
