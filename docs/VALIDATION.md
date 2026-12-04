# Validation of the installable R package

Checked on 2026-12-04 using R 4.5.2 and Matrix 1.7.4 on macOS. The package name is `sequentialDTRmatching`, version `0.1.0`. These are local results; no GitHub upload, remote Actions result, CRAN submission, public release tag or DOI is claimed.

## Installation and standard package checks

- `R CMD build` produced the source installation archive.
- `R CMD check --no-manual` finished with **Status: OK**: zero errors, warnings or notes in the final check summary. Installed function help examples and every test suite ran successfully.
- Installation into an isolated temporary R library succeeded. `library(sequentialDTRmatching)`, all 18 public exports, help pages, installed examples and `citation("sequentialDTRmatching")` were checked.
- Installation and loading do not require a Gurobi license and do not load Gurobi, change the working directory or advance the random-number state.
- The ordinary dependency checks used locally installed packages; this was not an online CRAN submission check. On a machine without the optional Gurobi R package, `_R_CHECK_FORCE_SUGGESTS_=false` permits checking with an unavailable-suggested-package NOTE. That NOTE is separate from errors or warnings in package code.

## Tests of the installed namespace

`Rscript --vanilla scripts/check.R --release` installed the current source into a fresh temporary library and passed **14 test programs and 5 installed examples**, reporting **163 test groups**. Tests call the installed package namespace rather than sourcing production R files. The test entry points also support the stdin execution used by `R CMD check`.

Coverage includes input/ID alignment, multiple-decision design constraints, fixed-design reference weights, Hajek and augmented point estimates, independent analytic-variance formulas, SMD denominators, all-unmatched OLS, independent two-pool resampling with literal model refits, failed-draw retention, and package exports/help/citation. Solver-model fixtures do not use a real optimizer. Two optional comparisons with historical research-source files are explicitly skipped when those external files are absent; independent portable formula tests still run.

## Preservation of the current augmented workflow

The source distribution immediately before packaging was preserved for comparison. On its fixed synthetic training/evaluation example, the installed package produced exactly identical first-/second-stage predictions, Hajek and augmented analytic result tables, and 20 refitted bootstrap draws, summaries and ID-bound sampling plans. The bootstrap used a fixed seed. This is a packaging regression check, not a new full paper simulation.

Eighteen of the 19 files under `R/` remain byte-identical to that source distribution, including the external OLS/bootstrap and point/variance implementations. The only edited implementation file, `R/stratification.R`, removes session-wide dependency attachment and an unused local variable; its mathematical calculation is retained. Package imports explicitly declare the standard functions used by those implementations.

The all-unmatched procedure remains: one shared second-stage OLS model, first-stage regressions on regime-specific pseudo-responses using the same entire training pool, and replacement of only the current action during prediction. There is no follower filtering, ridge, cross-fitting or silent rank-deficiency fallback.

Before packaging, the method module had exact prediction, point-estimate and analytic-variance agreement with the frozen current Appendix A.5 implementation on one original LL and one original NL input. Those private fixtures remain outside this package. The public bootstrap implements the resampling procedure but does not promise the archived study's exact random stream.

## Real optimizer integration

The installed two-stage example was also run from a temporary working directory with Gurobi 12.0.3 and a valid separately configured license. It completed matching, S=2 stratification, design diagnostics, four-regime Hajek/augmented analytic inference and **20 of 20** illustrative bootstrap draws. Of 240 synthetic individuals, 128 were matched and 112 remained for training.

Each optimization uses the explicit small time budgets in the example. Different solver versions or feasible incumbents can change retention or estimates; no global-optimality or cross-platform bitwise claim is made. License information, raw solver logs and the local test library are excluded from the distribution.

## Distribution

The GitHub upload archive contains source, English documentation, synthetic examples and tests. It excludes build/check output, local installed packages, study data and credentials. `MANIFEST.csv` records file sizes and SHA-256 digests for the distribution, excluding the manifest itself. The R installation archive contains the package files selected by the build rules; it is different from the GitHub source upload ZIP.
