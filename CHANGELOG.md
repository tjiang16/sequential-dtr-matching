# Changes

## 0.1.0 - package preparation, 2026-12-04

- Converted the existing source distribution into the installable R package `sequentialDTRmatching`, hosted in the existing `sequential-dtr-matching` GitHub repository.
- Added package metadata, explicit public exports, registered S3 methods, R help pages and `citation()` support. Installation and loading do not require Gurobi; actual solves still require the user's own Gurobi interface and license.
- Installed the five synthetic examples and moved method tests to the installed namespace. Retained source-checkout example mirrors and the source loader for compatibility.
- Preserved the current all-unmatched backward OLS specification, independent training/evaluation bootstrap, point-estimation formulas and Section 4.4 analytic variance. Packaging does not introduce follower filtering, ridge or cross-fitting.
- Updated installation, API, dependency and release documentation. Actual test outcomes are recorded in `docs/VALIDATION.md`; this version declaration does not claim a public release tag or DOI.

## 0.1.0-rc1 — prepared 2026-12-02, not yet released

- Self-contained R source library for sequential matching, common stratification, reference-weighted Hájek and augmented inference, and SMD/support diagnostics.
- Current two-stage outcome fitting uses all unmatched individuals, one shared second-stage OLS regression, and regime-specific first-stage pseudo-responses on the same training rows. No follower-filtered fits, ridge or cross-fitting are used by this route.
- Independent training and matched-cell bootstrap resamples refit the working models. Original point and Section 4.4 variance algorithms are retained.
- Standalone examples, complete check runner, license-free CI and input/output documentation.
- Script entry points support paths containing spaces.
- Historical smoother adapters, private application inputs, simulation checkpoints, manuscript assets and scheduler recovery files are excluded.

Repository name: sequential-dtr-matching. Software citation follows the five manuscript authors in their requested order. The source code is MIT licensed. Repository URL: https://github.com/tjiang16/sequential-dtr-matching. A release tag and DOI have not been created.
