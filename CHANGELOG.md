# Changes

## 0.1.0-rc1 — prepared 2026-12-02, not yet released

- Self-contained R source library for sequential matching, common stratification, reference-weighted Hájek and augmented inference, and SMD/support diagnostics.
- Current two-stage outcome fitting uses all unmatched individuals, one shared second-stage OLS regression, and regime-specific first-stage pseudo-responses on the same training rows. No follower-filtered fits, ridge or cross-fitting are used by this route.
- Independent training and matched-cell bootstrap resamples refit the working models. Original point and Section 4.4 variance algorithms are retained.
- Standalone examples, complete check runner, license-free CI and input/output documentation.
- Script entry points support paths containing spaces.
- Historical smoother adapters, private application inputs, simulation checkpoints, manuscript assets and scheduler recovery files are excluded.

Repository name: sequential-dtr-matching. Software citation follows the five manuscript authors in their requested order. The source code is MIT licensed. The actual GitHub URL will be added when the repository is created. A release tag and DOI have not been created.
