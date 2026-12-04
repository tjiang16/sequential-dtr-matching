# Updating the existing GitHub repository

This guide compares the installable R package prepared on 2026-12-04 with the 58-file source library prepared on 2026-12-02. The baseline is the local source library, not a live inspection of the private GitHub repository.

Repository: `tjiang16/sequential-dtr-matching`. R package: `sequentialDTRmatching` version `0.1.0`. No GitHub files have been changed by local package preparation.

## Recommended upload

Extract the new GitHub upload ZIP into a fresh folder and upload its contents to the existing repository root. The complete source tree has 84 files, so it fits within the currently documented 100-file browser upload limit. Existing matching paths should be replaced, and new paths added. Do not upload the ZIP file itself as the source tree.

The browser previously skipped hidden files. After uploading the ordinary files, create or edit these three files through GitHub's file editor and paste their current complete local contents:

- `.Rbuildignore` (new)
- `.gitignore` (updated)
- `.github/workflows/check.yml` (updated)

Preserve folder paths such as `man/` and `inst/`. Do not include `.check-results/`, installed R libraries, solver logs or Finder `.DS_Store` files. The separately supplied `.tar.gz` is an R installation artifact; it is not needed in the GitHub source tree.

No old source file needs deletion for this conversion. The old `load.R` remains a compatibility entry; ordinary use now installs the package and calls `library(sequentialDTRmatching)`. The existing GitHub repository may remain private.

After committing, inspect the latest **R package checks** Actions run. Local checks passed, but the remote workflow must be verified separately. A missing optional Gurobi dependency can produce a NOTE; actual package errors or warnings should be investigated.

## Added files (26)

- `.Rbuildignore`
- `DESCRIPTION`
- `LICENSE.md`
- `NAMESPACE`
- `UPLOAD_CHANGES.md`
- `inst/CITATION`
- `inst/examples/compare_strata.R`
- `inst/examples/external_augmented.R`
- `inst/examples/stopped_design_diagnostics.R`
- `inst/examples/three_stage.R`
- `inst/examples/two_stage_workflow.R`
- `inst/simulation/adapters.R`
- `inst/simulation/preset.R`
- `man/analyze_longitudinal_design.Rd`
- `man/bootstrap_external_two_stage.Rd`
- `man/compare_longitudinal_strata.Rd`
- `man/estimate_regime_means.Rd`
- `man/external_outcomes_two_stage.Rd`
- `man/longitudinal_diagnostics.Rd`
- `man/match_longitudinal.Rd`
- `man/prepare_longitudinal_design.Rd`
- `man/run_longitudinal_design.Rd`
- `man/sequentialDTRmatching-package.Rd`
- `man/stratify_longitudinal.Rd`
- `scripts/package-check.R`
- `tests/test_package_interface.R`

## Replaced files (37)

- `.github/workflows/check.yml`
- `.gitignore`
- `CHANGELOG.md`
- `CITATION.cff`
- `LICENSE`
- `MANIFEST.csv`
- `R/stratification.R`
- `README.md`
- `VERSION`
- `docs/API.md`
- `docs/DEPENDENCIES.md`
- `docs/DISTRIBUTION.md`
- `docs/METHODS.md`
- `docs/RELEASE.md`
- `docs/SOURCE_SCOPE.md`
- `docs/VALIDATION.md`
- `examples/compare_strata.R`
- `examples/external_augmented.R`
- `examples/stopped_design_diagnostics.R`
- `examples/three_stage.R`
- `examples/two_stage_workflow.R`
- `scripts/check.R`
- `tests/README.md`
- `tests/helpers.R`
- `tests/run_tests.R`
- `tests/test_external_two_stage.R`
- `tests/test_longitudinal.R`
- `tests/test_longitudinal_analysis.R`
- `tests/test_longitudinal_augmentation.R`
- `tests/test_longitudinal_augmented_variance.R`
- `tests/test_longitudinal_bootstrap.R`
- `tests/test_longitudinal_bootstrap_checkpoint.R`
- `tests/test_longitudinal_comparison.R`
- `tests/test_longitudinal_diagnostics.R`
- `tests/test_longitudinal_estimators.R`
- `tests/test_longitudinal_stopped_design.R`
- `tests/test_two_stage_workflow.R`

## Unchanged files

The remaining 21 files may be left as they are or included in the complete source upload. No scientific data or result files are required.
