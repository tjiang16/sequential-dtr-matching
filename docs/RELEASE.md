# Package update and release

Repository: <https://github.com/tjiang16/sequential-dtr-matching>. R package name: `sequentialDTRmatching`. The package source is prepared for version `0.1.0`; a source version number does not itself create a GitHub release or DOI. The repository can remain private during review.

## Validate before uploading

1. Install the package's ordinary dependencies, including Matrix. From the repository root, run `Rscript --vanilla scripts/check.R`; it installs the current source into a temporary library and checks that installation. Use `--installed` only for a deliberately selected existing installation. Read `tests/README.md` for the precise test scope.
2. Build the source package and run `R CMD check` as described by the package-check workflow. A system without Gurobi may check with `_R_CHECK_FORCE_SUGGESTS_=false`; real Gurobi integration is a separate, explicitly requested check.
3. Use a clean temporary R library to test installation, `library(sequentialDTRmatching)`, public function calls, help pages, `citation()` and installed examples without access to the research workspace.
4. Verify that the current all-unmatched OLS predictions, point estimates, analytic variances and refitted bootstrap remain consistent with the validated implementation. Record the actual environment and outcomes in `docs/VALIDATION.md`.

Gurobi remains separately installed and licensed by each user. The package supplies no Gurobi license, binary or source. Project code uses the MIT license recorded in `LICENSE` and `LICENSE.md`.

## Update the existing GitHub repository

Upload the package source contents to the repository root, including `DESCRIPTION`, `NAMESPACE`, `man/`, `inst/`, `.Rbuildignore`, `.gitignore`, and `.github/`. Update changed existing files and remove obsolete paths listed by the upload comparison. A browser upload does not automatically delete files that have moved. Preserve the same repository rather than creating a second one solely for the packaging change.

The source package archive produced by `R CMD build` is an installation artifact, not a replacement for the repository's browsable source tree. Research data, full paper reproduction archives, solver licenses, local R libraries and check output directories do not belong in the function repository.

After the upload, inspect the GitHub Actions result for the new commit. Local checks do not establish that the remote workflow ran successfully. Private-repository installation through `remotes::install_github()` requires authorized GitHub authentication configured by the user; no credentials should appear in shared installation instructions or files.

## Create a citable version after review

1. Confirm that `DESCRIPTION`, `VERSION`, `CITATION.cff`, `inst/CITATION` and `CHANGELOG.md` agree on the version and author order: Tianyang Jiang, Mengxin Yu, Ying-Qi Zhao, Dylan Small and Ruoqi Yu. Maintainer: Tianyang Jiang, tjiang16@illinois.edu.
2. Confirm the real repository URL and complete release metadata. Run the package checks, then create the corresponding Git tag and GitHub release when ready. Record the actual release date rather than an anticipated date.
3. For a DOI, connect the public repository to Zenodo before creating the GitHub release. Zenodo can archive releases and issue a versioned DOI. Verify the archived record, then update citation metadata with the assigned DOI. No DOI is required for ordinary GitHub installation.

GitHub documents [citation files](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-citation-files) and [archiving releases with Zenodo](https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content). A request to cite the software and paper is separate from the conditions of the MIT license.
