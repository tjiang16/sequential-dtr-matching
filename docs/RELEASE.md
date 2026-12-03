# First public release

The source and portable checks are prepared locally. No GitHub repository, public tag or DOI has been created by this preparation step.

## Before uploading

1. Use the repository name `sequential-dtr-matching`. This project's R source is licensed under the MIT License recorded in `LICENSE`. Gurobi remains separately installed and licensed by each user; no Gurobi license, binary or source is distributed here.
2. Review `CITATION.cff`. The software author list follows the requested manuscript order: Tianyang Jiang, Mengxin Yu, Ying-Qi Zhao, Dylan Small and Ruoqi Yu. The manuscript's title is recorded without inventing a publication year, journal, manuscript DOI or affiliation.
3. Run `Rscript --vanilla scripts/check.R`. This runs the portable tests without Gurobi. A user with a valid Gurobi setup can additionally run `Rscript --vanilla examples/two_stage_workflow.R --solve --bootstrap` on synthetic data.

Upload the contents of this directory, including `.github/` and `.gitignore`, to the chosen repository. Do not upload the full research workspace or the full paper reproduction archive as this function repository. Check the Actions run on GitHub after the first push; the workflow has been prepared, but a remote Actions run cannot be established by local tests.

## Create a citable version

1. Add the actual `repository-code` URL to `CITATION.cff` once the repository exists.
2. For a first stable release, choose a version such as `0.1.0`, update `VERSION`, `CITATION.cff` and `CHANGELOG.md`, and record the actual release date. The present `0.1.0-rc1` is a preparation version, not a public release claim.
3. Run `Rscript --vanilla scripts/check.R --release`, then create the corresponding Git tag and GitHub release. The release check also requires the completed license and citation fields.
4. For a DOI, connect the public repository to Zenodo before creating the GitHub release. Zenodo can archive releases and issue a versioned DOI. After verifying the archived record, add the DOI to the citation metadata and use the versioned software citation in the paper. A DOI is not required for the initial GitHub upload.

GitHub documents [citation files](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-citation-files), [code licenses](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/licensing-a-repository), and [archiving releases with Zenodo](https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content). A citation request and a software license serve different purposes; do not describe a request to cite the paper as an additional condition of the MIT license.
