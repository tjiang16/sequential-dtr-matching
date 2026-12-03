# Repository scope

This repository distributes reusable R functions for sequential matching, common stratification, reference-weighted Hájek and augmented estimation, analytic variance estimation, and balance diagnostics. It is a source library: load the functions with `load.R`; it is not an installed R package or a complete archive of the paper's simulations.

## Included

- `R/`: design algorithms, estimators, diagnostics, and the current external-training outcome-model interface.
- `examples/`: synthetic examples and explicit optional solver demonstrations.
- `tests/`: synthetic and controlled-solver checks that do not require private study inputs.
- `simulation/`: optional design presets and feature adapters. Loading these definitions does not run a simulation or reproduce the full paper.
- `docs/`: interface, methodological, and source-scope documentation.

The current outcome-model interface fits unpenalized OLS on a separate unmatched training pool, predicts the matched evaluation pool, and refits the working models in a two-pool bootstrap. Its fitting interface supports two active binary decisions. General sequential design and supplied-prediction inference have their own documented stage support.

## Separate research materials

The public function repository does not contain individual-level application data, saved study datasets or bootstrap draws, cluster jobs and recovery histories, machine-specific configuration, software credentials, or manuscript typesetting assets. The paper's complete reproducibility archive and its frozen study-specific execution code are separate materials.

The public bootstrap implements the same sampling and fitting procedure as the current two-stage simulation analysis, but uses its own random plan. It is not the entry point for reproducing the exact saved bootstrap stream or the published table row by row. Synthetic examples and tests establish implementation checks; they are not reruns of the full study.

Historical within-sample cross-fitting helpers remain for compatibility and shared internal utilities. They require an explicit choice in the saved-design analysis interface and are not the current external-training workflow. The discontinued smoother adapter and its examples are not distributed here.

## External software

R supplies the standard statistical and utility functions. Sparse optimization models use the separately installed `Matrix` package. Actual matching and stratification solves use the separately installed Gurobi R API and solver, with the user's own valid solver setup. No third-party package source, solver binary, solver license file, or credential is bundled.

Base-R estimation examples and controlled-solver tests can run without Gurobi. See the main README for installation and test commands, and [Source scope](SOURCE_SCOPE.md) for the relationship between the public modules and the research implementation.
