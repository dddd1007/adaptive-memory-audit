# Adaptive-memory audit

## Current study: v1.3.0 (2 December 2026) - JXE revision

The current December 2026 *Journal of Experimental Education* (JXE) methodological study is available in [studies/jxe_20261201](studies/jxe_20261201/README.md), building directly on the preserved September 2026 baseline benchmarks (`studies/closed_loop_audit/`) and the preserved historical `v1.0.0` workflow at the repository root.

Accompanying manuscript: *When Is Adaptive Selection Ignorable? Auditing Measurement, Regression, and Causal Claims From Closed-Loop Learning Logs*. No journal publication DOI or new Zenodo DOI is claimed for this commit. Manuscript files, supplemental PDFs/DOCX files, editorial correspondence, raw client exports, original identifiers, exact timestamps, learning-item text, and private linkage keys remain excluded from this repository.

Key additions in `studies/jxe_20261201/`:

- **Confirmatory simulation extensions (`sim_extensions/`, Julia 1.13.1 + Base R 4.6.2):** 47,200 replication rows across Extensions A (joint nuisance estimation and update-rule misspecification, 400 paired replications), B (matched-rate `.810` informative observation with accumulated physical delay across skips, 400 paired replications + 96/96 32-node quadrature audits), and C (eight-opportunity logistic non-collapsibility, symmetric analyst history reconstruction, and stabilized IPW across 8 cells x 400 replications). Pre-run SHA-256 hashes (10/10) are frozen in `PRE_RUN_HASHES.sha256`; independent Base R refits and summary reconstructions pass 100/100 (Ext. A), 32/32 (Ext. B), 120/120 core metrics (Ext. C; 119/120 composite at `1e-6` CI endpoint tolerance due to 1 low-`df` IPW fit at `df = 1.486`, with full 24,000-row Base R `qt()` audit in `validation/qt_low_df_audit.json` confirming 0/24,000 coverage discrepancies), and 1,060/1,060 summary checks.
- **Repaired descriptive 12-learner Anki audit (`empirical_fix/`, Base R 4.6.2):** Eliminates legacy logistic-intercept ridge shrinkage and simultaneous sample/scale/penalty variation on the minimized de-identified transition table (`studies/closed_loop_audit/empirical_workflow/data/analysis_transitions_deidentified.csv`), verified across 18/18 independent Base R checks. Strictly descriptive; confidence intervals and `p`-values are intentionally omitted.
- **Dual-encoded figures (`figures/` and `scripts/build_figures.py`):** Four publication figures in SVG and 450-dpi PNG with verified 8-bit grayscale print previews, reproducible directly from repository outputs.

### Current authors and citation (v1.3.0)

**Muxue Zhou, Zhen Xiao, and Xiaokai Xia** (corresponding author, ORCID: <https://orcid.org/0000-0002-5212-7180>), School of Educational Science, Hengyang Normal University. See [CONTRIBUTORS.md](CONTRIBUTORS.md) for the confirmed CRediT contributions and [RELEASE_NOTES.md](RELEASE_NOTES.md) for version boundaries. Historical metadata for `v1.0.0` and `v1.2.0` is preserved under `metadata/history/`.

```text
Zhou, M., Xiao, Z., & Xia, X. (2026). Adaptive-learning selection ignorability
audit: Julia, R, and Python reproducibility materials (Version 1.3.0)
[Computer software]. https://github.com/dddd1007/adaptive-memory-audit
```

## Previous release: v1.2.0 (14 September 2026)

**Archival status (14 September):** GitHub v1.2.0 is published and its asset checksum is verified. Zenodo DOI `10.5281/zenodo.22743916` is reserved, but upload to that draft is incomplete; the new Zenodo record is not yet published. Until it is published, obtain and cite the [versioned GitHub release](https://github.com/dddd1007/adaptive-memory-audit/releases/tag/v1.2.0).

The current closed-loop audit study is available in [studies/closed_loop_audit](studies/closed_loop_audit/README.md), with its own reproduction entry points, frozen informative-observation experiment and independent Julia/R checks. The repository-root workflow and the historical version 1.0.0 citation below describe the earlier release. They remain preserved for reproducibility. Version 1.2.0 identifies the current September study; its corresponding Zenodo DOI is https://doi.org/10.5281/zenodo.22743916. Manuscript and submission documents remain outside this repository.

The September 8 extension adds 2,200 baseline/reliability fits, complete numerical certification of the original regression and dynamic conditions, and conditional-mixture diagnostics. Results include a diminishing baseline bias and nonmonotone parameter-specific sensitivity; the smaller independent batch did not reproduce the original previous-failure contrast sign. Complete results and portable checks are linked in the study README.

## v1.2.0 authors and citation

**Muxue Zhou, Zhen Xiao, and Xiaokai Xia**, School of Educational Science,
Hengyang Normal University. Xiaokai Xia is the corresponding author.
See [CONTRIBUTORS.md](CONTRIBUTORS.md) for the confirmed contributions.

Accompanying manuscript: *Interpreting adaptive learning logs: An audit of
inferential targets and observation mechanisms*. No journal publication DOI is
claimed. Manuscript authorship is separate from the historical records below.

```text
Zhou, M., Xiao, Z., & Xia, X. (2026). Closed-loop adaptive-learning audit:
Julia and R reproducibility materials (Version 1.2.0) [Computer software].
https://doi.org/10.5281/zenodo.22743916
```

GitHub's citation panel now describes v1.2.0. Both `CITATION.cff` and
`.zenodo.json` have matching creators, title and version. See
[RELEASE_NOTES.md](RELEASE_NOTES.md) for the archived-version boundaries.
The numerical evidence remains frozen at computational commit
`52eddb7a7e72c665f0353e278bdb5e5cd96b651b`; the metadata update does not
represent a new simulation run.

## Earlier release

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21850352.svg)](https://doi.org/10.5281/zenodo.21850352)
[![GitHub release](https://img.shields.io/badge/release-v1.0.0-blue)](https://github.com/dddd1007/adaptive-memory-audit/releases/tag/v1.0.0)

Public R and Julia reproducibility materials for:

> **Auditing psychological inferences about memory from adaptive learning logs: Cognitive-model recovery, policy logging, and randomized validation**

Authors: Muxue Zhou and Xiaokai Xia, School of Educational Science,
Hengyang Normal University.

This repository supports reader inspection and computational reproduction of
the article's simulations, empirical models, sensitivity analyses, figures,
tables, and validation checks. The manuscript, supplementary document,
submission correspondence, reviewer response, and document templates are not
distributed here.

## Scope

The project evaluates when delay effects can be interpreted in adaptive,
closed-loop learning systems. Julia implements the known-truth simulations and
model-recovery experiments. R analyzes the de-identified empirical transition
table, summarizes simulations, builds figures and tables, and runs the
machine-readable validation suite.

Included materials:

- R and Julia analysis source code;
- one minimized de-identified empirical analysis table;
- formal simulation and empirical result files;
- generated figures and tables;
- validation records and runtime information.

Excluded materials:

- the article and all submission documents;
- raw Anki exports and event-level logs;
- names, emails, telephone numbers, device identifiers, free text, source
  filenames, original event identifiers, and linkage keys;
- absolute dates, absolute timestamps, and exact within-day clock times;
- n-back, Stroop, FSRS-state, and participant-summary data that are outside the
  article's analyses.

## Data privacy boundary

The public empirical workflow begins at
[`data/analysis_transitions_deidentified.csv`](data/analysis_transitions_deidentified.csv).
It contains 2,045 cross-day transitions, 10 released fields, 12 pseudonymous
participant codes, and 100 pseudonymous card codes. The codes were created
during private de-identification; their crosswalk is absent from the repository
and release package. No card content is included.

The private event-to-transition preparation was audited before release, but raw
and event-level records are withheld to reduce longitudinal re-identification
risk. Consequently, readers can reproduce the statistical analyses that begin
with the released transition table, while the private de-identification and
event reconstruction step is outside the public computational boundary. See
[`data/DATA_DICTIONARY.md`](data/DATA_DICTIONARY.md) and
[`data/PUBLIC_DATA_AUDIT.md`](data/PUBLIC_DATA_AUDIT.md).

## Requirements

The formal results were produced with:

- Julia 1.11.7; `Project.toml` supports Julia 1.10 or later and uses no external
  Julia packages;
- R 4.5.3;
- R package `lme4` 2.0.6 for two crossed participant/card random-intercept
  logistic models; base and recommended R packages are used elsewhere.

The tested dependency versions are also recorded in
[`R_DEPENDENCIES.csv`](R_DEPENDENCIES.csv).

Run commands from the repository root. `Rscript` is required for every mode;
`julia` is additionally required for full and smoke modes.

## Quick start

### Reference reproduction

```sh
Rscript run_all.R --mode=reference
```

This mode starts from the included formal replication-level outputs. It
regenerates summaries, five main and three supplementary figures, seven main and
eight supplementary tables, runtime manifests, and the 38-check validation
report. It does not rerun the longest Monte Carlo studies, empirical bootstrap,
or mixed-effects models.

### Full native rerun

```sh
Rscript run_all.R --mode=full
```

This mode reruns all Julia simulations and both R empirical analyses before
rebuilding and validating the generated assets. The empirical sensitivity grid
contains:

```text
4 planned-interval thresholds x 2 outcome definitions x 3 penalties
= 24 cells x 1,200 participant-cluster bootstraps
= 28,800 estimates
```

The full run also fits 24 leave-one-participant-out specifications and two
crossed random-intercept benchmarks. Runtime depends on available CPU resources.

### Smoke test

```sh
Rscript run_all.R --mode=smoke
```

Smoke mode runs one replication per Julia design cell and writes only to
`validation/smoke_outputs/`. It checks execution and output schemas without
overwriting the formal results.

## Repository map

| Path | Contents |
|---|---|
| `src/julia/` | Closed-loop, cognitive-state, calibration, WCLS, and context-proxy simulations |
| `src/R/` | Empirical analyses, summaries, builders, public-data checks, and global validation |
| `data/` | Minimized de-identified transition data, dictionary, and release audit |
| `outputs/` | Formal simulation and empirical outputs plus run manifests |
| `figures/` | Generated PNG and SVG figures |
| `tables/` | Full-precision CSV and display-rounded Markdown tables |
| `validation/` | Public-data, model-extension, empirical, runtime, and 38-check records |
| `run_all.R` | Main reproduction entry point |
| `Project.toml` | Julia project metadata and compatibility declaration |

## Validation

The project-level gate is implemented in
[`src/R/validate_outputs.R`](src/R/validate_outputs.R). The released reference
results pass all 38 checks. The checks cover formal row counts, known-truth
conclusions, WCLS/LPM numerical equivalence, context-proxy behavior,
observation-model boundaries, calibration robustness, the minimized empirical
schema, sensitivity results, generated asset inventories, and the R/Julia-only
source boundary.

Scientific reproduction is assessed against the declared designs, row counts,
estimands, direction, bias, coverage, recovery criteria, and validation checks.
Floating-point and platform differences can prevent byte-identical Monte Carlo
files across systems.

## Historical v1.0.0 citation

| Item | Link |
|---|---|
| Repository | <https://github.com/dddd1007/adaptive-memory-audit> |
| GitHub release | <https://github.com/dddd1007/adaptive-memory-audit/releases/tag/v1.0.0> |
| Version DOI (v1.0.0) | <https://doi.org/10.5281/zenodo.21850352> |
| Concept DOI (all versions) | <https://doi.org/10.5281/zenodo.21850351> |
| Zenodo record | <https://zenodo.org/records/21850352> |

The original citation metadata is preserved in
[`metadata/history/v1.0.0/CITATION.cff`](metadata/history/v1.0.0/CITATION.cff).
Use this historical citation only for the corresponding earlier materials.

Suggested historical software citation:

```text
Zhou, M., & Xia, X. (2026). Adaptive-memory audit: R and Julia reproducibility
materials (Version 1.0.0) [Computer software].
https://doi.org/10.5281/zenodo.21850352
```

Prefer the **version DOI** (`10.5281/zenodo.21850352`) when citing this exact
release. Use the **concept DOI** (`10.5281/zenodo.21850351`) only when you want
to cite the software as a whole across versions. The current September study uses the v1.2.0 citation above.

## Licenses

| Material | License |
|---|---|
| `run_all.R`, `Project.toml`, and `src/` | MIT License |
| `data/analysis_transitions_deidentified.csv` | Creative Commons Attribution 4.0 International |
| `outputs/`, `figures/`, `tables/`, validation records, and Markdown documentation | Creative Commons Attribution 4.0 International |

See [`LICENSE`](LICENSE), [`DATA_LICENSE.md`](DATA_LICENSE.md), and
[`LICENSES/CC-BY-4.0.txt`](LICENSES/CC-BY-4.0.txt). The software and materials
are provided without warranty. Users remain responsible for ethical and lawful
handling of human-participant-derived data.

## Learning-reconstruction extension

The independent [learning-reconstruction study](studies/closed_loop_audit/studies/learning_reconstruction/README.md) adds 3,200 frozen-design simulations of update-family identification, state reconstruction and forward prediction under random/adaptive selection. Its [validation record](studies/closed_loop_audit/studies/learning_reconstruction/VALIDATION.md) and complete replication outputs accompany independent Julia/R checks. Correct family selection can coexist with substantial update-parameter error under response-model misspecification. These conditional simulation findings do not identify causal effects or validate psychological parameters in the empirical case. Prior modules and release tags are preserved.
