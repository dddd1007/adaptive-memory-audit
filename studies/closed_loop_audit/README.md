# Closed-loop audit computational study

This directory contains the computational study accompanying the September 2026 revision on target-specific ignorability in adaptive learning logs. It is separate from the earlier repository-root study. The current repository release is v1.2.0; see the root CITATION.cff and RELEASE_NOTES.md. No unverified Zenodo DOI is used for this version.

Current authors: Muxue Zhou, Zhen Xiao, and Xiaokai Xia (corresponding author), School of Educational Science, Hengyang Normal University. Zhen Xiao assisted Muxue Zhou with data collection and programming. See ../../CONTRIBUTORS.md for the full attribution. Numerical materials remain unchanged from computational commit 52eddb7a7e72c665f0353e278bdb5e5cd96b651b.

Julia implements simulation and estimation. R independently checks likelihood fits and summaries and refits the regression benchmarks. The primary numerical findings include conditional-coefficient recovery across spaced retrieval and tutoring, randomized proximal assignment effects, and a matched-rate informative-observation experiment with uncertain initial state. The 12-learner empirical case is descriptive.

## Evidence and version boundaries

- `outputs_julia/` preserves original outputs. `studies/legacy_certification/` now contains a complete rerun with unchanged DGPs, seeds and replication counts: all 39,000 regression/OLS fits passed; 1,592 of 1,600 initial dynamic fits passed the documented criteria. All invalid attempts remain in the denominators. Full original coefficient/SE/df agreement and independent summaries passed 113 checks.
- `studies/informative_observation/outputs/confirmatory/` contains the final 3 × 1,000-replication response-only likelihood study. All 3,000 original seeds were uniformly refitted with clipping-aware piecewise Gauss-Legendre integration. Valid fits number 994, 990 and 987; all other fits retain boundary status and count as noncoverage in unconditional summaries.
- Earlier GH21 results and numerical diagnostics remain explicitly named for provenance. They do not supply the final reported coefficients or intervals.
- Known-observation-mechanism joint fits are fixed-sample numerical references, not another complete 3,000-replication performance study or a proof that unknown observation mechanisms are identified.
- `validation/submission_checks/` adds portable read-only audits of stored fits, coverage denominators and a deterministic logistic non-collapsibility identity. The numerical algorithms and frozen design are unchanged.
- `validation/CR2_COORDINATE_AUDIT.md` describes the Pearson linearization used for independent CR2 agreement. Default GLM adjustment coordinates need not give identical standard errors.

The `planned_not_implemented` string in the original `design.toml` is retained as part of the hashed design specification. Actual completion and numerical refinement are documented by the frozen run manifest, `execution.toml`, replication files, and `validation/DESIGN_AND_RUN_NOTES.md`. Historical validation reports describe their original runs; they are not current blanket certification.

## September 8 baseline and sensitivity extension

`studies/observation_audit/` contains 2,200 completed fits: baseline sample sizes
600/2,400/6,000 and reliability .90/.70/.50 crossed with observation strength
0/1/2 (200 fixed replications per unique cell). Of these, 2,171 fits met all
criteria and 29 reached the declared boundary. The baseline previous-failure
bias diminished toward zero with sample size. Lower reliability did not
monotonically amplify that coefficient's observation contrast; delay and state
were more sensitive in the .50/lambda-2 condition. The new .90/lambda-2 contrast
was +.0030 (MCSE .0136), while the original 1,000-pair study reported -.0199
(.0060). The smaller independent batch did not reproduce the sign; batches were
not pooled. See complete estimates, paired differences, interactions and all
validity denominators in `outputs/formal/`.

A documented objective-roundoff safeguard was frozen before uniformly rerunning
all extension fits. It does not relax final gradient, boundary or information
criteria. The vendor source and original study remain unchanged.
`studies/marginalization_check/` gives two distinct adjustment-set diagnostics
using 200 original datasets. Gaussian residual approximations yield mean local
slope factors .997 and .996; these are not exact collapsibility results.

The additional portable checker runs in an isolated copy:

```bash
bash tools/run_audit_revision_check.sh /path/to/new-audit-check-directory
```

It verifies all extension result identities and source hashes, 42 invariants,
complete R summary/paired/interaction checks, 22 independent fixed likelihoods,
the full original-output comparison, four independent dynamic refits and two
marginalization checks. Full Monte Carlo rerun commands, independent optimization
checks, 22 quadrature comparisons and 99 profile points are documented within
the three study folders. Postprocessing manifests supplement the immutable
pre-run freezes.

## Requirements

Use Julia 1.12.7 for exact frozen Xoshiro stream reproduction. The Julia study uses standard libraries only. Independent validation was run with native R 4.6.1 and clubSandwich 0.7.0; package versions are listed in `R_DEPENDENCIES_CURRENT.csv`. Base R suffices for the new likelihood and summary checks. Install platform-native tools and keep libraries/caches outside this repository. No GPU is needed.

## Validate without changing distributed results

From this directory, run:

```bash
bash tools/run_public_check.sh /path/to/new-check-directory
```

The destination must not exist. This command copies the study before running checks. It verifies frozen source and configuration hashes, all 3,000 stored fit identities and diagnostic flags, likelihood and integration tests, the coverage denominator identity, 51 independent Pearson-coordinate CR2 refits, and the minimized public-data checks. It does not claim to rerun the full Monte Carlo study. `JULIA_BIN` and `RSCRIPT_BIN` may specify executable paths; otherwise the tools on PATH are used. Julia version must be 1.12.7.

To repeat all informative-observation Monte Carlo fits in a separate directory using the original design and seeds:

```bash
bash tools/reproduce_new.sh fresh /path/to/new-simulation-directory
```

That separate entry point also reruns independent R fixed-data likelihood checks and the quadrature audit. Its `check` mode verifies and retains matching formal checkpoints rather than refitting them. Do not recalibrate the frozen intercepts to seek a preferred result. Failures are retained.

The earlier full-study entry point is `run_all.sh`. Use it only in a separate copy because it regenerates old outputs and retains historical numerical conventions. It is not necessary for the current read-only checks. The empirical ridge implementation is in `empirical_workflow/src/R/`; earlier mixed-effects artifacts remain historical and do not support causal inference for the 12-learner case.

## Public data and licenses

The only participant-level analysis input is the already minimized 2,045-row table in `empirical_workflow/data/analysis_transitions_deidentified.csv`. No raw exports, original identifiers, linkage keys, exact timestamps, learning-item content or manuscript/submission files are included. Synthetic latent-state validation datasets are simulated, not participant disclosures. Existing license and attribution files are preserved; see the repository-root licenses and the empirical workflow licenses.

`SOURCE_SYNC_MANIFEST.csv` records byte-level correspondence with the local research working tree. The repository-root SHA256 manifest covers distributed files. Local manuscript editing, typesetting, correspondence and document-generation scripts remain outside the public research package.

## Final manuscript reporting checks (8 September 2026)

The final reporting revision adds an explicit observation gate to the conceptual decision diagram and an independent R check of empirical thresholds and simulation sample sizes. It does not change or rerun the frozen Monte Carlo results. `run_public_check.sh` now includes the eight reporting checks. Observational regression conditions use 30 learners; the 12-learner interval calibration pertains to the randomized additive study. The empirical next-study-day outcome refers to the next observed study day, not necessarily the next calendar day.

Run the read-only checks with `Rscript --vanilla validation/check_review_claims.R . NEW_CHECKS.csv`. Regenerate the conceptual figure with `python3 tools/build_decision_audit.py --output-dir NEW_FIGURES`; this requires Node.js and the `sharp` package. `NODE_BIN` and `SHARP_MODULE` optionally specify their locations. The figure is a schematic, not an estimated causal graph.
