# JXE 2026 Revision Study: Selection Ignorability, Multi-Period Adjustment, and Descriptive Empirical Audit

This directory contains the public computational reproducibility materials accompanying the December 2026 *Journal of Experimental Education* (JXE) methodological manuscript:

> **When Is Adaptive Selection Ignorable? Auditing Measurement, Regression, and Causal Claims From Closed-Loop Learning Logs**

Authors: **Muxue Zhou, Zhen Xiao, and Xiaokai Xia** (corresponding author, ORCID: https://orcid.org/0000-0002-5212-7180), School of Educational Science, Hengyang Normal University.

Manuscript files, submission documents, correspondence, raw Anki exports, original identifiers, exact timestamps, learning-item text, and private linkage keys are excluded from this repository. Prior baseline simulations (`studies/closed_loop_audit/`) and the historical `v1.0.0` workflow at repository root are preserved untouched.

## Contents

| Path | Contents |
|---|---|
| `sim_extensions/config/` | Frozen `design.toml`, calibrated `calibrated_ext_b.toml`, and pre-run SHA-256 manifest `PRE_RUN_HASHES.sha256` (10 frozen inputs; manifest digest `191a4ef0fc1ee3754749724fb6af0710c599c38c1776325f24e145ca264b3155`) |
| `sim_extensions/src/` | Authoritative Julia source (`CommonUtils.jl`, `ExtensionA.jl`, `ExtensionB.jl`, `ExtensionC.jl`, `run_smoke_and_calibrate.jl`, `run_confirmatory.jl`) |
| `sim_extensions/outputs/` | Confirmatory run manifest, 60,000-sequence Extension A calibrated reference, summary/contrast/quadrature-audit CSVs, full replication outputs (20,000 Extension A rows, 3,200 Extension B rows, 24,000 Extension C rows), and 33 frozen fixed-dataset validation CSVs |
| `sim_extensions/validation/` | Independent Base R validator (`validate_independent.R`), refit and summary check CSVs, `validation_summary.csv`, and full 24,000-row low-$df$ Student-$t$ quantile audit (`qt_low_df_audit.json`) |
| `sim_extensions/SIM_EXTENSIONS_REPORT.md` | Complete technical report of Extensions A, B, and C with independent Base R verification |
| `empirical_fix/` | Fixed-sample, fixed-scale, unpenalized-intercept Base R descriptive audit (`analyse_empirical_jxe.R`), independent 18-check validator (`validate_empirical_jxe.R`), progressive specification tables, 64-cell sensitivity grid, leave-one-participant-out leverage diagnostics, and validation JSON |
| `figures/` | Dual-encoded online color (SVG, 450-dpi PNG) and verified 8-bit grayscale print preview PNGs for Figures 1 to 4 |
| `scripts/build_figures.py` | Portable Python script regenerating Figures 1 to 4 directly from repository outputs |

## Summary of Extensions and Independent Verification

Authoritative simulations and estimators ran in **Julia 1.13.1** (standard libraries only; wall time 2,275.56 s) with independent verification and all empirical analyses executed in **Base R 4.6.2** (zero external R packages required).

1. **Extension A (Joint nuisance estimation & update-rule misspecification, 400 paired replications):**
   - Correctly specified joint-intercept dynamic likelihoods maintained high validity (397/400 at `a = 0.00`; 399/400 at `a = 0.70`) and negligible paired policy shift on delay (`+0.0007`, MCSE `0.0020`).
   - Imposing symmetric state updates (`+0.55 / -0.55`) on asymmetric dynamics (`+0.45 / -0.65`) produced a clear policy-dependent shift on the delay slope (`-0.0089`, MCSE `0.0021`; `-0.0178` in the 60,000-sequence calibrated reference), while Wald intervals tracked the policy-specific calibrated intercept (`.943`) rather than structural truth (`.890`).
   - Independent Base R fixed-dataset refits passed **100/100** checks (max objective difference `7.73e-12`).
2. **Extension B (Informative observation with accumulated physical delay across skips, 400 paired replications):**
   - Matched `.810` observation rate (`alpha = 1.450010` at `lambda = 0`, `alpha = 0.980099` at `lambda = 2`, verified on 100,000 holdout sequences).
   - Valid fits: 400/400 (`lambda = 0`) and 398/400 (`lambda = 2`, 2 boundary cases). The largest paired shift landed on per-opportunity retention (`+0.0131`, MCSE `0.0038`), contrasting with the earlier decay-only benchmark S9 (`studies/closed_loop_audit/studies/informative_observation/`) where the largest paired shift involved previous failure (`-0.0199`, MCSE `0.0060`).
   - Independent Base R fixed-dataset refits passed **32/32** checks (max delay-accumulation error `9.77e-15`), alongside **96/96** 32-node / half-step quadrature audits.
3. **Extension C (Eight-opportunity non-collapsibility, symmetric analyst reconstruction, and stabilized IPW, 400 replications x 8 cells = 24,000 rows):**
   - 400/400 valid across all 60 estimator-cell combinations.
   - Symmetric analyst history reconstruction collapsed in coverage under moderate prevalence and `.60` baseline reliability (`.260` in spaced retrieval, `.008` in adaptive tutoring), whereas standalone logged-plan adjustment held `.935` to `.963` coverage across all 8 cells and tracked the Zeger-Liang-Albert (ZLA) approximation under nontrivial prevalence and residual variance.
   - Stabilized single-period IPW truncated to `[0.02, 50]` targeted a marginalized prior-response-adjusted truncated-weight projection and lost 73.5% to 91.2% of post-truncation Kish effective sample size (`mean df` 4.03 to 4.53 in tutoring).
   - Independent Base R refits passed **120/120** core coefficient/SE/df/ESS/recursion checks and **1,060/1,060** summary reconstructions across Extensions A, B, and C (max diff `4.22e-15`). On the composite `1e-6` CI-endpoint check, **119/120** passed; 1 low-`df` IPW fit (`df = 1.486`) differed by `7.95e-6` because Julia's 64-node cosine integral loses endpoint accuracy when `1 < df < 2`. Full Base R `stats::qt(0.975, df)` recomputation across all 24,000 rows (`validation/qt_low_df_audit.json`) confirmed max diff `5.48e-8` for all 23,445 rows with `df >= 2` and **0/24,000** coverage disagreements on either full-state truth or ZLA benchmarks.
4. **Descriptive 12-learner Anki empirical audit (`empirical_fix/`):**
   - Reads the minimized de-identified dataset at `studies/closed_loop_audit/empirical_workflow/data/analysis_transitions_deidentified.csv` (2,045 transitions, 12 pseudonymous learners, 100 pseudonymous cards).
   - Fixes legacy logistic intercept ridge shrinkage and simultaneous sample/scale/penalty variation; verified across **18/18** independent Base R checks (max gradient `<= 6.22e-13`, mean-calibration score identity `<= 6.18e-13`). Strictly descriptive; confidence intervals and `p`-values are intentionally omitted.

## Quick Verification Commands

Run from this directory (`studies/jxe_20261201/`):

```sh
# 1. Verify all 10 pre-run frozen simulation hashes
sha256sum -c sim_extensions/config/PRE_RUN_HASHES.sha256

# 2. Reproduce and independently validate the 12-learner descriptive empirical audit (Base R)
Rscript empirical_fix/analyse_empirical_jxe.R
Rscript empirical_fix/validate_empirical_jxe.R

# 3. Regenerate Figures 1 to 4 (requires Python 3 with matplotlib, numpy, pandas, pillow)
python scripts/build_figures.py

# 4. Optional: Rerun the full confirmatory Julia simulations (~38 minutes on 4 workers)
julia --startup-file=no --threads=1 sim_extensions/src/run_confirmatory.jl 4
```

## Licenses and Data Boundary

Software under `sim_extensions/src/`, `sim_extensions/validation/`, `empirical_fix/*.R`, and `scripts/` is licensed under the MIT License (`../../LICENSE`). Outputs, figures, validation records, and Markdown documentation are licensed under CC BY 4.0 (`../../DATA_LICENSE.md`). Internal SHA-256 pre-run hash freezing provides computational provenance only and does not constitute public preregistration.
