# Observation audit extension (2026-09-08)

The original response equations, transition, clipping, likelihood and numerical
validity criteria are preserved in vendor/. New conditions and seeds are declared
in config/design.toml. Baseline: n = 600, 2400, 6000, 200 replications each. Factorial:
reliability .90/.70/.50 by lambda 0/1/2, n = 600, 200 replications each. The shared
baseline is counted once: 11 unique cells and 2,200 attempted fits. All planned fits are complete. The .90 configuration is preserved bit for bit.

All cells target overall observation rate .81 with 100,000-sequence calibration and
independent holdout samples. Calibration, formal and smoke seeds are disjoint.
Lambda contrasts are paired within reliability using common random arrays. Across
reliability, compare these within-system contrasts; this is not an isolated effect
of residual variance because reliability also changes beliefs and action histories.
N comparisons are not assumed to have nested datasets. Failed fits are retained.
Bias and ordinary coverage condition on valid fits; all-attempt coverage is also
reported. Paired comparisons report the number of jointly valid pairs.

Source and configuration hashes are frozen before formal runs, after tests and
smoke checks. Each result has a checksum. Resume verifies both hashes. Numerical
validity rules and the three optimizer starts are inherited unchanged. Piecewise
Gauss-Legendre integration retains clipping. Replications 1 and 100 in every cell
receive 16 vs 32 node refits. Base R independently refits replication 1 in every
cell, evaluates likelihoods and truth scores, and checks all summary/paired rows.

Truth scores are log-likelihood gradients per sequence; retention's score is on
its unconstrained logit scale. Actual clipping counts the seven updates used by
subsequent responses. Fitted clipping is a posterior probability under the fitted
response-only model, not an observed rate. Information diagnostics and profiles
complement coefficient correlations; correlations alone do not establish weak
identification. Profiles use fixed replication IDs and coefficient grid in design.

Use the handoff native ARM wrapper. Run four shards: src/run.jl formal SHARD 4;
then src/summarize.jl formal, src/independent_R.R STUDY formal,
src/validate_summary.R STUDY/outputs/formal, analysis/validate_complete.R STUDY/outputs/formal, and analysis/profile_stable.jl.
The frozen src/profile.jl is retained as provenance; the analysis entry point applies
the same objective-roundoff safeguard used by the final fits.
Julia is authoritative; R is independent validation. No public preregistration is
claimed. The calibration log records full precision; prose should use .81 and 1.45.


## Completed results and numerical amendment

All 2,200 fits completed: 2,171 satisfied every validity criterion and 29 reached
the prespecified boundary. All-attempt and valid-fit denominators are retained.
Baseline previous-failure bias (MCSE) was -.0354 (.0127), -.00564 (.00647), and
-.00021 (.00456) at n = 600, 2,400 and 6,000. Profiles and score diagnostics support
a finite-sample contribution, without establishing an exact 1/n law. Lower
reliability did not monotonically amplify the previous-failure contrast. The new
.90/lambda-2 paired contrast was +.0030 (.0136), whereas the original 1,000-pair
study reported -.0199 (.0060); the smaller independent batch did not reproduce the
sign, and batches were not pooled. At .50/lambda 2, delay and state contrasts were
-.0338 (.0037) and +.0363 (.0095). These are system-specific sensitivity results.

Before final execution, a large-n diagnostic revealed objective roundoff near the
optimum: a Newton step reduced the gradient to numerical zero while the summed
objective increased by about ten floating-point units. StableOptimizer.jl permits
an objective increase of at most 64 eps(abs(F)) only if the maximum gradient drops
by more than half. The 1e-5 final gradient tolerance, starts, boundaries, integration,
and information checks were unchanged. The amendment was frozen before uniformly
rerunning every formal seed; no results from the interrupted run enter summaries.

Validation passed: 42 invariants; serial/sharded identities; 44 independent R
parameter comparisons across 11 refits; 22 quadrature and Hessian-step checks;
all summary, paired and interaction checks; and 99 valid profile points. Actual
clipping occurred once in 19,320,000 state updates. Fitted clipping probabilities
are response-only posterior quantities, distinct from actual clipping frequencies.
Analysis scripts have a separate postprocessing hash manifest. See the parent
portable checker for independent fixed-data and complete-summary checks.
