# Release notes

## v1.3.0 (2 December 2026) - JXE revision: Extensions A-C, empirical audit repair, and dual-encoded figures

Release date: 2 December 2026.

This update adds `studies/jxe_20261201/` accompanying the *Journal of Experimental Education* (JXE) methodological manuscript *When Is Adaptive Selection Ignorable? Auditing Measurement, Regression, and Causal Claims From Closed-Loop Learning Logs*. All prior `v1.0.0` root files and `v1.2.0` `studies/closed_loop_audit/` files remain preserved unchanged; historical `v1.2.0` citation metadata is archived under `metadata/history/v1.2.0/`.

Highlights:

- **Simulation Extensions A, B, and C (`studies/jxe_20261201/sim_extensions/`):** Executed in Julia 1.13.1 under a 10-file pre-run SHA-256 freeze (`PRE_RUN_HASHES.sha256`, internal provenance control only, not public preregistration) and independently verified in Base R 4.6.2 (100/100 Ext. A refits, 32/32 Ext. B refits, 96/96 Ext. B quadrature audits, 120/120 Ext. C core checks, 1,060/1,060 summary reconstructions, plus full 24,000-row Base R `qt()` low-`df` audit in `qt_low_df_audit.json` showing 0/24,000 coverage disagreements).
- **Empirical workflow repair (`studies/jxe_20261201/empirical_fix/`):** Unpenalized-intercept ridge logistic audit holding sample, action scaling unit, and regularization constant across progressive specifications on the minimized 12-learner de-identified dataset, verified across 18/18 independent Base R checks. Strictly descriptive.
- **Dual-encoded figures (`studies/jxe_20261201/figures/` and `scripts/build_figures.py`):** Four color and 8-bit grayscale-verified figures reproducible directly inside this repository.

No new Zenodo DOI is claimed for v1.3.0 at this commit. Manuscripts, PDFs, DOCX files, editorial correspondence, raw client exports, and private linkage keys remain excluded.

## v1.2.0 — September 2026 closed-loop audit study

Release date: 14 September 2026.

This release packages the current `studies/closed_loop_audit` study and updates
its three-author attribution and citation metadata. It includes the 3,000-fit
isolated observation study and the 2,200-fit baseline/reliability extension,
complete stored diagnostic outputs and independent Julia/R checks. The smaller
independent batch did not reproduce the original previous-failure contrast
sign; batches were not pooled. The 12-learner empirical case is descriptive.

Relative to computational commit
`52eddb7a7e72c665f0353e278bdb5e5cd96b651b`, only citation/attribution/release
documentation and the repository-level checksum inventory changed. Simulation
sources, fixed configurations, seeds, convergence criteria and numerical outputs
did not change. Current environment: Julia 1.12.7, R 4.6.1. Earlier root-level
requirements and Project.toml describe the preserved v1.0.0 workflow.

The corresponding Zenodo version DOI is https://doi.org/10.5281/zenodo.22743916.
Earlier version DOIs do not identify this complete September study. This public
release is not an anonymized reviewer archive and is not a PsychArchives
deposit. Manuscripts, submission documents and private/raw data are excluded.

## Earlier Zenodo v1.1.0 candidate

DOI: https://doi.org/10.5281/zenodo.22107225

On 14 September 2026 the published archive
`Adaptive_Memory_Audit_v1.1.0_Candidate_20260824.tar.gz` was downloaded and
its MD5 matched the landing page: `6d6e7b42ee0e52e1f1cd615ae5a13402`.
Its internal CITATION.cff, .zenodo.json and release notes specify v1.1.0
(24 August 2026). It contains an earlier adaptive-tutor extension and is not
identical to this September release. The initially empty registry version field was corrected to 1.1.0 on
14 September 2026, and the unsupported relationship claiming identity with
GitHub v1.0.0 was removed. The original files and historical creators were preserved. No GitHub v1.1.0
release was present at verification, so no such tag is claimed here.

## Historical v1.0.0

DOI: https://doi.org/10.5281/zenodo.21850352

The original GitHub release/tag and original citation metadata are preserved.
The latter is also copied byte-for-byte under `metadata/history/v1.0.0/`.
