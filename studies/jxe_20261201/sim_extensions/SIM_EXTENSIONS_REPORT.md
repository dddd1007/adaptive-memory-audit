# Confirmatory Simulation Extensions and Independent Numerical Audit

## 1. Provenance and Frozen Execution Summary

The confirmatory JXE simulation bundle `jxe_20261201_sim_extensions` completed on 2026-12-02 in Julia 1.13.1, Windows x64. The recorded wall time was **2,275.56 s**, with one BLAS thread and four Extension B workers. The independent validation environment and the local interval audit used R 4.6.2 on Windows x64. [`outputs/confirmatory_manifest.toml`](outputs/confirmatory_manifest.toml), [`logs/confirmatory.log`](logs/confirmatory.log), [`logs/julia_versioninfo.txt`](logs/julia_versioninfo.txt), [`logs/r_sessionInfo.txt`](logs/r_sessionInfo.txt).

| Extension | Design | Replication output rows | Wall time (s) |
| --- | --- | ---: | ---: |
| A | 400 paired replications, two policies, five specifications | 20,000 | 1,248.15 |
| B | 400 paired replications, two observation mechanisms | 3,200 | 272.03 |
| C | 400 replications per cell, eight cells, seven or eight estimators | 24,000 | 755.04 |
| Full run |  |  | 2,275.56 |

The run verified **10/10** inputs against `PRE_RUN_HASHES.sha256` before execution. Recomputed SHA-256 digests matched all 10 entries before and after this audit. The hash list itself matched the run manifest, `191a4ef0fc1ee3754749724fb6af0710c599c38c1776325f24e145ca264b3155`. The list covers two TOMLs, the A reference CSV, six Julia source files, and the independent R validator. A before-and-after digest over all 858 files under `outputs/` also matched (`6b46ae25539194cd7c4a711f9933823377cdb2c1be7fcaf76623e29e8048082e`, SHA-256 of the UTF-8 list of `hash relative-path` lines sorted by path). [`config/PRE_RUN_HASHES.sha256`](config/PRE_RUN_HASHES.sha256), [`outputs/confirmatory_manifest.toml`](outputs/confirmatory_manifest.toml).

The master seed is `202612010000`. Offsets below are added to that seed before adding a replication index or a calibration index. A and B use the same seed across policies or observation mechanisms within a pair. For each C architecture, the four cell additions are `10,000`, `20,000`, `30,000`, and `40,000`, in the order listed in Section 4. [`config/design.toml`](config/design.toml), [`src/run_confirmatory.jl`](src/run_confirmatory.jl), [`src/ExtensionA.jl`](src/ExtensionA.jl), [`src/ExtensionB.jl`](src/ExtensionB.jl).

| Namespace | Offset above master | Index or addition |
| --- | ---: | ---: |
| B calibration and holdout | 10,000,000 | `+1` training, `+2` holdout |
| A pseudo-true reference | 11,000,000 | `+1` clean, `+2` noisy |
| A confirmatory | 20,000,000 | `+r` clean, `+100,000+r` noisy |
| B confirmatory | 30,000,000 | `+r` |
| C spaced confirmatory | 40,000,000 | `+cell+r` |
| C tutor confirmatory | 50,000,000 | `+cell+r` |
| A, B, C smoke | 91,000,000 / 92,000,000 / 93,000,000 | Separate smoke namespaces |

MCSE denotes Monte Carlo standard error. Coverage on valid fits uses valid fits as the denominator. Unconditional coverage uses every scheduled replication and counts an invalid fit as a noncover. Coverage and truncation in the tables are proportions. Displayed decimals are rounded from the cited files.

## 2. Extension A. Belief Feedback and Dynamic Model Specification

Each replication has 30 learners, 20 items per learner and eight opportunities per sequence. Policy `a = 0.0` turns off belief feedback while retaining previous-response feedback in the plan. Policy `a = 0.70` adds belief feedback. The clean specifications share the same generated datasets within each policy. The omitted-noise specification uses its own paired noisy datasets. [`config/design.toml`](config/design.toml), [`src/ExtensionA.jl`](src/ExtensionA.jl), [`src/run_confirmatory.jl`](src/run_confirmatory.jl).

| Specification | DGP | Fitted model |
| --- | --- | --- |
| `fixed4_correct` | Clean asymmetric | Four response and retention parameters with the intercept and update increments fixed at their generating values. |
| `joint5_correct` | Clean asymmetric | Free intercept plus the four parameters above. Update increments remain fixed. |
| `joint6_correct` | Clean asymmetric | Free intercept and common multiplier of the asymmetric updates, plus the four parameters in the fixed model. |
| `joint5_misspec_asymmetry` | Clean asymmetric | Free intercept. The fit uses symmetric success/failure increments of +0.55 and -0.55 against the generating increments of +0.45 and -0.65. |
| `joint5_misspec_omitted_noise` | Stochastic process noise | Free intercept and correctly specified increments. The fit omits the generating process noise SD of 0.20. |

### 2.1. Fit counts, bias and coverage

The table reports counts once per specification and policy. Each row has 400 scheduled replications. [`outputs/ext_a_summary.csv`](outputs/ext_a_summary.csv).

| Specification | Valid at 0.00 | Failed at 0.00 | Valid at 0.70 | Failed at 0.70 | Paired valid |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fixed4_correct` | 399 | 1 | 399 | 1 | 398 |
| `joint5_correct` | 397 | 3 | 399 | 1 | 396 |
| `joint6_correct` | 395 | 5 | 388 | 12 | 384 |
| `joint5_misspec_asymmetry` | 395 | 5 | 395 | 5 | 392 |
| `joint5_misspec_omitted_noise` | 398 | 2 | 397 | 3 | 397 |

In the parameter tables, `Reference` is `pseudotrue` in the official summary. It is the fitted reference for the three specifications in Section 2.2 and the structural truth for `fixed4_correct` and `joint6_correct`. Biases use valid fits. `Coverage (ref., all)` is unconditional coverage of that reference. [`outputs/ext_a_summary.csv`](outputs/ext_a_summary.csv), [`src/ExtensionA.jl`](src/ExtensionA.jl).

#### `fixed4_correct`

| Parameter | a | Truth | Reference | Mean estimate | Bias vs truth | Bias vs ref. | Bias MCSE | Coverage (valid) | Coverage (all) | Coverage (ref., all) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Delay | 0.00 | 0.25000 | 0.25000 | 0.24775 | -0.00225 | -0.00225 | 0.00309 | 0.9749 | 0.9725 | 0.9725 |
| State | 0.00 | -0.55000 | -0.55000 | -0.55624 | -0.00624 | -0.00624 | 0.00451 | 0.9649 | 0.9625 | 0.9625 |
| Prior failure | 0.00 | 0.35000 | 0.35000 | 0.32191 | -0.02809 | -0.02809 | 0.00878 | 0.9474 | 0.9450 | 0.9450 |
| Retention | 0.00 | 0.75000 | 0.75000 | 0.74943 | -0.00057 | -0.00057 | 0.00383 | 0.9699 | 0.9675 | 0.9675 |
| Delay | 0.70 | 0.25000 | 0.25000 | 0.24845 | -0.00155 | -0.00155 | 0.00316 | 0.9724 | 0.9700 | 0.9700 |
| State | 0.70 | -0.55000 | -0.55000 | -0.55508 | -0.00508 | -0.00508 | 0.00591 | 0.9524 | 0.9500 | 0.9500 |
| Prior failure | 0.70 | 0.35000 | 0.35000 | 0.32497 | -0.02503 | -0.02503 | 0.00877 | 0.9624 | 0.9600 | 0.9600 |
| Retention | 0.70 | 0.75000 | 0.75000 | 0.74916 | -0.00084 | -0.00084 | 0.00397 | 0.9774 | 0.9750 | 0.9750 |

#### `joint5_correct`

| Parameter | a | Truth | Reference | Mean estimate | Bias vs truth | Bias vs ref. | Bias MCSE | Coverage (valid) | Coverage (all) | Coverage (ref., all) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Intercept | 0.00 | -2.40000 | -2.41598 | -2.40681 | -0.00681 | +0.00917 | 0.00543 | 0.9547 | 0.9475 | 0.9525 |
| Delay | 0.00 | 0.25000 | 0.26008 | 0.25291 | +0.00291 | -0.00717 | 0.00499 | 0.9471 | 0.9400 | 0.9450 |
| State | 0.00 | -0.55000 | -0.56389 | -0.55668 | -0.00668 | +0.00721 | 0.00459 | 0.9622 | 0.9550 | 0.9525 |
| Prior failure | 0.00 | 0.35000 | 0.35180 | 0.32712 | -0.02288 | -0.02468 | 0.01054 | 0.9471 | 0.9400 | 0.9400 |
| Retention | 0.00 | 0.75000 | 0.74627 | 0.74836 | -0.00164 | +0.00209 | 0.00388 | 0.9723 | 0.9650 | 0.9650 |
| Intercept | 0.70 | -2.40000 | -2.41189 | -2.40803 | -0.00803 | +0.00386 | 0.00527 | 0.9549 | 0.9525 | 0.9500 |
| Delay | 0.70 | 0.25000 | 0.25252 | 0.25376 | +0.00376 | +0.00124 | 0.00473 | 0.9524 | 0.9500 | 0.9525 |
| State | 0.70 | -0.55000 | -0.56437 | -0.55644 | -0.00644 | +0.00793 | 0.00594 | 0.9599 | 0.9575 | 0.9550 |
| Prior failure | 0.70 | 0.35000 | 0.35612 | 0.33197 | -0.01803 | -0.02414 | 0.01050 | 0.9549 | 0.9525 | 0.9550 |
| Retention | 0.70 | 0.75000 | 0.74522 | 0.74893 | -0.00107 | +0.00370 | 0.00398 | 0.9799 | 0.9775 | 0.9775 |

#### `joint6_correct`

| Parameter | a | Truth | Reference | Mean estimate | Bias vs truth | Bias vs ref. | Bias MCSE | Coverage (valid) | Coverage (all) | Coverage (ref., all) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Intercept | 0.00 | -2.40000 | -2.40000 | -2.40670 | -0.00670 | -0.00670 | 0.00637 | 0.9570 | 0.9450 | 0.9450 |
| Delay | 0.00 | 0.25000 | 0.25000 | 0.25346 | +0.00346 | +0.00346 | 0.00501 | 0.9418 | 0.9300 | 0.9300 |
| State | 0.00 | -0.55000 | -0.55000 | -0.55599 | -0.00599 | -0.00599 | 0.00567 | 0.9646 | 0.9525 | 0.9525 |
| Prior failure | 0.00 | 0.35000 | 0.35000 | 0.31628 | -0.03372 | -0.03372 | 0.01138 | 0.9494 | 0.9375 | 0.9375 |
| Retention | 0.00 | 0.75000 | 0.75000 | 0.74570 | -0.00430 | -0.00430 | 0.00426 | 0.9722 | 0.9600 | 0.9600 |
| Update scale | 0.00 | 1.00000 | 1.00000 | 1.05256 | +0.05256 | +0.05256 | 0.01674 | 0.9696 | 0.9575 | 0.9575 |
| Intercept | 0.70 | -2.40000 | -2.40000 | -2.40693 | -0.00693 | -0.00693 | 0.00646 | 0.9665 | 0.9375 | 0.9375 |
| Delay | 0.70 | 0.25000 | 0.25000 | 0.25533 | +0.00533 | +0.00533 | 0.00478 | 0.9536 | 0.9250 | 0.9250 |
| State | 0.70 | -0.55000 | -0.55000 | -0.56173 | -0.01173 | -0.01173 | 0.00672 | 0.9536 | 0.9250 | 0.9250 |
| Prior failure | 0.70 | 0.35000 | 0.35000 | 0.31996 | -0.03004 | -0.03004 | 0.01165 | 0.9691 | 0.9400 | 0.9400 |
| Retention | 0.70 | 0.75000 | 0.75000 | 0.74252 | -0.00748 | -0.00748 | 0.00430 | 0.9768 | 0.9475 | 0.9475 |
| Update scale | 0.70 | 1.00000 | 1.00000 | 1.05257 | +0.05257 | +0.05257 | 0.01737 | 0.9716 | 0.9425 | 0.9425 |

#### `joint5_misspec_asymmetry`

| Parameter | a | Truth | Reference | Mean estimate | Bias vs truth | Bias vs ref. | Bias MCSE | Coverage (valid) | Coverage (all) | Coverage (ref., all) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Intercept | 0.00 | -2.40000 | -2.34551 | -2.33878 | +0.06122 | +0.00673 | 0.00557 | 0.9139 | 0.9025 | 0.9425 |
| Delay | 0.00 | 0.25000 | 0.25989 | 0.25282 | +0.00282 | -0.00707 | 0.00501 | 0.9443 | 0.9325 | 0.9400 |
| State | 0.00 | -0.55000 | -0.51539 | -0.50979 | +0.04021 | +0.00560 | 0.00434 | 0.9215 | 0.9100 | 0.9475 |
| Prior failure | 0.00 | 0.35000 | 0.42604 | 0.40000 | +0.05000 | -0.02604 | 0.01040 | 0.9190 | 0.9075 | 0.9350 |
| Retention | 0.00 | 0.75000 | 0.74661 | 0.74666 | -0.00334 | +0.00005 | 0.00409 | 0.9722 | 0.9600 | 0.9600 |
| Intercept | 0.70 | -2.40000 | -2.33529 | -2.33433 | +0.06567 | +0.00097 | 0.00525 | 0.9013 | 0.8900 | 0.9425 |
| Delay | 0.70 | 0.25000 | 0.24208 | 0.24405 | -0.00595 | +0.00196 | 0.00475 | 0.9570 | 0.9450 | 0.9500 |
| State | 0.70 | -0.55000 | -0.51226 | -0.50724 | +0.04276 | +0.00502 | 0.00558 | 0.9266 | 0.9150 | 0.9425 |
| Prior failure | 0.70 | 0.35000 | 0.41861 | 0.39437 | +0.04437 | -0.02424 | 0.01045 | 0.9392 | 0.9275 | 0.9500 |
| Retention | 0.70 | 0.75000 | 0.74129 | 0.74224 | -0.00776 | +0.00095 | 0.00421 | 0.9570 | 0.9450 | 0.9675 |

#### `joint5_misspec_omitted_noise`

| Parameter | a | Truth | Reference | Mean estimate | Bias vs truth | Bias vs ref. | Bias MCSE | Coverage (valid) | Coverage (all) | Coverage (ref., all) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Intercept | 0.00 | -2.40000 | -2.39006 | -2.39888 | +0.00112 | -0.00883 | 0.00573 | 0.9548 | 0.9500 | 0.9450 |
| Delay | 0.00 | 0.25000 | 0.25245 | 0.24680 | -0.00320 | -0.00565 | 0.00519 | 0.9447 | 0.9400 | 0.9350 |
| State | 0.00 | -0.55000 | -0.55707 | -0.54770 | +0.00230 | +0.00937 | 0.00468 | 0.9523 | 0.9475 | 0.9475 |
| Prior failure | 0.00 | 0.35000 | 0.35243 | 0.35101 | +0.00101 | -0.00143 | 0.01008 | 0.9397 | 0.9350 | 0.9375 |
| Retention | 0.00 | 0.75000 | 0.74857 | 0.74822 | -0.00178 | -0.00035 | 0.00373 | 0.9648 | 0.9600 | 0.9650 |
| Intercept | 0.70 | -2.40000 | -2.38562 | -2.39892 | +0.00108 | -0.01331 | 0.00563 | 0.9521 | 0.9450 | 0.9375 |
| Delay | 0.70 | 0.25000 | 0.25108 | 0.24929 | -0.00071 | -0.00179 | 0.00510 | 0.9622 | 0.9550 | 0.9550 |
| State | 0.70 | -0.55000 | -0.56337 | -0.55122 | -0.00122 | +0.01215 | 0.00563 | 0.9471 | 0.9400 | 0.9350 |
| Prior failure | 0.70 | 0.35000 | 0.34707 | 0.35630 | +0.00630 | +0.00923 | 0.00987 | 0.9547 | 0.9475 | 0.9475 |
| Retention | 0.70 | 0.75000 | 0.74436 | 0.74610 | -0.00390 | +0.00174 | 0.00385 | 0.9798 | 0.9725 | 0.9725 |

### 2.2. Finite-simulation pseudo-true reference

Each fitted reference uses 60,000 sequences. The CSV contains all five parameters under both policies for three specifications, including the correctly specified `joint5_correct` benchmark. Its finite-simulation shift can reflect reference-sample variation. The reference SE is the large-sample sandwich SE reported by the calibration fit. [`outputs/calibration/ext_a_pseudotrue_reference.csv`](outputs/calibration/ext_a_pseudotrue_reference.csv), [`src/ExtensionA.jl`](src/ExtensionA.jl).

| Specification | a | Parameter | Sequences | Reference | Reference minus truth | Reference SE | Failure rate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `joint5_correct` | 0.00 | Intercept | 60,000 | -2.415982 | -0.015982 | 0.010854 | 0.074202 |
| `joint5_correct` | 0.00 | Delay | 60,000 | 0.260080 | +0.010080 | 0.010265 | 0.074202 |
| `joint5_correct` | 0.00 | State | 60,000 | -0.563889 | -0.013889 | 0.009091 | 0.074202 |
| `joint5_correct` | 0.00 | Prior failure | 60,000 | 0.351800 | +0.001800 | 0.019811 | 0.074202 |
| `joint5_correct` | 0.00 | Retention | 60,000 | 0.746268 | -0.003732 | 0.007150 | 0.074202 |
| `joint5_misspec_asymmetry` | 0.00 | Intercept | 60,000 | -2.345506 | +0.054494 | 0.011170 | 0.074202 |
| `joint5_misspec_asymmetry` | 0.00 | Delay | 60,000 | 0.259892 | +0.009892 | 0.010260 | 0.074202 |
| `joint5_misspec_asymmetry` | 0.00 | State | 60,000 | -0.515392 | +0.034608 | 0.008608 | 0.074202 |
| `joint5_misspec_asymmetry` | 0.00 | Prior failure | 60,000 | 0.426040 | +0.076040 | 0.019512 | 0.074202 |
| `joint5_misspec_asymmetry` | 0.00 | Retention | 60,000 | 0.746608 | -0.003392 | 0.007576 | 0.074202 |
| `joint5_misspec_omitted_noise` | 0.00 | Intercept | 60,000 | -2.390056 | +0.009944 | 0.010930 | 0.074977 |
| `joint5_misspec_omitted_noise` | 0.00 | Delay | 60,000 | 0.252452 | +0.002452 | 0.010322 | 0.074977 |
| `joint5_misspec_omitted_noise` | 0.00 | State | 60,000 | -0.557065 | -0.007065 | 0.009259 | 0.074977 |
| `joint5_misspec_omitted_noise` | 0.00 | Prior failure | 60,000 | 0.352433 | +0.002433 | 0.019971 | 0.074977 |
| `joint5_misspec_omitted_noise` | 0.00 | Retention | 60,000 | 0.748573 | -0.001427 | 0.007394 | 0.074977 |
| `joint5_correct` | 0.70 | Intercept | 60,000 | -2.411889 | -0.011889 | 0.010478 | 0.078369 |
| `joint5_correct` | 0.70 | Delay | 60,000 | 0.252524 | +0.002524 | 0.009931 | 0.078369 |
| `joint5_correct` | 0.70 | State | 60,000 | -0.564371 | -0.014371 | 0.011623 | 0.078369 |
| `joint5_correct` | 0.70 | Prior failure | 60,000 | 0.356117 | +0.006117 | 0.020098 | 0.078369 |
| `joint5_correct` | 0.70 | Retention | 60,000 | 0.745224 | -0.004776 | 0.007235 | 0.078369 |
| `joint5_misspec_asymmetry` | 0.70 | Intercept | 60,000 | -2.335294 | +0.064706 | 0.010320 | 0.078369 |
| `joint5_misspec_asymmetry` | 0.70 | Delay | 60,000 | 0.242084 | -0.007916 | 0.009853 | 0.078369 |
| `joint5_misspec_asymmetry` | 0.70 | State | 60,000 | -0.512258 | +0.037742 | 0.010926 | 0.078369 |
| `joint5_misspec_asymmetry` | 0.70 | Prior failure | 60,000 | 0.418608 | +0.068608 | 0.020019 | 0.078369 |
| `joint5_misspec_asymmetry` | 0.70 | Retention | 60,000 | 0.741291 | -0.008709 | 0.007749 | 0.078369 |
| `joint5_misspec_omitted_noise` | 0.70 | Intercept | 60,000 | -2.385615 | +0.014385 | 0.010536 | 0.079685 |
| `joint5_misspec_omitted_noise` | 0.70 | Delay | 60,000 | 0.251078 | +0.001078 | 0.009960 | 0.079685 |
| `joint5_misspec_omitted_noise` | 0.70 | State | 60,000 | -0.563369 | -0.013369 | 0.011685 | 0.079685 |
| `joint5_misspec_omitted_noise` | 0.70 | Prior failure | 60,000 | 0.347074 | -0.002926 | 0.020161 | 0.079685 |
| `joint5_misspec_omitted_noise` | 0.70 | Retention | 60,000 | 0.744362 | -0.005638 | 0.007336 | 0.079685 |

### 2.3. Paired policy contrasts

Estimate shifts are `a = 0.70` minus `a = 0.00` on jointly valid pairs. Coverage shifts use all 400 pairs and target structural truth. Under symmetric-update misspecification the paired `delay_coefficient` shift was **-0.0089** (MCSE **0.0021**, 392 valid pairs). The three correctly specified delay contrasts were approximately +0.00064 to +0.00070, with MCSEs of 0.00151 to 0.00208. [`outputs/ext_a_policy_contrasts.csv`](outputs/ext_a_policy_contrasts.csv).

| Specification | Parameter | Valid pairs / 400 | Estimate shift | MCSE | Reference shift | Coverage shift (all) | Coverage MCSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fixed4_correct` | Delay | 398 | +0.000636 | 0.001509 | 0.000000 | -0.0025 | 0.008301 |
| `fixed4_correct` | State | 398 | +0.001224 | 0.003362 | 0.000000 | -0.0125 | 0.011454 |
| `fixed4_correct` | Prior failure | 398 | +0.003128 | 0.004052 | 0.000000 | +0.0150 | 0.011169 |
| `fixed4_correct` | Retention | 398 | -0.000304 | 0.001983 | 0.000000 | +0.0075 | 0.009017 |
| `joint5_correct` | Intercept | 396 | -0.000676 | 0.002229 | +0.004093 | +0.0050 | 0.009363 |
| `joint5_correct` | Delay | 396 | +0.000695 | 0.002035 | -0.007556 | +0.0100 | 0.010608 |
| `joint5_correct` | State | 396 | -0.000733 | 0.004114 | -0.000482 | +0.0025 | 0.012004 |
| `joint5_correct` | Prior failure | 396 | +0.004096 | 0.004725 | +0.004316 | +0.0125 | 0.010893 |
| `joint5_correct` | Retention | 396 | -0.000213 | 0.002063 | -0.001043 | +0.0125 | 0.009003 |
| `joint6_correct` | Intercept | 384 | -0.000354 | 0.002659 | 0.000000 | -0.0075 | 0.012510 |
| `joint6_correct` | Delay | 384 | +0.000680 | 0.002081 | 0.000000 | -0.0050 | 0.013243 |
| `joint6_correct` | State | 384 | -0.002868 | 0.004622 | 0.000000 | -0.0275 | 0.014313 |
| `joint6_correct` | Prior failure | 384 | +0.005311 | 0.005187 | 0.000000 | +0.0025 | 0.013006 |
| `joint6_correct` | Retention | 384 | -0.001162 | 0.002143 | 0.000000 | -0.0125 | 0.012500 |
| `joint6_correct` | Update scale | 384 | -0.000408 | 0.008352 | 0.000000 | -0.0150 | 0.013224 |
| `joint5_misspec_asymmetry` | Intercept | 392 | +0.005311 | 0.002417 | +0.010212 | -0.0125 | 0.013465 |
| `joint5_misspec_asymmetry` | Delay | 392 | -0.008866 | 0.002119 | -0.017808 | +0.0125 | 0.011454 |
| `joint5_misspec_asymmetry` | State | 392 | +0.002101 | 0.003818 | +0.003133 | +0.0050 | 0.015017 |
| `joint5_misspec_asymmetry` | Prior failure | 392 | -0.007609 | 0.004706 | -0.007432 | +0.0200 | 0.012724 |
| `joint5_misspec_asymmetry` | Retention | 392 | -0.004491 | 0.002181 | -0.005317 | -0.0150 | 0.011717 |
| `joint5_misspec_omitted_noise` | Intercept | 397 | +0.000132 | 0.002109 | +0.004441 | -0.0050 | 0.010009 |
| `joint5_misspec_omitted_noise` | Delay | 397 | +0.002147 | 0.001997 | -0.001374 | +0.0150 | 0.010593 |
| `joint5_misspec_omitted_noise` | State | 397 | -0.003043 | 0.003942 | -0.006304 | -0.0075 | 0.013475 |
| `joint5_misspec_omitted_noise` | Prior failure | 397 | +0.005860 | 0.004457 | -0.005359 | +0.0125 | 0.010893 |
| `joint5_misspec_omitted_noise` | Retention | 397 | -0.001645 | 0.001931 | -0.004211 | +0.0125 | 0.008278 |

## 3. Extension B. Informative Observation with Accumulated Delay

The observation probability is `logistic(alpha + lambda * latent_state)`. The intercept was calibrated to target `0.81` on 100,000 sequences and checked on an independent holdout of 100,000 sequences, with seeds `202622010001` and `202622010002`. The confirmatory likelihood omits the observation factor in both conditions. The fixed-data R audit also checks observation-aware diagnostic fits. [`config/calibrated_ext_b.toml`](config/calibrated_ext_b.toml), [`config/design.toml`](config/design.toml), [`src/ExtensionB.jl`](src/ExtensionB.jl), [`src/run_confirmatory.jl`](src/run_confirmatory.jl).

| Lambda | Calibrated alpha | Training observed | Holdout observed | Confirmatory observed | Confirmatory failure among observed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 1.450010 | 0.810091 | 0.810129 | 0.810216 | 0.086816 |
| 2 | 0.980099 | 0.809999 | 0.810491 | 0.810491 | 0.079965 |

### 3.1. Physical delay accumulation

Physical step delays are summed since the last observation. The response model uses the log of this sum. At an observed opportunity the accumulator resets. The following values are confirmatory means of log effective delay by skip status, averaged across replications. The no-skip group includes observations before any skip. [`outputs/ext_b_summary.csv`](outputs/ext_b_summary.csv), [`src/ExtensionB.jl`](src/ExtensionB.jl).

| Lambda | All observed | Observed after a skip | Observed without a preceding skip | After-skip minus no-skip |
| --- | ---: | ---: | ---: | ---: |
| 0 | 1.211550 | 1.837350 | 1.086827 | +0.750523 |
| 2 | 1.320270 | 1.539954 | 1.288711 | +0.251243 |

### 3.2. Fits and paired contrasts

There were **400/400** valid fits at `lambda = 0` and **398/400** at `lambda = 2`. Both invalid fits were boundary cases. The paired estimate contrasts use the 398 jointly valid pairs. The unconditional paired coverage contrasts count every pair. [`outputs/ext_b_summary.csv`](outputs/ext_b_summary.csv), [`outputs/ext_b_paired_contrasts.csv`](outputs/ext_b_paired_contrasts.csv), [`outputs/ext_b_quadrature_audit.csv`](outputs/ext_b_quadrature_audit.csv).

| Lambda | Parameter | Valid | Failed | Truth | Mean estimate | Bias | Bias MCSE | Coverage (valid) | Coverage (all) | Coverage (all) MCSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | Delay | 400 | 0 | 0.25000 | 0.24894 | -0.001056 | 0.003157 | 0.9075 | 0.9075 | 0.014487 |
| 0 | State | 400 | 0 | -0.55000 | -0.56574 | -0.015743 | 0.006037 | 0.9450 | 0.9450 | 0.011399 |
| 0 | Prior failure | 400 | 0 | 0.35000 | 0.30255 | -0.047453 | 0.009374 | 0.9375 | 0.9375 | 0.012103 |
| 0 | Retention | 400 | 0 | 0.75000 | 0.73811 | -0.011892 | 0.004402 | 0.9650 | 0.9650 | 0.009189 |
| 2 | Delay | 398 | 2 | 0.25000 | 0.24859 | -0.001410 | 0.003299 | 0.9271 | 0.9225 | 0.013369 |
| 2 | State | 398 | 2 | -0.55000 | -0.56198 | -0.011975 | 0.007687 | 0.9271 | 0.9225 | 0.013369 |
| 2 | Prior failure | 398 | 2 | 0.35000 | 0.30928 | -0.040716 | 0.009782 | 0.9523 | 0.9475 | 0.011152 |
| 2 | Retention | 398 | 2 | 0.75000 | 0.75061 | +0.000612 | 0.004909 | 0.9523 | 0.9475 | 0.011152 |

Retention showed the largest paired estimate shift at **+0.0131** (MCSE **0.0038**), with bias relative to structural truth of -0.0119 at `lambda = 0` and +0.0006 at `lambda = 2`. Each other estimated shift was smaller than one MCSE in magnitude. [`outputs/ext_b_summary.csv`](outputs/ext_b_summary.csv), [`outputs/ext_b_paired_contrasts.csv`](outputs/ext_b_paired_contrasts.csv).

| Parameter | Valid pairs / 400 | Estimate shift | MCSE | Coverage shift (valid pairs) | MCSE | Coverage shift (all) | MCSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Delay | 398 | -0.000615 | 0.002662 | +0.017588 | 0.015686 | +0.0150 | 0.015813 |
| State | 398 | +0.004631 | 0.006398 | -0.020101 | 0.015475 | -0.0225 | 0.015591 |
| Prior failure | 398 | +0.007890 | 0.009628 | +0.015075 | 0.016670 | +0.0100 | 0.016970 |
| Retention | 398 | +0.013147 | 0.003839 | -0.012563 | 0.012563 | -0.0175 | 0.012977 |

### 3.3. Integration and Hessian audit

The 32-node piecewise Gauss-Legendre check used half the Hessian finite-difference step (`0.00005` versus `0.00010` with 16 nodes). All **96/96** parameter checks passed across 24 fits. The audit includes the first 10 replications per condition, the valid fit with the worst Hessian condition number per condition, and every failed fit. At `lambda = 0`, 44 rows had matching valid status. At `lambda = 2`, 44 rows had matching valid status and eight matched as boundary cases. The boundary rows pass on status, objective and parameter agreement. The maximum absolute estimate and objective differences were `2.55351295663786e-15` and `4.54747350886464e-13`. The maximum finite SE difference across 88 valid parameter rows was `8.44410960598729e-9`. [`outputs/ext_b_quadrature_audit.csv`](outputs/ext_b_quadrature_audit.csv), [`src/ExtensionB.jl`](src/ExtensionB.jl), [`config/design.toml`](config/design.toml), [`logs/confirmatory.log`](logs/confirmatory.log).

## 4. Extension C. Eight-Opportunity Estimator Comparison

The two architectures use `T = 8`, 30 learner clusters, and baseline reliability of 0.90 or 0.60. Spaced retrieval uses 20 items per learner, yielding 4,800 rows per replication. The tutor uses six skills per learner, yielding 1,440 rows per replication. Two intercepts per architecture induce different failure rates. All eight cells have **400/400** valid replications for every estimator (zero failed). There are seven estimators in spaced retrieval and eight in the tutor. [`config/design.toml`](config/design.toml), [`src/ExtensionC.jl`](src/ExtensionC.jl), [`outputs/ext_c_summary.csv`](outputs/ext_c_summary.csv).

The conditional coefficient target is the generating raw action slope (0.25 for spaced retrieval and 1.00 for the tutor) times the replication SD of enacted action. The Zeger, Liang and Albert (ZLA) approximation is a noncollapsibility benchmark. It divides that target by `sqrt(1 + c^2 * beta_state^2 * residual_state_variance)`, with `c = 16*sqrt(3)/(15*pi)` and residual true-state variance from projection on the intercept, logged plan, and prior response. The two targets and the achieved failure rates are given below. [`src/ExtensionC.jl`](src/ExtensionC.jl), [`outputs/ext_c_summary.csv`](outputs/ext_c_summary.csv).

| Architecture | Intercept | Reliability | Mean failure rate | Mean conditional target | Mean ZLA target | Mean residual state variance |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| spaced | -2.40 | 0.90 | 0.079752 | 0.196267 | 0.194379 | 0.186462 |
| spaced | -2.40 | 0.60 | 0.079598 | 0.205506 | 0.202624 | 0.273651 |
| spaced | -1.00 | 0.90 | 0.308794 | 0.236239 | 0.233912 | 0.191101 |
| spaced | -1.00 | 0.60 | 0.308882 | 0.243006 | 0.239448 | 0.286099 |
| tutor | 0.35 | 0.90 | 0.320701 | 0.745330 | 0.735038 | 0.081474 |
| tutor | 0.35 | 0.60 | 0.326368 | 0.837955 | 0.801243 | 0.270359 |
| tutor | 2.00 | 0.90 | 0.086708 | 0.734610 | 0.722762 | 0.095369 |
| tutor | 2.00 | 0.60 | 0.092918 | 0.862319 | 0.818418 | 0.317519 |

All models include the enacted action. Marginal uses the action alone. The other outcome models include the previous response. Recorded Belief adds the stored belief, Analyst Reconstruction uses the corresponding architecture's analyst-reconstructed belief, and Logged Plan adds the stored plan. Symmetric Analyst Reconstruction refers to including this estimator in both architectures. Each architecture uses its own reconstruction rule. Tutor Policy + Recon adds both the recorded plan and the reconstruction and is tutor-only. Oracle State conditions on the generating pre-action state. Stabilized IPW uses a fitted numerator in both versions. The `known` version uses the generating enactment density or grid probability in the denominator. `Estimated` fits the denominator using plan, belief, and prior response. The fit uses weights truncated to `[0.02, 50]`. Kish ESS is `(sum w)^2 / sum(w^2)`. The intervals use learner-clustered CR2 SEs and Satterthwaite degrees of freedom. [`src/ExtensionC.jl`](src/ExtensionC.jl), [`src/CommonUtils.jl`](src/CommonUtils.jl), [`config/design.toml`](config/design.toml).

Marginal intervals covered the conditional target in zero replications in each cell. Conditional coverage ranged from 0.9225 to 0.9550 for Recorded Belief, 0.9350 to 0.9625 for Logged Plan, and 0.9300 to 0.9550 for Oracle State. Analyst Reconstruction alone ranged from 0.0075 to 0.8925. The two IPW versions show lower effective sample sizes and mean degrees of freedom than the unweighted adjusted fits, with conditional coverage ranging from 0.6150 to 0.9575 for the known denominator and 0.5375 to 0.9550 for the estimated denominator. [`outputs/ext_c_summary.csv`](outputs/ext_c_summary.csv).

`Coverage (cond.)` targets the conditional coefficient and `Coverage (ZLA)` targets the attenuation benchmark. Conditional coverage on valid fits equals unconditional conditional-target coverage in every cell. `Truncated` is the mean proportion of weights outside the truncation limits before truncation. The unweighted fits use unit weights. [`outputs/ext_c_summary.csv`](outputs/ext_c_summary.csv), [`src/ExtensionC.jl`](src/ExtensionC.jl).

### Spaced retrieval, intercept -2.40, reliability 0.90

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | -0.17385 | -0.37012 | 0.00322 | -0.36823 | 0.0000 | 0.0000 | 1.0000 | 4800.00 | 4800.00 | 0.000000 | 26.914 |
| Recorded Belief | 400 / 400 | 0.20399 | +0.00772 | 0.00411 | +0.00961 | 0.9300 | 0.9275 | 0.0075 | 4800.00 | 4800.00 | 0.000000 | 28.256 |
| Analyst Reconstruction | 400 / 400 | 0.16191 | -0.03436 | 0.00394 | -0.03247 | 0.8925 | 0.8975 | 0.0175 | 4800.00 | 4800.00 | 0.000000 | 27.972 |
| Logged Plan | 400 / 400 | 0.20160 | +0.00533 | 0.00444 | +0.00722 | 0.9425 | 0.9400 | 0.0100 | 4800.00 | 4800.00 | 0.000000 | 28.370 |
| Stabilized IPW (known) | 400 / 400 | 0.15637 | -0.03990 | 0.00820 | -0.03801 | 0.9475 | 0.9500 | 0.1525 | 943.27 | 1272.08 | 0.006129 | 7.661 |
| Stabilized IPW (estimated) | 400 / 400 | 0.15733 | -0.03894 | 0.00824 | -0.03705 | 0.9425 | 0.9525 | 0.1525 | 936.15 | 1267.14 | 0.006121 | 7.635 |
| Oracle State | 400 / 400 | 0.20493 | +0.00866 | 0.00398 | +0.01055 | 0.9300 | 0.9300 | 0.0025 | 4800.00 | 4800.00 | 0.000000 | 28.115 |

### Spaced retrieval, intercept -2.40, reliability 0.60

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | -0.14699 | -0.35250 | 0.00311 | -0.34962 | 0.0000 | 0.0000 | 0.9875 | 4800.00 | 4800.00 | 0.000000 | 27.093 |
| Recorded Belief | 400 / 400 | 0.20578 | +0.00028 | 0.00412 | +0.00316 | 0.9400 | 0.9425 | 0.0100 | 4800.00 | 4800.00 | 0.000000 | 28.415 |
| Analyst Reconstruction | 400 / 400 | 0.09562 | -0.10988 | 0.00349 | -0.10700 | 0.6475 | 0.6650 | 0.0725 | 4800.00 | 4800.00 | 0.000000 | 27.883 |
| Logged Plan | 400 / 400 | 0.20395 | -0.00155 | 0.00441 | +0.00133 | 0.9450 | 0.9450 | 0.0125 | 4800.00 | 4800.00 | 0.000000 | 28.474 |
| Stabilized IPW (known) | 400 / 400 | 0.13794 | -0.06757 | 0.00862 | -0.06469 | 0.9450 | 0.9500 | 0.1925 | 731.77 | 1117.73 | 0.008741 | 7.603 |
| Stabilized IPW (estimated) | 400 / 400 | 0.13789 | -0.06761 | 0.00857 | -0.06473 | 0.9450 | 0.9450 | 0.1900 | 729.38 | 1117.48 | 0.008740 | 7.583 |
| Oracle State | 400 / 400 | 0.20898 | +0.00347 | 0.00355 | +0.00636 | 0.9525 | 0.9450 | 0.0025 | 4800.00 | 4800.00 | 0.000000 | 27.923 |

### Spaced retrieval, intercept -1.00, reliability 0.90

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | -0.29106 | -0.52730 | 0.00215 | -0.52497 | 0.0000 | 0.0000 | 1.0000 | 4800.00 | 4800.00 | 0.000000 | 28.117 |
| Recorded Belief | 400 / 400 | 0.23444 | -0.00180 | 0.00282 | +0.00052 | 0.9500 | 0.9550 | 0.0000 | 4800.00 | 4800.00 | 0.000000 | 28.550 |
| Analyst Reconstruction | 400 / 400 | 0.18522 | -0.05102 | 0.00261 | -0.04869 | 0.8625 | 0.8725 | 0.0000 | 4800.00 | 4800.00 | 0.000000 | 28.482 |
| Logged Plan | 400 / 400 | 0.23456 | -0.00168 | 0.00305 | +0.00064 | 0.9425 | 0.9425 | 0.0000 | 4800.00 | 4800.00 | 0.000000 | 28.576 |
| Stabilized IPW (known) | 400 / 400 | 0.17229 | -0.06395 | 0.00631 | -0.06162 | 0.9575 | 0.9575 | 0.0800 | 750.98 | 1120.08 | 0.003834 | 7.349 |
| Stabilized IPW (estimated) | 400 / 400 | 0.17326 | -0.06297 | 0.00633 | -0.06065 | 0.9550 | 0.9525 | 0.0775 | 745.19 | 1113.58 | 0.003853 | 7.316 |
| Oracle State | 400 / 400 | 0.23610 | -0.00014 | 0.00268 | +0.00219 | 0.9475 | 0.9450 | 0.0000 | 4800.00 | 4800.00 | 0.000000 | 28.524 |

### Spaced retrieval, intercept -1.00, reliability 0.60

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | -0.26252 | -0.50552 | 0.00225 | -0.50197 | 0.0000 | 0.0000 | 1.0000 | 4800.00 | 4800.00 | 0.000000 | 28.097 |
| Recorded Belief | 400 / 400 | 0.23994 | -0.00307 | 0.00295 | +0.00049 | 0.9550 | 0.9550 | 0.0000 | 4800.00 | 4800.00 | 0.000000 | 28.589 |
| Analyst Reconstruction | 400 / 400 | 0.11132 | -0.13169 | 0.00252 | -0.12813 | 0.2600 | 0.2875 | 0.0050 | 4800.00 | 4800.00 | 0.000000 | 28.321 |
| Logged Plan | 400 / 400 | 0.24051 | -0.00249 | 0.00316 | +0.00106 | 0.9625 | 0.9575 | 0.0000 | 4800.00 | 4800.00 | 0.000000 | 28.600 |
| Stabilized IPW (known) | 400 / 400 | 0.17082 | -0.07219 | 0.00624 | -0.06863 | 0.9450 | 0.9450 | 0.0750 | 610.53 | 1006.41 | 0.006469 | 7.343 |
| Stabilized IPW (estimated) | 400 / 400 | 0.17118 | -0.07183 | 0.00624 | -0.06827 | 0.9475 | 0.9450 | 0.0725 | 605.31 | 1003.04 | 0.006476 | 7.355 |
| Oracle State | 400 / 400 | 0.24457 | +0.00157 | 0.00249 | +0.00512 | 0.9550 | 0.9625 | 0.0000 | 4800.00 | 4800.00 | 0.000000 | 28.426 |

### Tutor, intercept 0.35, reliability 0.90

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | -0.11113 | -0.85646 | 0.00614 | -0.84616 | 0.0000 | 0.0000 | 0.9550 | 1440.00 | 1440.00 | 0.000000 | 18.234 |
| Recorded Belief | 400 / 400 | 0.73813 | -0.00720 | 0.00801 | +0.00309 | 0.9375 | 0.9425 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.788 |
| Analyst Reconstruction | 400 / 400 | 0.52803 | -0.21730 | 0.00603 | -0.20701 | 0.5800 | 0.6150 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 26.565 |
| Logged Plan | 400 / 400 | 0.74062 | -0.00471 | 0.00854 | +0.00558 | 0.9475 | 0.9475 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.801 |
| Tutor Policy + Recon | 400 / 400 | 0.74829 | +0.00296 | 0.00866 | +0.01326 | 0.9475 | 0.9450 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.744 |
| Stabilized IPW (known) | 400 / 400 | 0.17012 | -0.57521 | 0.01326 | -0.56492 | 0.6150 | 0.6275 | 0.2375 | 106.53 | 146.80 | 0.007969 | 4.110 |
| Stabilized IPW (estimated) | 400 / 400 | 0.14945 | -0.59588 | 0.01252 | -0.58559 | 0.5375 | 0.5500 | 0.2475 | 150.51 | 180.62 | 0.007517 | 4.365 |
| Oracle State | 400 / 400 | 0.75075 | +0.00542 | 0.00685 | +0.01572 | 0.9550 | 0.9525 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.199 |

### Tutor, intercept 0.35, reliability 0.60

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | 0.10286 | -0.73509 | 0.00628 | -0.69838 | 0.0000 | 0.0000 | 0.1075 | 1440.00 | 1440.00 | 0.000000 | 20.376 |
| Recorded Belief | 400 / 400 | 0.79529 | -0.04266 | 0.00931 | -0.00595 | 0.9225 | 0.9375 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.741 |
| Analyst Reconstruction | 400 / 400 | 0.44044 | -0.39751 | 0.00509 | -0.36080 | 0.0075 | 0.0275 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 24.173 |
| Logged Plan | 400 / 400 | 0.80249 | -0.03546 | 0.00979 | +0.00125 | 0.9450 | 0.9550 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.854 |
| Tutor Policy + Recon | 400 / 400 | 0.82200 | -0.01596 | 0.00987 | +0.02075 | 0.9400 | 0.9450 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.782 |
| Stabilized IPW (known) | 400 / 400 | 0.31205 | -0.52591 | 0.01467 | -0.48920 | 0.6775 | 0.7125 | 0.1200 | 94.03 | 133.52 | 0.008957 | 4.028 |
| Stabilized IPW (estimated) | 400 / 400 | 0.29769 | -0.54027 | 0.01352 | -0.50356 | 0.5975 | 0.6300 | 0.1175 | 127.38 | 160.04 | 0.008418 | 4.222 |
| Oracle State | 400 / 400 | 0.84438 | +0.00642 | 0.00526 | +0.04313 | 0.9550 | 0.9150 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 25.464 |

### Tutor, intercept 2.00, reliability 0.90

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | -0.08304 | -0.81765 | 0.00782 | -0.80580 | 0.0000 | 0.0000 | 0.7925 | 1440.00 | 1440.00 | 0.000000 | 18.117 |
| Recorded Belief | 400 / 400 | 0.71844 | -0.01617 | 0.01332 | -0.00432 | 0.9300 | 0.9275 | 0.0025 | 1440.00 | 1440.00 | 0.000000 | 27.026 |
| Analyst Reconstruction | 400 / 400 | 0.48298 | -0.25163 | 0.00929 | -0.23978 | 0.7275 | 0.7375 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 25.195 |
| Logged Plan | 400 / 400 | 0.71590 | -0.01871 | 0.01415 | -0.00686 | 0.9350 | 0.9350 | 0.0100 | 1440.00 | 1440.00 | 0.000000 | 27.184 |
| Tutor Policy + Recon | 400 / 400 | 0.71961 | -0.01500 | 0.01419 | -0.00315 | 0.9275 | 0.9325 | 0.0100 | 1440.00 | 1440.00 | 0.000000 | 26.818 |
| Stabilized IPW (known) | 400 / 400 | 0.16583 | -0.56878 | 0.01901 | -0.55693 | 0.6800 | 0.6925 | 0.3225 | 107.00 | 150.73 | 0.007993 | 4.192 |
| Stabilized IPW (estimated) | 400 / 400 | 0.14808 | -0.58653 | 0.01799 | -0.57468 | 0.6250 | 0.6325 | 0.3225 | 150.77 | 184.51 | 0.007604 | 4.527 |
| Oracle State | 400 / 400 | 0.73248 | -0.00213 | 0.01064 | +0.00972 | 0.9475 | 0.9450 | 0.0025 | 1440.00 | 1440.00 | 0.000000 | 25.689 |

### Tutor, intercept 2.00, reliability 0.60

| Estimator | Valid / total | Mean estimate | Conditional bias | Bias MCSE | ZLA bias | Coverage (cond.) | Coverage (ZLA) | Sign error | Kish ESS raw | Kish ESS truncated | Truncated | Mean df |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Marginal | 400 / 400 | 0.15695 | -0.70537 | 0.00796 | -0.66147 | 0.0000 | 0.0025 | 0.1175 | 1440.00 | 1440.00 | 0.000000 | 20.139 |
| Recorded Belief | 400 / 400 | 0.85275 | -0.00957 | 0.01388 | +0.03433 | 0.9525 | 0.9425 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.232 |
| Analyst Reconstruction | 400 / 400 | 0.46636 | -0.39596 | 0.00724 | -0.35206 | 0.1875 | 0.2725 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 23.013 |
| Logged Plan | 400 / 400 | 0.85253 | -0.00979 | 0.01481 | +0.03411 | 0.9475 | 0.9450 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.461 |
| Tutor Policy + Recon | 400 / 400 | 0.86262 | +0.00030 | 0.01476 | +0.04420 | 0.9475 | 0.9475 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 27.056 |
| Stabilized IPW (known) | 400 / 400 | 0.32463 | -0.53769 | 0.01897 | -0.49379 | 0.7475 | 0.7700 | 0.1700 | 92.12 | 127.09 | 0.009304 | 4.283 |
| Stabilized IPW (estimated) | 400 / 400 | 0.31511 | -0.54720 | 0.01736 | -0.50330 | 0.7175 | 0.7525 | 0.1525 | 128.49 | 155.29 | 0.008538 | 4.511 |
| Oracle State | 400 / 400 | 0.86226 | -0.00006 | 0.00791 | +0.04384 | 0.9300 | 0.9300 | 0.0000 | 1440.00 | 1440.00 | 0.000000 | 22.872 |

## 5. Independent R Validation and Low-df Quantile Transparency

### 5.1. Fixed-data refits and summary checks

| Validation group | Unit | Passed / checked | Maximum absolute differences |
| --- | ---: | ---: | ---: |
| A fixed-data dynamic likelihood refits | Parameter rows across 8 frozen datasets | 100 / 100 | Objective `7.73e-12`, estimate `1.10e-7`, SE `3.70e-5` |
| B fixed-data refits and accumulated delay | Parameter rows across 6 frozen datasets | 32 / 32 | Objective `7.73e-12`, log-delay accumulation `9.77e-15`, estimate `3.11e-6`, SE `2.10e-7` |
| C fixed-data core comparisons | Estimator rows across 16 frozen datasets | 120 / 120 | Coefficient `5.68e-10`, SE `5.32e-11`, df `2.04e-9`, truncated ESS `5.61e-11`, each recursion `9.77e-15` |
| C fixed-data original composite check | Same estimator rows, with CI endpoint tolerance `1e-6` | 119 / 120 | CI endpoint `7.95e-6` |
| A/B/C summary and paired-contrast checks | Metric rows | 1,060 / 1,060 | Absolute `4.22e-15` |

Sources for the validation table. [`validation/r_ext_a_refits.csv`](validation/r_ext_a_refits.csv), [`validation/r_ext_b_refits.csv`](validation/r_ext_b_refits.csv), [`validation/r_ext_c_refits.csv`](validation/r_ext_c_refits.csv), [`validation/r_summary_checks.csv`](validation/r_summary_checks.csv), [`validation/validation_summary.csv`](validation/validation_summary.csv).

The archived R run halted at Extension C after the original composite check failed. The archived summary-check CSV is separate evidence. The summary block was also rerun in memory with R 4.6.2 and again passed all 1,060 comparisons at the same displayed maximum. These comprise 400 A summary, 100 A contrast, 64 B summary, 16 B contrast, and 480 C summary metric rows. [`logs/r_validate_confirmatory.log`](logs/r_validate_confirmatory.log), [`validation/r_summary_checks.csv`](validation/r_summary_checks.csv), [`validation/validate_independent.R`](validation/validate_independent.R), [`validation/validation_summary.csv`](validation/validation_summary.csv).

The composite failure was `tutor`, `b0 = 0.35`, reliability `0.90`, replication 1, `ipw_estimated`, at Julia `df = 1.48626739415924`. The archived independent refit had an endpoint difference of `7.94884764043768e-6`. Holding the stored Julia estimate, SE, and df fixed and changing only the critical value gave a maximum endpoint difference of `7.9488472048971914e-6` for that row. The R critical value was `6.0951400633074098`, compared with the Julia critical value of `6.0951966466177092` implied by the saved interval width. [`validation/r_ext_c_refits.csv`](validation/r_ext_c_refits.csv), [`validation/qt_low_df_audit.json`](validation/qt_low_df_audit.json).

For this df range, the frozen Julia routine normalizes the Student-t CDF via the integral of `cos(theta)^(df-1)` to `pi/2`, using 64-point Gauss-Legendre quadrature. For `1 < df < 2`, the derivative of the integrand is unbounded at that integration endpoint. The numerical normalization loses precision in this range. [`src/CommonUtils.jl`](src/CommonUtils.jl), [`validation/qt_low_df_audit.json`](validation/qt_low_df_audit.json).

### 5.2. Full replication-level R `qt` audit

Local R 4.6.2 read all **24,000** Extension C replication-estimator rows and recomputed the two-sided 95% interval as `estimate ± stats::qt(0.975, df) * se`, preserving each stored estimate, SE and df. Coverage flags were reconstructed from the saved endpoints and then checked row by row against the new R endpoints for each target. Both the conditional and ZLA flags had **0 / 24,000 disagreements**. Positive coverage counts were 17,347 for the conditional target and 17,494 for ZLA under either implementation. [`outputs/ext_c_replications.csv`](outputs/ext_c_replications.csv), [`validation/qt_low_df_audit.json`](validation/qt_low_df_audit.json).

| Rows | N | Maximum absolute CI endpoint difference | Rows above `1e-6` | Conditional flag disagreements | ZLA flag disagreements |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 24,000 | 0.0012944174493014771 | 328 | 0 / 24,000 | 0 / 24,000 |
| `df < 2` | 555 | 0.0012944174493014771 | 328 | 0 / 555 | 0 / 555 |
| `df >= 2` | 23,445 | 5.4820604500349646e-8 | 0 | 0 / 23,445 | 0 / 23,445 |

All 555 low-df rows are from IPW fits. The 328 rows exceeding the `1e-6` endpoint tolerance account for 656 individual endpoint differences above tolerance. The maximum endpoint difference (about `0.00129`) occurred at tutor `b0 = 2.00`, reliability `0.60`, replication 45, `ipw_estimated`, `df = 1.13800163575423`. The maximum critical-value difference (before SE scaling) was `0.0010890765068882757`, at tutor `b0 = 2.00`, reliability `0.60`, replication 286, `ipw_estimated`, `df = 1.09756496991626`. The largest endpoint difference with `df >= 2` was about `5.48e-8`. The audit JSON includes the exact R quantile, both endpoints and both coverage flags for every low-df row. The original interval endpoint exception and its effect on coverage are recorded in the validation summary. [`validation/qt_low_df_audit.json`](validation/qt_low_df_audit.json), [`validation/validation_summary.csv`](validation/validation_summary.csv).

| Low-df subgroup | Rows | Rows above `1e-6` | Max absolute endpoint difference |
| --- | ---: | ---: | ---: |
| `spaced/ipw_estimated` | 3 | 1 | 0.000009118326506297 |
| `spaced/ipw_known` | 3 | 1 | 0.00002010937534447 |
| `tutor/ipw_estimated` | 289 | 181 | 0.001294417449301 |
| `tutor/ipw_known` | 260 | 145 | 0.0005957758080068 |
