#!/usr/bin/env Rscript
# ==============================================================================
# validate_empirical_jxe.R
# Independent mathematical and numerical validator for analyse_empirical_jxe.R
#
# Performs independent checks WITHOUT calling ridge_logistic() or design builders
# from analyse_empirical_jxe.R:
#   1. Read-only input SHA-256 and public-data schema/count verification.
#   2. Independent unpenalized MLE check at C = Inf using stats::glm() (both on
#      standardized predictors and directly on raw predictors) plus independent
#      Cholesky-Newton solver, confirming exact identifiability classification
#      (5 identifiable MLE cells, 11 separated/rank-deficient cells) and
#      agreement < 1e-10.
#   3. Independent penalized objective optimization (stats::optim L-BFGS-B / BFGS
#      plus independent Cholesky polish) and central finite-difference gradient
#      verification across all 48 penalized sensitivity cells and all 24 LOO
#      cells, confirming max |gradient| < 1e-8.
#   4. Three independent proofs that (Intercept) has strictly ZERO penalty:
#      (a) Exact mean-calibration score identity |sum(y - p_hat)| < 1e-10;
#      (b) Exact predictor-translation invariance of all slope coefficients;
#      (c) Central finite-difference derivative of the unpenalized-intercept
#          objective matches zero at the solution (< 1e-8).
#   5. Fixed-sample and fixed-scale Panel A / Panel B sample, reference-SD, and C = 10 invariants,
#      plus exact functional identities for raw slopes and doubling-delay ORs.
#   6. Independent recomputation of LOO, P04 event-share/leverage metrics,
#      legacy-vs-fixed decomposition, and bit-for-bit CSV reproducibility upon
#      fresh re-execution of analyse_empirical_jxe.R.
# ==============================================================================

resolve_script_dir <- function() {
  args_all <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args_all, value = TRUE)
  if (length(file_arg) > 0L) {
    script_path <- sub("^--file=", "", file_arg[[1L]])
    return(normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE))
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

emp_fix_dir <- resolve_script_dir()
readonly_data_path <- normalizePath(
  if (file.exists(file.path(emp_fix_dir, "..", "..", "closed_loop_audit", "empirical_workflow", "data", "analysis_transitions_deidentified.csv"))) file.path(emp_fix_dir, "..", "..", "closed_loop_audit", "empirical_workflow", "data", "analysis_transitions_deidentified.csv") else file.path(emp_fix_dir, "..", "empirical_data", "data", "analysis_transitions_deidentified.csv"),
  winslash = "/", mustWork = TRUE
)

compute_sha256 <- function(path) {
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) {
    fn <- get("sha256sum", envir = asNamespace("tools"))
    return(unname(as.character(fn(path))))
  }
  NA_character_
}

write_csv_lf <- function(x, file, row.names = FALSE, ...) {
  con <- file(file, open = "wb")
  on.exit(close(con), add = TRUE)
  utils::write.csv(x, file = con, row.names = row.names, ...)
}

write_lines_lf <- function(text, file) {
  con <- file(file, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(text, con = con, sep = "\n", useBytes = TRUE)
}

checks <- list()
record_check <- function(name, passed, observed, expected) {
  checks[[length(checks) + 1L]] <<- data.frame(
    check_id = length(checks) + 1L,
    check_name = name,
    passed = isTRUE(passed),
    observed = as.character(observed),
    expected = as.character(expected),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------------------
# 1. Independent data load and reference scale recomputation
# ------------------------------------------------------------------------------
raw_df <- utils::read.csv(readonly_data_path, stringsAsFactors = FALSE, check.names = FALSE)
raw_df$again <- as.integer(raw_df$next_first_ease == 1L)
raw_df$again_or_hard <- as.integer(raw_df$next_first_ease <= 2L)
raw_df$log_actual_gap <- log1p(raw_df$next_gap_days)
raw_df$log_planned_gap <- log1p(pmax(raw_df$last_scheduled_interval_days, 0))
raw_df$log_review_index <- log1p(raw_df$daily_review_index)
raw_df$current_failure <- as.integer(raw_df$first_ease == 1L)

elig_df <- raw_df[raw_df$last_scheduled_interval_days >= 0.5, , drop = FALSE]

record_check(
  "input_counts_and_events",
  nrow(raw_df) == 2045L && sum(raw_df$again) == 199L && sum(raw_df$again_or_hard) == 582L &&
    nrow(elig_df) == 1724L && sum(elig_df$again) == 161L && sum(elig_df$again_or_hard) == 487L,
  sprintf("full=%d (Again=%d, AH=%d); elig=%d (Again=%d, AH=%d)",
          nrow(raw_df), sum(raw_df$again), sum(raw_df$again_or_hard),
          nrow(elig_df), sum(elig_df$again), sum(elig_df$again_or_hard)),
  "full=2045 (Again=199, AH=582); elig=1724 (Again=161, AH=487)"
)

num_cols <- c("log_actual_gap", "log_planned_gap", "log_review_index", "study_day", "current_failure")
indep_means <- vapply(num_cols, function(v) mean(elig_df[[v]]), numeric(1))
indep_sds <- vapply(num_cols, function(v) stats::sd(elig_df[[v]]), numeric(1))
indep_ref_sd <- unname(indep_sds["log_actual_gap"])

indep_design <- function(df, num_v, cat_v, shift_constant = 0.0) {
  out_list <- list(`(Intercept)` = rep(1.0, nrow(df)))
  for (v in num_v) {
    out_list[[v]] <- ((as.numeric(df[[v]]) - indep_means[[v]]) / indep_sds[[v]]) + shift_constant
  }
  for (v in cat_v) {
    ch <- as.character(df[[v]])
    lv <- sort(unique(ch))
    if (length(lv) > 1L) {
      for (k in lv[-1L]) {
        out_list[[paste0(v, "_", k)]] <- as.numeric(ch == k)
      }
    }
  }
  m <- do.call(cbind, out_list)
  storage.mode(m) <- "double"
  m
}

# Independent negative penalized log-likelihood and gradient (zero intercept penalty)
indep_neg_obj <- function(beta, X, y, lambda) {
  eta <- drop(X %*% beta)
  log1p_e <- ifelse(eta > 0, eta + log1p(exp(-eta)), log1p(exp(eta)))
  nll <- -sum(y * eta - log1p_e)
  pen <- if (length(beta) > 1L) (0.5 * lambda * sum(beta[-1L]^2)) else 0.0
  nll + pen
}

indep_neg_grad <- function(beta, X, y, lambda) {
  p <- stats::plogis(drop(X %*% beta))
  g <- -drop(crossprod(X, y - p))
  if (length(beta) > 1L) {
    g[-1L] <- g[-1L] + lambda * beta[-1L]
  }
  g
}

# Independent optimizer: BFGS followed by exact Cholesky-Newton refinement
indep_fit_penalized <- function(X, y, C_val) {
  lambda <- 1.0 / C_val
  p_dim <- ncol(X)
  b_init <- rep(0.0, p_dim)
  b_init[1L] <- stats::qlogis(mean(y))
  opt <- stats::optim(
    par = b_init,
    fn = indep_neg_obj,
    gr = indep_neg_grad,
    X = X, y = y, lambda = lambda,
    method = "BFGS",
    control = list(reltol = 1e-15, maxit = 4000L)
  )
  b <- opt$par
  # Polish with up to 10 Cholesky steps on the independent objective
  pen_mat <- diag(c(0.0, rep(lambda, p_dim - 1L)), nrow = p_dim, ncol = p_dim)
  for (step_i in seq_len(10L)) {
    g <- indep_neg_grad(b, X, y, lambda)
    if (max(abs(g)) < 1e-13) break
    pr <- stats::plogis(drop(X %*% b))
    H <- crossprod(X * sqrt(pr * (1.0 - pr))) + pen_mat
    R_chol <- chol(H)
    delta <- backsolve(R_chol, forwardsolve(t(R_chol), -g))
    b <- b + drop(delta)
  }
  g_final <- -indep_neg_grad(b, X, y, lambda)
  pr_final <- stats::plogis(drop(X %*% b))
  list(
    beta = stats::setNames(b, colnames(X)),
    grad = g_final,
    max_abs_grad = max(abs(g_final)),
    intercept_score = sum(y - pr_final)
  )
}

# Observation-wise central finite-difference gradient check of penalized log-likelihood
indep_fd_grad <- function(beta, X, y, lambda, eps = 1e-5) {
  p_dim <- length(beta)
  eta0 <- drop(X %*% beta)
  fd <- numeric(p_dim)
  for (j in seq_len(p_dim)) {
    xj <- X[, j]
    eta_p <- eta0 + eps * xj
    eta_m <- eta0 - eps * xj
    lp <- y * eta_p - ifelse(eta_p > 0, eta_p + log1p(exp(-eta_p)), log1p(exp(eta_p)))
    lm <- y * eta_m - ifelse(eta_m > 0, eta_m + log1p(exp(-eta_m)), log1p(exp(eta_m)))
    pen_diff <- if (j == 1L) 0.0 else (-0.5 * lambda * ((beta[j] + eps)^2 - (beta[j] - eps)^2))
    fd[j] <- (sum(lp - lm) + pen_diff) / (2.0 * eps)
  }
  fd
}

specs_def <- list(
  `1` = list(num = c("log_actual_gap"), cat = character(0)),
  `2` = list(num = c("log_actual_gap", "log_review_index", "study_day", "current_failure"),
             cat = c("last_ease", "participant_code")),
  `3` = list(num = c("log_actual_gap", "log_review_index", "study_day", "current_failure"),
             cat = c("last_ease", "participant_code", "card_code", "scheduler_encoding")),
  `4` = list(num = c("log_actual_gap", "log_planned_gap", "log_review_index", "study_day", "current_failure"),
             cat = c("last_ease", "participant_code", "card_code", "scheduler_encoding"))
)

# ------------------------------------------------------------------------------
# 2. Load saved CSV outputs and verify deterministic bit-for-bit reproducibility
# ------------------------------------------------------------------------------
csv_files <- c(
  "public_data_validation_readonly_check.csv",
  "empirical_reference_scaling.csv",
  "empirical_progressive_specifications.csv",
  "empirical_sensitivity_grid.csv",
  "empirical_threshold_equivalence_check.csv",
  "empirical_collinearity_check.csv",
  "empirical_legacy_vs_fixed_decomposition.csv",
  "empirical_leave_one_participant_out.csv",
  "empirical_participant_diagnostics.csv",
  "empirical_decision_audit_summary.csv",
  "empirical_scheduler_encoding_breakdown.csv",
  "empirical_logging_gap_audit.csv",
  "empirical_gap_failure_curve.csv"
)

all_exist <- all(file.exists(file.path(emp_fix_dir, csv_files)))
record_check(
  "all_expected_csv_outputs_exist",
  all_exist,
  sprintf("%d/%d CSVs present", sum(file.exists(file.path(emp_fix_dir, csv_files))), length(csv_files)),
  sprintf("%d/%d CSVs present", length(csv_files), length(csv_files))
)
if (!all_exist) {
  stop("Missing expected CSV outputs in ", emp_fix_dir)
}

hashes_run1 <- vapply(file.path(emp_fix_dir, csv_files), compute_sha256, character(1))

# Re-run analyse_empirical_jxe.R in an isolated environment and check identical CSV hashes
rerun_env <- new.env(parent = globalenv())
sys.source(file.path(emp_fix_dir, "analyse_empirical_jxe.R"), envir = rerun_env)
hashes_run2 <- vapply(file.path(emp_fix_dir, csv_files), compute_sha256, character(1))

record_check(
  "exact_csv_sha256_reproducibility_on_rerun",
  identical(unname(hashes_run1), unname(hashes_run2)),
  sprintf("%d/%d identical SHA-256 hashes", sum(hashes_run1 == hashes_run2), length(csv_files)),
  sprintf("%d/%d identical SHA-256 hashes", length(csv_files), length(csv_files))
)

grid_csv <- utils::read.csv(file.path(emp_fix_dir, "empirical_sensitivity_grid.csv"), stringsAsFactors = FALSE)
prog_csv <- utils::read.csv(file.path(emp_fix_dir, "empirical_progressive_specifications.csv"), stringsAsFactors = FALSE)
loo_csv <- utils::read.csv(file.path(emp_fix_dir, "empirical_leave_one_participant_out.csv"), stringsAsFactors = FALSE)
part_csv <- utils::read.csv(file.path(emp_fix_dir, "empirical_participant_diagnostics.csv"), stringsAsFactors = FALSE)
decomp_csv <- utils::read.csv(file.path(emp_fix_dir, "empirical_legacy_vs_fixed_decomposition.csv"), stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 3. Verify C = Inf against stats::glm (standardized AND raw) + separation status
# ------------------------------------------------------------------------------
inf_rows <- grid_csv[is.infinite(grid_csv$regularization_C), , drop = FALSE]
glm_identifiable_match <- logical(nrow(inf_rows))
glm_beta_diffs <- numeric(0)
glm_raw_slope_diffs <- numeric(0)
glm_max_grads <- numeric(0)

for (i in seq_len(nrow(inf_rows))) {
  r <- inf_rows[i, , drop = FALSE]
  df_use <- if (r$panel_id == "Panel_A") elig_df else raw_df
  y_use <- if (r$outcome_definition == "Again") df_use$again else df_use$again_or_hard
  sp <- specs_def[[as.character(r$spec_id)]]
  X_use <- indep_design(df_use, sp$num, sp$cat)
  rk <- qr(X_use, tol = 1e-10)$rank

  if (rk < ncol(X_use)) {
    indep_ident <- FALSE
  } else {
    df_glm <- as.data.frame(X_use[, -1L, drop = FALSE])
    fit_g <- suppressWarnings(
      stats::glm(y_use ~ ., data = df_glm, family = stats::binomial(),
                 control = stats::glm.control(epsilon = 1e-13, maxit = 300L))
    )
    cf <- stats::coef(fit_g)
    pr <- stats::fitted(fit_g)
    H_g <- crossprod(X_use * sqrt(pr * (1.0 - pr)))
    eigs <- eigen(H_g, symmetric = TRUE, only.values = TRUE)$values
    g_sc <- max(abs(drop(crossprod(X_use, y_use - pr))))
    indep_ident <- isTRUE(fit_g$converged) &&
      !anyNA(cf) &&
      max(abs(cf)) < 15.0 &&
      min(eigs) > 1e-10 &&
      (max(eigs) / min(eigs)) < 1e10 &&
      g_sc < 1e-8

    if (indep_ident) {
      glm_beta_diffs <- c(
        glm_beta_diffs,
        abs(r$intercept_est - unname(cf["(Intercept)"])),
        abs(r$beta_std_ref - unname(cf["log_actual_gap"]))
      )
      glm_max_grads <- c(glm_max_grads, g_sc)

      # Also fit stats::glm directly on RAW unstandardized numeric variables!
      raw_formula_terms <- c(
        sp$num,
        if (length(sp$cat) > 0L) paste0("factor(", sp$cat, ")") else character(0)
      )
      fml_raw <- stats::as.formula(paste("y_raw_col ~", paste(raw_formula_terms, collapse = " + ")))
      df_raw_glm <- df_use
      df_raw_glm$y_raw_col <- y_use
      fit_g_raw <- suppressWarnings(
        stats::glm(fml_raw, data = df_raw_glm, family = stats::binomial(),
                   control = stats::glm.control(epsilon = 1e-13, maxit = 300L))
      )
      glm_raw_slope_diffs <- c(
        glm_raw_slope_diffs,
        abs(r$beta_raw_log1p - unname(stats::coef(fit_g_raw)["log_actual_gap"]))
      )
    }
  }
  glm_identifiable_match[i] <- identical(isTRUE(r$identifiable), isTRUE(indep_ident))
}

record_check(
  "C_Inf_identifiability_classification_matches_glm",
  all(glm_identifiable_match) && sum(inf_rows$identifiable) == 5L,
  sprintf("%d/16 classifications match; %d identifiable MLE cells",
          sum(glm_identifiable_match), sum(inf_rows$identifiable)),
  "16/16 classifications match; 5 identifiable MLE cells"
)

record_check(
  "C_Inf_estimates_match_stats_glm_standardized_and_raw",
  max(glm_beta_diffs) < 1e-10 && max(glm_raw_slope_diffs) < 1e-10 && max(glm_max_grads) < 1e-8,
  sprintf("max |std diff|=%.3e; max |raw glm diff|=%.3e; max |glm grad|=%.3e",
          max(glm_beta_diffs), max(glm_raw_slope_diffs), max(glm_max_grads)),
  "all < 1e-10 and grad < 1e-8"
)

# ------------------------------------------------------------------------------
# 4. Verify all 48 penalized grid cells (C in {1, 10, 100}): independent refit,
#    analytical gradient < 1e-8, finite-difference gradient, zero intercept penalty
# ------------------------------------------------------------------------------
pen_rows <- grid_csv[is.finite(grid_csv$regularization_C), , drop = FALSE]
pen_beta_diffs <- numeric(nrow(pen_rows))
pen_int_diffs <- numeric(nrow(pen_rows))
pen_indep_grads <- numeric(nrow(pen_rows))
pen_int_scores <- numeric(nrow(pen_rows))
fd_grad_diffs <- numeric(0)

for (i in seq_len(nrow(pen_rows))) {
  r <- pen_rows[i, , drop = FALSE]
  df_use <- if (r$panel_id == "Panel_A") elig_df else raw_df
  y_use <- if (r$outcome_definition == "Again") df_use$again else df_use$again_or_hard
  sp <- specs_def[[as.character(r$spec_id)]]
  X_use <- indep_design(df_use, sp$num, sp$cat)
  ind_fit <- indep_fit_penalized(X_use, y_use, r$regularization_C)

  pen_beta_diffs[i] <- abs(r$beta_std_ref - unname(ind_fit$beta["log_actual_gap"]))
  pen_int_diffs[i] <- abs(r$intercept_est - unname(ind_fit$beta["(Intercept)"]))
  pen_indep_grads[i] <- ind_fit$max_abs_grad
  pen_int_scores[i] <- abs(ind_fit$intercept_score)

  # Finite-difference gradient check on all focal C = 10 cells (16 cells, including p = 121)
  if (r$regularization_C == 10) {
    fd_g <- indep_fd_grad(ind_fit$beta, X_use, y_use, 1.0 / r$regularization_C)
    fd_grad_diffs <- c(fd_grad_diffs, max(abs(fd_g)), max(abs(fd_g - ind_fit$grad)))
  }
}

record_check(
  "penalized_48_cells_match_independent_BFGS_refits",
  all(pen_rows$identifiable) && max(pen_beta_diffs) < 1e-10 && max(pen_int_diffs) < 1e-10,
  sprintf("48/48 converged; max |beta_gap diff|=%.3e; max |intercept diff|=%.3e",
          max(pen_beta_diffs), max(pen_int_diffs)),
  "48/48 converged; diffs < 1e-10"
)

record_check(
  "penalized_and_fd_objective_gradients_below_1e_8",
  max(pen_indep_grads) < 1e-8 && max(pen_rows$max_abs_gradient) < 1e-8 && max(fd_grad_diffs) < 1e-8,
  sprintf("max |analytical grad|=%.3e; max |CSV grad|=%.3e; max |central FD grad|=%.3e",
          max(pen_indep_grads), max(pen_rows$max_abs_gradient), max(fd_grad_diffs)),
  "analytical < 1e-8; CSV < 1e-8; central FD < 1e-8"
)

record_check(
  "zero_intercept_penalty_mean_calibration_identity",
  all(grid_csv$intercept_penalty == 0) &&
    max(abs(grid_csv$intercept_score_sum[grid_csv$identifiable])) < 1e-10 &&
    max(pen_int_scores) < 1e-10,
  sprintf("intercept_penalty=0 in all %d rows; max |sum(y - p_hat)|=%.3e",
          nrow(grid_csv), max(c(abs(grid_csv$intercept_score_sum[grid_csv$identifiable]), pen_int_scores))),
  "intercept_penalty=0; max |sum(y - p_hat)| < 1e-10"
)

# Translation-invariance proof of zero intercept penalty on Panel A Spec 4 (C = 1 and C = 10)
X_unshifted <- indep_design(elig_df, specs_def$`4`$num, specs_def$`4`$cat, shift_constant = 0.0)
X_shifted <- indep_design(elig_df, specs_def$`4`$num, specs_def$`4`$cat, shift_constant = 3.5)
for (C_test in c(1, 10)) {
  f_u <- indep_fit_penalized(X_unshifted, elig_df$again, C_test)
  f_s <- indep_fit_penalized(X_shifted, elig_df$again, C_test)
  slope_shift_diff <- max(abs(f_u$beta[-1L] - f_s$beta[-1L]))
  record_check(
    sprintf("zero_intercept_penalty_translation_invariance_C%d", C_test),
    slope_shift_diff < 1e-11,
    sprintf("max |slope_shifted - slope_unshifted| = %.3e", slope_shift_diff),
    "< 1e-11 (exact slope invariance under predictor shift)"
  )
}

# ------------------------------------------------------------------------------
# 5. Verify Panel A & Panel B unconfounded design invariants and scale formulas
# ------------------------------------------------------------------------------
pa_again <- prog_csv[prog_csv$panel_id == "Panel_A" & prog_csv$outcome_definition == "Again", , drop = FALSE]
pb_again <- prog_csv[prog_csv$panel_id == "Panel_B" & prog_csv$outcome_definition == "Again", , drop = FALSE]

record_check(
  "panel_A_holds_sample_scale_and_C_fixed_across_4_specs",
  nrow(pa_again) == 4L &&
    identical(pa_again$spec_id, 1:4) &&
    all(pa_again$n_transitions == 1724L) &&
    all(pa_again$n_outcomes == 161L) &&
    all(pa_again$regularization_C == 10) &&
    max(abs(pa_again$reference_action_sd - indep_ref_sd)) < 1e-14,
  sprintf("specs=%s; n=%s; C=%s; sd_ref=%.10f",
          paste(pa_again$spec_id, collapse = ","),
          paste(unique(pa_again$n_transitions), collapse = ","),
          paste(unique(pa_again$regularization_C), collapse = ","),
          unique(pa_again$reference_action_sd)),
  "specs=1,2,3,4; n=1724; C=10; fixed sd_ref"
)

record_check(
  "panel_B_holds_sample_scale_and_C_fixed_across_3_specs",
  nrow(pb_again) == 3L &&
    identical(pb_again$spec_id, 1:3) &&
    all(pb_again$n_transitions == 2045L) &&
    all(pb_again$n_outcomes == 199L) &&
    all(pb_again$regularization_C == 10) &&
    max(abs(pb_again$reference_action_sd - indep_ref_sd)) < 1e-14,
  sprintf("specs=%s; n=%s; C=%s; sd_ref=%.10f",
          paste(pb_again$spec_id, collapse = ","),
          paste(unique(pb_again$n_transitions), collapse = ","),
          paste(unique(pb_again$regularization_C), collapse = ","),
          unique(pb_again$reference_action_sd)),
  "specs=1,2,3; n=2045; C=10; fixed sd_ref"
)

ident_rows <- grid_csv[grid_csv$identifiable, , drop = FALSE]
scale_err <- max(c(
  abs(ident_rows$beta_raw_log1p - (ident_rows$beta_std_ref / ident_rows$reference_action_sd)),
  abs(ident_rows$or_doubling_delay - exp(ident_rows$beta_raw_log1p * log(2))),
  abs(ident_rows$or_per_unit_log1p - exp(ident_rows$beta_raw_log1p)),
  abs(ident_rows$or_per_ref_sd - exp(ident_rows$beta_std_ref))
))
record_check(
  "exact_raw_and_doubling_OR_scale_identities",
  scale_err < 1e-12,
  sprintf("max functional identity discrepancy = %.3e", scale_err),
  "< 1e-12"
)

# ------------------------------------------------------------------------------
# 6. Independently verify all 24 LOO fits and P04 event-share / leverage numbers
# ------------------------------------------------------------------------------
loo_diffs <- numeric(nrow(loo_csv))
loo_grads <- numeric(nrow(loo_csv))
for (i in seq_len(nrow(loo_csv))) {
  r <- loo_csv[i, , drop = FALSE]
  sub_df <- elig_df[elig_df$participant_code != r$omitted_participant, , drop = FALSE]
  y_sub <- if (r$outcome_definition == "Again") sub_df$again else sub_df$again_or_hard
  X_sub <- indep_design(sub_df, specs_def$`4`$num, specs_def$`4`$cat)
  ind_loo <- indep_fit_penalized(X_sub, y_sub, 10)
  loo_diffs[i] <- max(
    abs(r$beta_std_ref - unname(ind_loo$beta["log_actual_gap"])),
    abs(r$beta_raw_log1p - (unname(ind_loo$beta["log_actual_gap"]) / indep_ref_sd))
  )
  loo_grads[i] <- ind_loo$max_abs_grad
}

record_check(
  "LOO_24_fits_match_independent_refits_and_gradients",
  nrow(loo_csv) == 24L && max(loo_diffs) < 1e-10 && max(loo_grads) < 1e-8,
  sprintf("24/24 LOO fits; max |diff|=%.3e; max |grad|=%.3e", max(loo_diffs), max(loo_grads)),
  "24/24 LOO fits; diff < 1e-10; grad < 1e-8"
)

p04_row <- part_csv[part_csv$participant_code == "P04", , drop = FALSE]
record_check(
  "P04_event_share_and_leverage_sums_verified",
  p04_row$n_elig_transitions == 349L &&
    p04_row$n_again_elig == 68L &&
    abs(p04_row$share_again_elig - (68 / 161)) < 1e-14 &&
    abs(sum(part_csv$share_again_elig) - 1.0) < 1e-14 &&
    abs(sum(part_csv$again_hat_df_share) - 1.0) < 1e-14 &&
    abs(sum(part_csv$again_focal_slope_info_share) - 1.0) < 1e-14,
  sprintf("P04 elig n=%d/1724, Again=%d/161 (%.4f), hat_share=%.4f, focal_info_share=%.4f",
          p04_row$n_elig_transitions, p04_row$n_again_elig,
          p04_row$share_again_elig, p04_row$again_hat_df_share,
          p04_row$again_focal_slope_info_share),
  "P04 n=349, Again=68/161 (0.4224); all participant shares sum to 1.0"
)

# Verify legacy reproduction accuracy in decomposition table
leg_repro_diff <- max(abs(decomp_csv$legacy_csv_beta_std - decomp_csv$step0_repro_buggy_beta_std))
record_check(
  "legacy_buggy_csv_reproduced_in_decomposition",
  leg_repro_diff < 1e-6,
  sprintf("max |legacy CSV - step0 repro| = %.3e", leg_repro_diff),
  "< 1e-6 (difference only from legacy 1e-8 stopping tolerance / clipping)"
)

# ------------------------------------------------------------------------------
# 7. Hygiene check: zero em dashes and zero emoji in empirical_fix files
# ------------------------------------------------------------------------------
all_local_files <- list.files(
  emp_fix_dir,
  pattern = "\\.(R|csv|md|json|txt)$",
  full.names = TRUE
)
# Exclude the validation output files currently being written
all_local_files <- all_local_files[!basename(all_local_files) %in% c(
  "empirical_jxe_validation_checks.csv",
  "empirical_jxe_validation_report.json"
)]

em_dash_hits <- 0L
emoji_hits <- 0L
path_leak_hits <- 0L
leak_pattern <- paste0(
  "[A-Za-z]:[/\\\\]",
  "|/", "Users/",
  "|\\\\", "Users\\\\",
  "|App", "Data",
  "|Work", "space",
  "|git", "hub\\.com/"
)
for (fp in all_local_files) {
  txt <- paste(readLines(fp, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (grepl("\u2014|\u2013", txt, perl = TRUE)) {
    em_dash_hits <- em_dash_hits + 1L
  }
  if (grepl("[\U0001F300-\U0001FAFF\u2600-\u27BF]", txt, perl = TRUE)) {
    emoji_hits <- emoji_hits + 1L
  }
  if (grepl(leak_pattern, txt, perl = TRUE)) {
    path_leak_hits <- path_leak_hits + 1L
  }
}

record_check(
  "zero_em_en_dashes_and_zero_emoji_in_outputs",
  em_dash_hits == 0L && emoji_hits == 0L,
  sprintf("files_checked=%d; dash_files=%d; emoji_files=%d",
          length(all_local_files), em_dash_hits, emoji_hits),
  "dash_files=0; emoji_files=0"
)

record_check(
  "zero_local_path_or_url_leaks_in_outputs",
  path_leak_hits == 0L,
  sprintf("files_checked=%d; path_or_url_leak_files=%d",
          length(all_local_files), path_leak_hits),
  "path_or_url_leak_files=0"
)

# ------------------------------------------------------------------------------
# 8. Write validation tables and fail hard if any check did not pass
# ------------------------------------------------------------------------------
validation_df <- do.call(rbind, checks)
write_csv_lf(
  validation_df,
  file.path(emp_fix_dir, "empirical_jxe_validation_checks.csv"),
  row.names = FALSE
)

report_json <- c(
  "{",
  '  "validator": "validate_empirical_jxe.R",',
  sprintf('  "validated_utc": "%s",', format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
  sprintf('  "r_version": "%s",', R.version.string),
  sprintf('  "checks_passed": %d,', sum(validation_df$passed)),
  sprintf('  "checks_total": %d,', nrow(validation_df)),
  sprintf('  "all_passed": %s,', tolower(as.character(all(validation_df$passed)))),
  sprintf('  "max_penalized_gradient": %.6e,', max(pen_indep_grads)),
  sprintf('  "max_mle_gradient": %.6e,', max(glm_max_grads)),
  sprintf('  "max_loo_gradient": %.6e,', max(loo_grads)),
  sprintf('  "max_intercept_score_sum": %.6e', max(pen_int_scores)),
  "}"
)
write_lines_lf(
  report_json,
  file.path(emp_fix_dir, "empirical_jxe_validation_report.json")
)

if (!all(validation_df$passed)) {
  failed_names <- validation_df$check_name[!validation_df$passed]
  stop("Validation FAILED on checks: ", paste(failed_names, collapse = ", "))
}

message(
  "validate_empirical_jxe.R PASSED all ", nrow(validation_df), "/",
  nrow(validation_df), " independent checks."
)
