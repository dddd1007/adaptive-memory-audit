#!/usr/bin/env Rscript
# ==============================================================================
# analyse_empirical_jxe.R
# Descriptive empirical analysis with a fixed sample, action scale, and ridge penalty for the 12-learner Anki log
#
# Fixes two methodological and numerical flaws in legacy analyse_empirical_case.R:
#   (a) Intercept penalty bug: penalty[1, 1] is strictly set to 0 so (Intercept)
#       is never shrunk toward zero log-odds (p = 0.50) on sparse (~9.3%-9.7%)
#       binary failure data.
#   (b) Confounded progressive sequence: holds sample, covariate reference scale,
#       and L2 regularization (C = 10) constant across progressive specifications
#       in Panel A (n = 1,724 schedule-eligible transitions) and Panel B
#       (n = 2,045 full transitions), reporting both raw log(1 + gap_days)
#       slopes / doubling-delay odds ratios and standardized slopes per fixed
#       reference SD.
#
# Framing boundary: Strictly descriptive specification-sensitivity and logging
# audit on 12 self-selected completers. No confidence intervals, p-values, or
# causal/population claims are produced.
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

output_dir <- resolve_script_dir()
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

readonly_emp_dir <- normalizePath(
  if (dir.exists(file.path(output_dir, "..", "..", "closed_loop_audit", "empirical_workflow"))) file.path(output_dir, "..", "..", "closed_loop_audit", "empirical_workflow") else file.path(output_dir, "..", "empirical_data"),
  winslash = "/", mustWork = TRUE
)
readonly_data_path <- normalizePath(
  file.path(readonly_emp_dir, "data", "analysis_transitions_deidentified.csv"),
  winslash = "/", mustWork = TRUE
)
readonly_legacy_comp_path <- normalizePath(
  file.path(readonly_emp_dir, "outputs", "empirical_model_comparison.csv"),
  winslash = "/", mustWork = TRUE
)
readonly_legacy_loo_path <- normalizePath(
  file.path(readonly_emp_dir, "outputs", "empirical_leave_one_participant_out.csv"),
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

input_sha256_before <- compute_sha256(readonly_data_path)

# ------------------------------------------------------------------------------
# 1. Read-only load and schema/integrity validation of de-identified transitions
# ------------------------------------------------------------------------------
transitions <- utils::read.csv(
  readonly_data_path,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)

required_fields <- c(
  "participant_code", "card_code", "study_day", "daily_review_index",
  "first_ease", "last_ease", "last_scheduled_interval_days",
  "next_gap_days", "next_first_ease", "scheduler_encoding"
)
if (!identical(names(transitions), required_fields)) {
  stop("Unexpected schema in analysis_transitions_deidentified.csv")
}

validate_public_transitions <- function(data) {
  composite_key <- paste(data$participant_code, data$card_code, data$study_day, sep = "|")
  forbidden_pattern <- paste(
    c("name", "email", "phone", "address", "device", "filename", "path",
      "timestamp", "clock", "midnight", "absolute_date", "event_id",
      "original_id", "linkage"),
    collapse = "|"
  )
  again_vec <- as.integer(data$next_first_ease == 1L)
  rows <- list(
    data.frame(
      check = "public_transition_rows_and_fields",
      passed = nrow(data) == 2045L && ncol(data) == 10L,
      observed = sprintf("%d rows; %d fields", nrow(data), ncol(data)),
      expected = "2045 rows; 10 fields",
      stringsAsFactors = FALSE
    ),
    data.frame(
      check = "pseudonymous_participant_and_card_codes",
      passed = all(grepl("^P[0-9]{2}$", data$participant_code)) &&
        all(grepl("^C[0-9]{3}$", data$card_code)) &&
        length(unique(data$participant_code)) == 12L &&
        length(unique(data$card_code)) == 100L,
      observed = sprintf("%d participants; %d cards",
                         length(unique(data$participant_code)),
                         length(unique(data$card_code))),
      expected = "12 participants; 100 cards",
      stringsAsFactors = FALSE
    ),
    data.frame(
      check = "no_direct_identifier_or_timestamp_fields",
      passed = !any(grepl(forbidden_pattern, names(data), ignore.case = TRUE)),
      observed = paste(names(data), collapse = ", "),
      expected = "no forbidden field names",
      stringsAsFactors = FALSE
    ),
    data.frame(
      check = "unique_participant_card_study_day_key",
      passed = !anyDuplicated(composite_key),
      observed = as.character(sum(duplicated(composite_key))),
      expected = "0",
      stringsAsFactors = FALSE
    ),
    data.frame(
      check = "complete_released_fields",
      passed = !anyNA(data),
      observed = as.character(sum(is.na(data))),
      expected = "0",
      stringsAsFactors = FALSE
    ),
    data.frame(
      check = "valid_ratings_and_study_day_range",
      passed = all(data$first_ease %in% 1:4) &&
        all(data$last_ease %in% 1:4) &&
        all(data$next_first_ease %in% 1:4) &&
        all(data$study_day %in% 1:13),
      observed = sprintf("ratings %d..%d; study_day %d..%d",
                         min(c(data$first_ease, data$last_ease, data$next_first_ease)),
                         max(c(data$first_ease, data$last_ease, data$next_first_ease)),
                         min(data$study_day), max(data$study_day)),
      expected = "ratings 1..4; study_day 1..13",
      stringsAsFactors = FALSE
    ),
    data.frame(
      check = "positive_finite_delays",
      passed = all(is.finite(data$last_scheduled_interval_days)) &&
        all(is.finite(data$next_gap_days)) &&
        all(data$last_scheduled_interval_days > 0) &&
        all(data$next_gap_days > 0),
      observed = sprintf("planned %.6f..%.3f; actual %.6f..%.6f",
                         min(data$last_scheduled_interval_days),
                         max(data$last_scheduled_interval_days),
                         min(data$next_gap_days),
                         max(data$next_gap_days)),
      expected = "finite positive values",
      stringsAsFactors = FALSE
    ),
    data.frame(
      check = "again_outcome_count_199",
      passed = sum(again_vec) == 199L,
      observed = as.character(sum(again_vec)),
      expected = "199",
      stringsAsFactors = FALSE
    )
  )
  out <- do.call(rbind, rows)
  if (!all(out$passed)) {
    stop("Public data check failed: ", paste(out$check[!out$passed], collapse = ", "))
  }
  out
}

data_checks <- validate_public_transitions(transitions)
write_csv_lf(
  data_checks,
  file.path(output_dir, "public_data_validation_readonly_check.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 2. Derived analysis variables and fixed common reference standardization
# ------------------------------------------------------------------------------
transitions$again <- as.integer(transitions$next_first_ease == 1L)
transitions$again_or_hard <- as.integer(transitions$next_first_ease <= 2L)
transitions$log_actual_gap <- log1p(transitions$next_gap_days)
transitions$log_planned_gap <- log1p(pmax(transitions$last_scheduled_interval_days, 0))
transitions$log_review_index <- log1p(transitions$daily_review_index)
transitions$current_failure <- as.integer(transitions$first_ease == 1L)

eligible <- transitions[transitions$last_scheduled_interval_days >= 0.5, , drop = FALSE]
if (nrow(eligible) != 1724L || sum(eligible$again) != 161L || sum(eligible$again_or_hard) != 487L) {
  stop("Unexpected schedule-eligible sample counts.")
}

all_numeric_vars <- c(
  "log_actual_gap", "log_planned_gap", "log_review_index",
  "study_day", "current_failure"
)

compute_reference_moments <- function(ref_df, full_df, vars) {
  rows <- lapply(vars, function(v) {
    data.frame(
      variable = v,
      ref_sample = "Panel_A_schedule_eligible_n1724",
      ref_n = nrow(ref_df),
      ref_mean = mean(ref_df[[v]]),
      ref_sd = stats::sd(ref_df[[v]]),
      full_n2045_mean = mean(full_df[[v]]),
      full_n2045_sd = stats::sd(full_df[[v]]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

ref_moments_table <- compute_reference_moments(eligible, transitions, all_numeric_vars)
write_csv_lf(
  ref_moments_table,
  file.path(output_dir, "empirical_reference_scaling.csv"),
  row.names = FALSE
)

ref_means <- stats::setNames(ref_moments_table$ref_mean, ref_moments_table$variable)
ref_sds <- stats::setNames(ref_moments_table$ref_sd, ref_moments_table$variable)
ref_action_sd <- unname(ref_sds["log_actual_gap"])

# Design matrix builder using fixed reference moments (or custom moments for
# legacy decomposition checks). Categorical variables use sorted observed levels
# in `frame`, omitting the first level as reference.
build_design_matrix <- function(frame, numeric_vars, categorical_vars,
                                center_map = ref_means, scale_map = ref_sds) {
  columns <- list(`(Intercept)` = rep(1.0, nrow(frame)))
  for (nm in numeric_vars) {
    x_num <- as.numeric(frame[[nm]])
    m_val <- unname(center_map[nm])
    s_val <- unname(scale_map[nm])
    if (!is.finite(s_val) || s_val <= 0) {
      stop("Invalid reference SD for variable: ", nm)
    }
    columns[[nm]] <- (x_num - m_val) / s_val
  }
  for (nm in categorical_vars) {
    values <- as.character(frame[[nm]])
    levels_sorted <- sort(unique(values))
    if (length(levels_sorted) > 1L) {
      for (lv in levels_sorted[-1L]) {
        columns[[paste0(nm, "_", lv)]] <- as.numeric(values == lv)
      }
    }
  }
  mat <- do.call(cbind, columns)
  storage.mode(mat) <- "double"
  mat
}

# ------------------------------------------------------------------------------
# 3. Fixed ridge_logistic solver (intercept NEVER penalized: penalty[1, 1] <- 0)
# ------------------------------------------------------------------------------
penalized_loglik <- function(x, y, beta, penalty_diag, case_weights) {
  eta <- drop(x %*% beta)
  # Numerically stable log(1 + exp(eta)) without artificial clipping
  log1p_exp <- ifelse(eta > 0, eta + log1p(exp(-eta)), log1p(exp(eta)))
  ll <- sum(case_weights * (y * eta - log1p_exp))
  pen_term <- 0.5 * sum(penalty_diag * (beta^2))
  ll - pen_term
}

ridge_logistic <- function(x, y, case_weights = NULL, C = 10,
                           penalize_intercept = FALSE,
                           max_iter = 200L, tolerance = 1e-12,
                           mle_max_abs_beta = 15.0,
                           mle_max_cond = 1e10) {
  if (is.null(case_weights)) case_weights <- rep(1.0, length(y))
  keep <- is.finite(case_weights) & (case_weights > 0)
  x <- x[keep, , drop = FALSE]
  y <- as.numeric(y[keep])
  case_weights <- as.numeric(case_weights[keep])
  p_dim <- ncol(x)
  qr_rank <- qr(x, tol = 1e-10)$rank

  if (length(unique(y)) < 2L) {
    return(list(
      beta = rep(NA_real_, p_dim),
      converged = FALSE,
      identifiable = FALSE,
      status = "degenerate_outcome",
      iterations = 0L,
      max_abs_gradient = NA_real_,
      intercept_score_sum = NA_real_,
      min_info_eigenvalue = NA_real_,
      info_condition_number = NA_real_,
      effective_df = NA_real_,
      design_rank = qr_rank,
      penalty_intercept = if (penalize_intercept) 1 / C else 0.0
    ))
  }

  is_unpenalized <- is.infinite(C)
  lambda <- if (is_unpenalized) 0.0 else (1.0 / C)
  if (!is.finite(lambda) || lambda < 0) {
    stop("C must be positive finite or Inf.")
  }

  penalty_diag <- rep(lambda, p_dim)
  if (!penalize_intercept) {
    penalty_diag[1L] <- 0.0
  }
  penalty_mat <- diag(penalty_diag, nrow = p_dim, ncol = p_dim)

  # For unpenalized MLE (C = Inf), full column rank is strictly required
  if (is_unpenalized && qr_rank < p_dim) {
    return(list(
      beta = rep(NA_real_, p_dim),
      converged = FALSE,
      identifiable = FALSE,
      status = "rank_deficient_at_C_Inf",
      iterations = 0L,
      max_abs_gradient = NA_real_,
      intercept_score_sum = NA_real_,
      min_info_eigenvalue = 0.0,
      info_condition_number = Inf,
      effective_df = NA_real_,
      design_rank = qr_rank,
      penalty_intercept = penalty_diag[1L]
    ))
  }

  beta <- rep(0.0, p_dim)
  if (!penalize_intercept) {
    y_bar <- sum(case_weights * y) / sum(case_weights)
    if (y_bar > 0 && y_bar < 1) {
      beta[1L] <- stats::qlogis(y_bar)
    }
  }

  converged <- FALSE
  separated <- FALSE
  iter_used <- 0L

  for (iteration in seq_len(max_iter)) {
    iter_used <- iteration
    eta <- drop(x %*% beta)
    prob <- stats::plogis(eta)
    grad <- drop(crossprod(x, case_weights * (y - prob))) - penalty_diag * beta
    if (max(abs(grad)) < tolerance) {
      converged <- TRUE
      break
    }

    w_obs <- case_weights * prob * (1.0 - prob)
    wx <- x * sqrt(w_obs)
    info_mat <- crossprod(wx) + penalty_mat

    step <- tryCatch(
      drop(solve(info_mat, grad)),
      error = function(e) rep(NA_real_, p_dim)
    )
    if (any(!is.finite(step))) {
      separated <- TRUE
      break
    }

    cur_obj <- penalized_loglik(x, y, beta, penalty_diag, case_weights)
    directional_deriv <- sum(grad * step)
    step_scale <- 1.0
    accepted <- FALSE

    while (step_scale >= 1e-12) {
      candidate <- beta + step_scale * step
      if (all(is.finite(candidate))) {
        cand_obj <- penalized_loglik(x, y, candidate, penalty_diag, case_weights)
        if (is.finite(cand_obj) &&
            (cand_obj >= cur_obj + 1e-4 * step_scale * directional_deriv - 1e-12)) {
          beta <- candidate
          accepted <- TRUE
          break
        }
      }
      step_scale <- step_scale * 0.5
    }

    if (!accepted) {
      break
    }

    # Detect runaway separation at C = Inf early
    if (is_unpenalized && max(abs(beta)) > 35.0) {
      separated <- TRUE
      break
    }

    eta_new <- drop(x %*% beta)
    prob_new <- stats::plogis(eta_new)
    grad_new <- drop(crossprod(x, case_weights * (y - prob_new))) - penalty_diag * beta
    if (max(abs(grad_new)) < tolerance) {
      converged <- TRUE
      break
    }
  }

  eta <- drop(x %*% beta)
  prob <- stats::plogis(eta)
  grad <- drop(crossprod(x, case_weights * (y - prob))) - penalty_diag * beta
  max_grad <- max(abs(grad))
  intercept_score <- sum(case_weights * (y - prob))

  w_obs <- case_weights * prob * (1.0 - prob)
  wx <- x * sqrt(w_obs)
  info_mat <- crossprod(wx) + penalty_mat
  eig_vals <- tryCatch(
    eigen(info_mat, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) rep(NA_real_, p_dim)
  )
  min_eig <- if (all(is.finite(eig_vals))) min(eig_vals) else NA_real_
  max_eig <- if (all(is.finite(eig_vals))) max(eig_vals) else NA_real_
  cond_num <- if (is.finite(min_eig) && min_eig > 0) (max_eig / min_eig) else Inf

  # Certification of identifiability
  if (is_unpenalized) {
    identifiable <- isTRUE(converged) &&
      !separated &&
      is.finite(max_grad) && (max_grad < 1e-8) &&
      all(is.finite(beta)) && (max(abs(beta)) < mle_max_abs_beta) &&
      is.finite(min_eig) && (min_eig > 1e-10) &&
      is.finite(cond_num) && (cond_num < mle_max_cond)
    status <- if (identifiable) {
      "identifiable_mle"
    } else {
      "quasi_complete_separation_at_C_Inf"
    }
  } else {
    identifiable <- isTRUE(converged) &&
      is.finite(max_grad) && (max_grad < 1e-8) &&
      all(is.finite(beta)) &&
      is.finite(min_eig) && (min_eig > 0)
    status <- if (identifiable) "converged_penalized" else "failed_penalized"
  }

  eff_df <- NA_real_
  if (identifiable) {
    info_inv <- solve(info_mat)
    eff_df <- sum(rowSums((wx %*% info_inv) * wx))
    names(beta) <- colnames(x)
  } else {
    beta <- stats::setNames(rep(NA_real_, p_dim), colnames(x))
  }

  list(
    beta = beta,
    converged = identifiable,
    identifiable = identifiable,
    status = status,
    iterations = iter_used,
    max_abs_gradient = if (identifiable) max_grad else NA_real_,
    intercept_score_sum = if (identifiable) intercept_score else NA_real_,
    min_info_eigenvalue = min_eig,
    info_condition_number = cond_num,
    effective_df = eff_df,
    design_rank = qr_rank,
    penalty_intercept = penalty_diag[1L],
    fitted_prob = if (identifiable) prob else rep(NA_real_, nrow(x)),
    working_weight = if (identifiable) w_obs else rep(NA_real_, nrow(x)),
    info_matrix = if (identifiable) info_mat else NULL
  )
}

# Zero-event cell counter for separation diagnostics
count_boundary_levels <- function(values, y) {
  tab <- tapply(y, as.character(values), function(v) c(sum0 = sum(v == 0), sum1 = sum(v == 1)))
  mat <- do.call(rbind, tab)
  sum(mat[, "sum0"] == 0 | mat[, "sum1"] == 0)
}

# ------------------------------------------------------------------------------
# 4. Specification definitions and Panel A / Panel B / Full Sensitivity Grid
# ------------------------------------------------------------------------------
specifications <- list(
  list(
    spec_id = 1L,
    spec_code = "Spec_1_delay_only",
    spec_label = "(1) Enacted delay only",
    numeric = c("log_actual_gap"),
    categorical = character(0)
  ),
  list(
    spec_id = 2L,
    spec_code = "Spec_2_history_learner",
    spec_label = "(2) + Observed history and learner indicators",
    numeric = c("log_actual_gap", "log_review_index", "study_day", "current_failure"),
    categorical = c("last_ease", "participant_code")
  ),
  list(
    spec_id = 3L,
    spec_code = "Spec_3_item_scheduler",
    spec_label = "(3) + Item and scheduler-encoding indicators",
    numeric = c("log_actual_gap", "log_review_index", "study_day", "current_failure"),
    categorical = c("last_ease", "participant_code", "card_code", "scheduler_encoding")
  ),
  list(
    spec_id = 4L,
    spec_code = "Spec_4_planned_delay",
    spec_label = "(4) + Logged planned delay",
    numeric = c("log_actual_gap", "log_planned_gap", "log_review_index", "study_day", "current_failure"),
    categorical = c("last_ease", "participant_code", "card_code", "scheduler_encoding")
  )
)

outcomes_map <- list(
  list(label = "Again", col = "again"),
  list(label = "Again or Hard", col = "again_or_hard")
)

panels_map <- list(
  list(
    panel_id = "Panel_A",
    panel_label = "Panel A: Schedule-eligible (planned >= 0.5d)",
    threshold_days = 0.5,
    data = eligible,
    progressive_specs = c(1L, 2L, 3L, 4L)
  ),
  list(
    panel_id = "Panel_B",
    panel_label = "Panel B: Full positive-gap transitions (planned > 0d)",
    threshold_days = 0.0,
    data = transitions,
    progressive_specs = c(1L, 2L, 3L)
  )
)

fit_cell_row <- function(panel_info, outcome_info, spec_info, C_val) {
  df <- panel_info$data
  y <- as.numeric(df[[outcome_info$col]])
  x <- build_design_matrix(df, spec_info$numeric, spec_info$categorical,
                           center_map = ref_means, scale_map = ref_sds)
  fit <- ridge_logistic(x, y, C = C_val, penalize_intercept = FALSE)

  focal_idx <- match("log_actual_gap", colnames(x))
  b_std <- unname(fit$beta[focal_idx])
  b_int <- unname(fit$beta[1L])
  b_raw <- if (is.finite(b_std)) (b_std / ref_action_sd) else NA_real_

  n_sep_learners <- if ("participant_code" %in% spec_info$categorical) {
    count_boundary_levels(df$participant_code, y)
  } else {
    0L
  }
  n_sep_cards <- if ("card_code" %in% spec_info$categorical) {
    count_boundary_levels(df$card_code, y)
  } else {
    0L
  }

  data.frame(
    panel_id = panel_info$panel_id,
    panel_label = panel_info$panel_label,
    planned_interval_threshold_days = panel_info$threshold_days,
    outcome_definition = outcome_info$label,
    spec_id = spec_info$spec_id,
    spec_code = spec_info$spec_code,
    spec_label = spec_info$spec_label,
    regularization_C = C_val,
    lambda_ridge = if (is.infinite(C_val)) 0.0 else (1.0 / C_val),
    intercept_penalty = fit$penalty_intercept,
    n_transitions = nrow(df),
    n_outcomes = as.integer(sum(y)),
    outcome_rate = mean(y),
    n_parameters = ncol(x),
    design_rank = fit$design_rank,
    rank_deficiency = ncol(x) - fit$design_rank,
    n_boundary_learners = as.integer(n_sep_learners),
    n_boundary_cards = as.integer(n_sep_cards),
    identifiable = fit$identifiable,
    status = fit$status,
    reference_action_sd = ref_action_sd,
    intercept_est = b_int,
    beta_raw_log1p = b_raw,
    or_doubling_delay = if (is.finite(b_raw)) exp(b_raw * log(2)) else NA_real_,
    or_per_unit_log1p = if (is.finite(b_raw)) exp(b_raw) else NA_real_,
    beta_std_ref = b_std,
    or_per_ref_sd = if (is.finite(b_std)) exp(b_std) else NA_real_,
    effective_df = fit$effective_df,
    iterations = fit$iterations,
    max_abs_gradient = fit$max_abs_gradient,
    intercept_score_sum = fit$intercept_score_sum,
    min_info_eigenvalue = fit$min_info_eigenvalue,
    info_condition_number = fit$info_condition_number,
    stringsAsFactors = FALSE
  )
}

C_grid <- c(1, 10, 100, Inf)
grid_rows <- list()
idx_g <- 0L
for (p_info in panels_map) {
  for (o_info in outcomes_map) {
    for (s_info in specifications) {
      for (c_val in C_grid) {
        idx_g <- idx_g + 1L
        grid_rows[[idx_g]] <- fit_cell_row(p_info, o_info, s_info, c_val)
      }
    }
  }
}
sensitivity_grid <- do.call(rbind, grid_rows)
write_csv_lf(
  sensitivity_grid,
  file.path(output_dir, "empirical_sensitivity_grid.csv"),
  row.names = FALSE
)

# Extract the clean focal progressive table (C = 10; Panel A specs 1-4 and
# Panel B specs 1-3, for both Again and Again or Hard)
prog_keep <- (sensitivity_grid$regularization_C == 10) & (
  (sensitivity_grid$panel_id == "Panel_A" & sensitivity_grid$spec_id %in% 1:4) |
    (sensitivity_grid$panel_id == "Panel_B" & sensitivity_grid$spec_id %in% 1:3)
)
progressive_table <- sensitivity_grid[prog_keep, , drop = FALSE]
progressive_table <- progressive_table[order(
  match(progressive_table$outcome_definition, c("Again", "Again or Hard")),
  match(progressive_table$panel_id, c("Panel_A", "Panel_B")),
  progressive_table$spec_id
), , drop = FALSE]
row.names(progressive_table) <- NULL
write_csv_lf(
  progressive_table,
  file.path(output_dir, "empirical_progressive_specifications.csv"),
  row.names = FALSE
)

# Threshold equivalence check across {0, 0.25, 0.50, 1.00} days (Spec 4, C = 10)
threshold_values <- c(0, 0.25, 0.50, 1.00)
thresh_rows <- list()
for (th in threshold_values) {
  sub_df <- transitions[transitions$last_scheduled_interval_days >= th, , drop = FALSE]
  for (o_info in outcomes_map) {
    y_th <- as.numeric(sub_df[[o_info$col]])
    x_th <- build_design_matrix(sub_df, specifications[[4L]]$numeric,
                                specifications[[4L]]$categorical,
                                center_map = ref_means, scale_map = ref_sds)
    fit_th <- ridge_logistic(x_th, y_th, C = 10, penalize_intercept = FALSE)
    b_std <- unname(fit_th$beta[match("log_actual_gap", colnames(x_th))])
    b_raw <- b_std / ref_action_sd
    thresh_rows[[length(thresh_rows) + 1L]] <- data.frame(
      planned_interval_threshold_days = th,
      outcome_definition = o_info$label,
      regularization_C = 10,
      n_transitions = nrow(sub_df),
      n_outcomes = as.integer(sum(y_th)),
      beta_raw_log1p = b_raw,
      or_doubling_delay = exp(b_raw * log(2)),
      beta_std_ref = b_std,
      or_per_ref_sd = exp(b_std),
      max_abs_gradient = fit_th$max_abs_gradient,
      stringsAsFactors = FALSE
    )
  }
}
threshold_table <- do.call(rbind, thresh_rows)
write_csv_lf(
  threshold_table,
  file.path(output_dir, "empirical_threshold_equivalence_check.csv"),
  row.names = FALSE
)

# Collinearity sensitivity check: Specs 3 and 4 with vs without participant-invariant
# scheduler_encoding indicators under finite C in {1, 10, 100}
collin_rows <- list()
for (p_info in panels_map) {
  df <- p_info$data
  for (s_id in c(3L, 4L)) {
    sp_with <- specifications[[s_id]]
    cat_without <- setdiff(sp_with$categorical, "scheduler_encoding")
    for (c_val in c(1, 10, 100)) {
      x_w <- build_design_matrix(df, sp_with$numeric, sp_with$categorical)
      x_wo <- build_design_matrix(df, sp_with$numeric, cat_without)
      f_w <- ridge_logistic(x_w, df$again, C = c_val, penalize_intercept = FALSE)
      f_wo <- ridge_logistic(x_wo, df$again, C = c_val, penalize_intercept = FALSE)
      bw <- unname(f_w$beta["log_actual_gap"])
      bwo <- unname(f_wo$beta["log_actual_gap"])
      collin_rows[[length(collin_rows) + 1L]] <- data.frame(
        panel_id = p_info$panel_id,
        spec_id = s_id,
        regularization_C = c_val,
        ncol_with_scheduler = ncol(x_w),
        rank_with_scheduler = f_w$design_rank,
        ncol_without_scheduler = ncol(x_wo),
        rank_without_scheduler = f_wo$design_rank,
        beta_std_with_scheduler = bw,
        beta_std_without_scheduler = bwo,
        abs_diff_beta_std = abs(bw - bwo),
        or_std_with_scheduler = exp(bw),
        or_std_without_scheduler = exp(bwo),
        stringsAsFactors = FALSE
      )
    }
  }
}
collinearity_check_table <- do.call(rbind, collin_rows)
write_csv_lf(
  collinearity_check_table,
  file.path(output_dir, "empirical_collinearity_check.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 5. Exact Step-by-Step Decomposition: Legacy Buggy Table vs Fixed Unconfounded
# ------------------------------------------------------------------------------
legacy_comp <- utils::read.csv(readonly_legacy_comp_path, stringsAsFactors = FALSE)

compute_within_moments <- function(df, vars) {
  list(
    means = stats::setNames(vapply(vars, function(v) mean(df[[v]]), numeric(1)), vars),
    sds = stats::setNames(vapply(vars, function(v) stats::sd(df[[v]]), numeric(1)), vars)
  )
}
full_moments <- compute_within_moments(transitions, all_numeric_vars)
elig_moments <- list(means = ref_means, sds = ref_sds)

legacy_configs <- list(
  list(legacy_model = "Naive gap-only", spec = specifications[[1L]],
       legacy_df = transitions, legacy_moments = full_moments, legacy_C = 100),
  list(legacy_model = "Observed-history adjusted", spec = specifications[[2L]],
       legacy_df = transitions, legacy_moments = full_moments, legacy_C = 100),
  list(legacy_model = "Crossed learner-item adjusted", spec = specifications[[3L]],
       legacy_df = transitions, legacy_moments = full_moments, legacy_C = 10),
  list(legacy_model = "Schedule-conditioned deviation", spec = specifications[[4L]],
       legacy_df = eligible, legacy_moments = elig_moments, legacy_C = 10)
)

decomp_rows <- list()
for (cfg in legacy_configs) {
  sp <- cfg$spec
  leg_row <- legacy_comp[legacy_comp$model == cfg$legacy_model, , drop = FALSE]

  # Step 0: Reproduce legacy penalized-intercept fit
  x_s0 <- build_design_matrix(cfg$legacy_df, sp$numeric, sp$categorical,
                              cfg$legacy_moments$means, cfg$legacy_moments$sds)
  f_s0 <- ridge_logistic(x_s0, cfg$legacy_df$again, C = cfg$legacy_C, penalize_intercept = TRUE)

  # Step 1: Fix intercept penalty ONLY (penalty[1,1] <- 0), keep legacy n, SD, C
  f_s1 <- ridge_logistic(x_s0, cfg$legacy_df$again, C = cfg$legacy_C, penalize_intercept = FALSE)

  # Step 2: Also fix C = 10 across all specs (keep legacy n, legacy within-sample SD)
  f_s2 <- ridge_logistic(x_s0, cfg$legacy_df$again, C = 10, penalize_intercept = FALSE)

  # Step 3: Also fix common reference SD = sd_elig (keep legacy n)
  x_s3 <- build_design_matrix(cfg$legacy_df, sp$numeric, sp$categorical,
                              elig_moments$means, elig_moments$sds)
  f_s3 <- ridge_logistic(x_s3, cfg$legacy_df$again, C = 10, penalize_intercept = FALSE)

  # Step 4: Unconfounded Panel A (fix sample n = 1,724, C = 10, SD = sd_elig, penalty[1,1] = 0)
  x_s4 <- build_design_matrix(eligible, sp$numeric, sp$categorical,
                              elig_moments$means, elig_moments$sds)
  f_s4 <- ridge_logistic(x_s4, eligible$again, C = 10, penalize_intercept = FALSE)

  b0 <- unname(f_s0$beta["log_actual_gap"])
  b1 <- unname(f_s1$beta["log_actual_gap"])
  b2 <- unname(f_s2$beta["log_actual_gap"])
  b3 <- unname(f_s3$beta["log_actual_gap"])
  b4 <- unname(f_s4$beta["log_actual_gap"])

  decomp_rows[[length(decomp_rows) + 1L]] <- data.frame(
    spec_id = sp$spec_id,
    legacy_model_name = cfg$legacy_model,
    spec_label = sp$spec_label,
    legacy_n = nrow(cfg$legacy_df),
    legacy_C = cfg$legacy_C,
    legacy_action_sd = unname(cfg$legacy_moments$sds["log_actual_gap"]),
    legacy_csv_beta_std = leg_row$log_odds_coefficient,
    legacy_csv_or_std = leg_row$odds_ratio,
    step0_repro_buggy_intercept = unname(f_s0$beta[1L]),
    step0_repro_buggy_beta_std = b0,
    step1_unpen_int_intercept = unname(f_s1$beta[1L]),
    step1_unpen_int_beta_std = b1,
    step2_fix_C10_beta_std = b2,
    step3_fix_refSD_beta_std = b3,
    step4_panelA_n1724_beta_std = b4,
    step4_panelA_or_std = exp(b4),
    step4_panelA_beta_raw = b4 / ref_action_sd,
    step4_panelA_or_doubling = exp((b4 / ref_action_sd) * log(2)),
    delta_intercept_from_bug_fix = unname(f_s1$beta[1L] - f_s0$beta[1L]),
    delta_beta_from_bug_fix = b1 - b0,
    delta_beta_from_C10 = b2 - b1,
    delta_beta_from_refSD = b3 - b2,
    delta_beta_from_sample_n1724 = b4 - b3,
    total_delta_beta_std = b4 - leg_row$log_odds_coefficient,
    stringsAsFactors = FALSE
  )
}
decomposition_table <- do.call(rbind, decomp_rows)
write_csv_lf(
  decomposition_table,
  file.path(output_dir, "empirical_legacy_vs_fixed_decomposition.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 6. Leave-One-Participant-Out (P01-P12) & P04 Event-Share / Leverage Diagnostics
# ------------------------------------------------------------------------------
legacy_loo <- utils::read.csv(readonly_legacy_loo_path, stringsAsFactors = FALSE)
participants_sorted <- sort(unique(as.character(eligible$participant_code)))

# Full 12-learner baseline fits for Panel A Spec 4 (C = 10) on Again and Again or Hard
x_elig_s4 <- build_design_matrix(eligible, specifications[[4L]]$numeric,
                                 specifications[[4L]]$categorical,
                                 center_map = ref_means, scale_map = ref_sds)
fit_s4_again <- ridge_logistic(x_elig_s4, eligible$again, C = 10, penalize_intercept = FALSE)
fit_s4_hard <- ridge_logistic(x_elig_s4, eligible$again_or_hard, C = 10, penalize_intercept = FALSE)

compute_leverage_shares <- function(x_mat, fit_obj, C_val) {
  w <- fit_obj$working_weight
  wx <- x_mat * sqrt(w)
  info_inv <- solve(fit_obj$info_matrix)
  h_ii <- rowSums((wx %*% info_inv) * wx)

  focal_idx <- match("log_actual_gap", colnames(x_mat))
  p_dim <- ncol(x_mat)
  pen_diag <- rep(1.0 / C_val, p_dim)
  pen_diag[1L] <- 0.0
  wx_other <- wx[, -focal_idx, drop = FALSE]
  pen_other <- diag(pen_diag[-focal_idx], nrow = p_dim - 1L, ncol = p_dim - 1L)
  wx_focal <- wx[, focal_idx]
  proj_focal <- drop(wx_other %*% solve(crossprod(wx_other) + pen_other, crossprod(wx_other, wx_focal)))
  r_tilde <- wx_focal - proj_focal

  list(w = w, h_ii = h_ii, focal_sq = r_tilde^2)
}

lev_again <- compute_leverage_shares(x_elig_s4, fit_s4_again, 10)
lev_hard <- compute_leverage_shares(x_elig_s4, fit_s4_hard, 10)

loo_rows <- list()
for (o_info in outcomes_map) {
  fit_base <- if (o_info$label == "Again") fit_s4_again else fit_s4_hard
  b_base_std <- unname(fit_base$beta["log_actual_gap"])
  b_base_raw <- b_base_std / ref_action_sd
  y_all <- eligible[[o_info$col]]

  for (omitted in participants_sorted) {
    keep_mask <- eligible$participant_code != omitted
    sub_df <- eligible[keep_mask, , drop = FALSE]
    y_sub <- as.numeric(sub_df[[o_info$col]])
    # Hold reference center and SD strictly fixed to Panel A (n = 1,724)
    x_sub <- build_design_matrix(sub_df, specifications[[4L]]$numeric,
                                 specifications[[4L]]$categorical,
                                 center_map = ref_means, scale_map = ref_sds)
    fit_sub <- ridge_logistic(x_sub, y_sub, C = 10, penalize_intercept = FALSE)
    b_std <- unname(fit_sub$beta["log_actual_gap"])
    b_raw <- b_std / ref_action_sd

    leg_match <- legacy_loo[
      legacy_loo$outcome_definition == o_info$label &
        legacy_loo$omitted_participant == omitted, , drop = FALSE
    ]

    loo_rows[[length(loo_rows) + 1L]] <- data.frame(
      planned_interval_threshold_days = 0.5,
      outcome_definition = o_info$label,
      regularization_C = 10,
      intercept_penalty = 0.0,
      reference_action_sd = ref_action_sd,
      omitted_participant = omitted,
      n_transitions_retained = nrow(sub_df),
      n_transitions_omitted = nrow(eligible) - nrow(sub_df),
      n_outcomes_retained = as.integer(sum(y_sub)),
      n_outcomes_omitted = as.integer(sum(y_all) - sum(y_sub)),
      omitted_event_share = (sum(y_all) - sum(y_sub)) / sum(y_all),
      beta_raw_log1p = b_raw,
      or_doubling_delay = exp(b_raw * log(2)),
      or_per_unit_log1p = exp(b_raw),
      beta_std_ref = b_std,
      or_per_ref_sd = exp(b_std),
      all12_beta_std_ref = b_base_std,
      all12_or_per_ref_sd = exp(b_base_std),
      delta_beta_std_vs_all12 = b_std - b_base_std,
      delta_beta_raw_vs_all12 = b_raw - b_base_raw,
      sign_reversal_vs_all12 = (sign(b_std) != sign(b_base_std)),
      legacy_buggy_beta_std = leg_match$log_odds_coefficient,
      legacy_buggy_or_std = leg_match$odds_ratio,
      max_abs_gradient = fit_sub$max_abs_gradient,
      intercept_score_sum = fit_sub$intercept_score_sum,
      stringsAsFactors = FALSE
    )
  }
}
loo_table <- do.call(rbind, loo_rows)
write_csv_lf(
  loo_table,
  file.path(output_dir, "empirical_leave_one_participant_out.csv"),
  row.names = FALSE
)

# Per-participant diagnostic and leverage table (P01-P12)
part_rows <- lapply(participants_sorted, function(pt) {
  full_sub <- transitions[transitions$participant_code == pt, , drop = FALSE]
  elig_idx <- which(eligible$participant_code == pt)
  elig_sub <- eligible[elig_idx, , drop = FALSE]
  dev_days_elig <- elig_sub$next_gap_days - elig_sub$last_scheduled_interval_days
  dev_log_elig <- elig_sub$log_actual_gap - elig_sub$log_planned_gap

  loo_ag <- loo_table[loo_table$outcome_definition == "Again" &
                        loo_table$omitted_participant == pt, , drop = FALSE]
  loo_ah <- loo_table[loo_table$outcome_definition == "Again or Hard" &
                        loo_table$omitted_participant == pt, , drop = FALSE]

  data.frame(
    participant_code = pt,
    scheduler_encoding = unique(full_sub$scheduler_encoding),
    n_full_transitions = nrow(full_sub),
    share_full_transitions = nrow(full_sub) / nrow(transitions),
    n_subday_transitions = nrow(full_sub) - nrow(elig_sub),
    n_elig_transitions = nrow(elig_sub),
    share_elig_transitions = nrow(elig_sub) / nrow(eligible),
    n_cards_observed_full = length(unique(full_sub$card_code)),
    n_again_full = sum(full_sub$again),
    rate_again_full = mean(full_sub$again),
    share_again_full = sum(full_sub$again) / sum(transitions$again),
    n_again_elig = sum(elig_sub$again),
    rate_again_elig = mean(elig_sub$again),
    share_again_elig = sum(elig_sub$again) / sum(eligible$again),
    n_again_hard_elig = sum(elig_sub$again_or_hard),
    rate_again_hard_elig = mean(elig_sub$again_or_hard),
    share_again_hard_elig = sum(elig_sub$again_or_hard) / sum(eligible$again_or_hard),
    mean_planned_days_elig = mean(elig_sub$last_scheduled_interval_days),
    mean_enacted_days_elig = mean(elig_sub$next_gap_days),
    median_dev_days_elig = stats::median(dev_days_elig),
    sd_dev_log1p_elig = stats::sd(dev_log_elig),
    n_early_reviews_elig = sum(dev_days_elig <= -0.5),
    share_all_early_reviews_elig = sum(dev_days_elig <= -0.5) /
      sum((eligible$next_gap_days - eligible$last_scheduled_interval_days) <= -0.5),
    n_late_reviews_elig = sum(dev_days_elig >= 0.5),
    again_working_weight_share = sum(lev_again$w[elig_idx]) / sum(lev_again$w),
    again_hat_df_sum = sum(lev_again$h_ii[elig_idx]),
    again_hat_df_share = sum(lev_again$h_ii[elig_idx]) / sum(lev_again$h_ii),
    again_focal_slope_info_share = sum(lev_again$focal_sq[elig_idx]) / sum(lev_again$focal_sq),
    again_hard_hat_df_share = sum(lev_hard$h_ii[elig_idx]) / sum(lev_hard$h_ii),
    again_hard_focal_slope_info_share = sum(lev_hard$focal_sq[elig_idx]) / sum(lev_hard$focal_sq),
    loo_again_or_per_ref_sd = loo_ag$or_per_ref_sd,
    loo_again_or_doubling = loo_ag$or_doubling_delay,
    loo_again_hard_or_per_ref_sd = loo_ah$or_per_ref_sd,
    loo_again_hard_or_doubling = loo_ah$or_doubling_delay,
    stringsAsFactors = FALSE
  )
})
participant_diagnostics <- do.call(rbind, part_rows)
write_csv_lf(
  participant_diagnostics,
  file.path(output_dir, "empirical_participant_diagnostics.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 7. Decision-Audit Diagnostics, Scheduler Breakdown, Logging Gaps, Binned Curve
# ------------------------------------------------------------------------------
summarize_sample_audit <- function(df, sample_name) {
  dev_days <- df$next_gap_days - df$last_scheduled_interval_days
  dev_log1p <- df$log_actual_gap - df$log_planned_gap
  q_days <- stats::quantile(dev_days, probs = c(0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 1), names = FALSE)
  q_log <- stats::quantile(dev_log1p, probs = c(0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 1), names = FALSE)
  data.frame(
    sample = sample_name,
    n_transitions = nrow(df),
    n_participants = length(unique(df$participant_code)),
    n_cards = length(unique(df$card_code)),
    n_again = sum(df$again),
    rate_again = mean(df$again),
    n_again_or_hard = sum(df$again_or_hard),
    rate_again_or_hard = mean(df$again_or_hard),
    planned_min_days = min(df$last_scheduled_interval_days),
    planned_median_days = stats::median(df$last_scheduled_interval_days),
    planned_iqr_days = stats::IQR(df$last_scheduled_interval_days),
    planned_max_days = max(df$last_scheduled_interval_days),
    enacted_min_days = min(df$next_gap_days),
    enacted_median_days = stats::median(df$next_gap_days),
    enacted_iqr_days = stats::IQR(df$next_gap_days),
    enacted_max_days = max(df$next_gap_days),
    dev_days_min = q_days[1L],
    dev_days_p05 = q_days[2L],
    dev_days_p10 = q_days[3L],
    dev_days_p25 = q_days[4L],
    dev_days_median = q_days[5L],
    dev_days_p75 = q_days[6L],
    dev_days_p90 = q_days[7L],
    dev_days_p95 = q_days[8L],
    dev_days_max = q_days[9L],
    dev_days_mean = mean(dev_days),
    dev_days_sd = stats::sd(dev_days),
    dev_log1p_min = q_log[1L],
    dev_log1p_p05 = q_log[2L],
    dev_log1p_p25 = q_log[4L],
    dev_log1p_median = q_log[5L],
    dev_log1p_p75 = q_log[6L],
    dev_log1p_p95 = q_log[8L],
    dev_log1p_max = q_log[9L],
    dev_log1p_mean = mean(dev_log1p),
    dev_log1p_sd = stats::sd(dev_log1p),
    n_on_schedule_within_half_day = sum(abs(dev_days) < 0.5),
    prop_on_schedule_within_half_day = mean(abs(dev_days) < 0.5),
    n_early_at_least_half_day = sum(dev_days <= -0.5),
    prop_early_at_least_half_day = mean(dev_days <= -0.5),
    n_late_at_least_half_day = sum(dev_days >= 0.5),
    prop_late_at_least_half_day = mean(dev_days >= 0.5),
    n_subday_planned = sum(df$last_scheduled_interval_days < 0.5),
    n_due_beyond_day14_window = sum((df$study_day + df$last_scheduled_interval_days) > 14.0),
    spearman_planned_enacted = stats::cor(df$last_scheduled_interval_days, df$next_gap_days, method = "spearman"),
    pearson_log1p_planned_enacted = stats::cor(df$log_planned_gap, df$log_actual_gap, method = "pearson"),
    stringsAsFactors = FALSE
  )
}

subday_only <- transitions[transitions$last_scheduled_interval_days < 0.5, , drop = FALSE]
decision_audit_summary <- rbind(
  summarize_sample_audit(transitions, "Full_transitions_n2045"),
  summarize_sample_audit(eligible, "Schedule_eligible_n1724"),
  summarize_sample_audit(subday_only, "Subday_scheduled_excluded_n321")
)
write_csv_lf(
  decision_audit_summary,
  file.path(output_dir, "empirical_decision_audit_summary.csv"),
  row.names = FALSE
)

# Scheduler-encoding breakdown
sched_levels <- sort(unique(transitions$scheduler_encoding))
sched_rows <- list()
for (samp_info in list(list(name = "Full_transitions_n2045", df = transitions),
                       list(name = "Schedule_eligible_n1724", df = eligible))) {
  df_s <- samp_info$df
  for (sc in sched_levels) {
    sub_sc <- df_s[df_s$scheduler_encoding == sc, , drop = FALSE]
    dev_d <- sub_sc$next_gap_days - sub_sc$last_scheduled_interval_days
    dev_l <- sub_sc$log_actual_gap - sub_sc$log_planned_gap
    sched_rows[[length(sched_rows) + 1L]] <- data.frame(
      sample = samp_info$name,
      scheduler_encoding = sc,
      participants = paste(sort(unique(sub_sc$participant_code)), collapse = ";"),
      n_participants = length(unique(sub_sc$participant_code)),
      n_transitions = nrow(sub_sc),
      share_transitions = nrow(sub_sc) / nrow(df_s),
      n_subday_planned = sum(sub_sc$last_scheduled_interval_days < 0.5),
      n_again = sum(sub_sc$again),
      rate_again = mean(sub_sc$again),
      n_again_or_hard = sum(sub_sc$again_or_hard),
      rate_again_or_hard = mean(sub_sc$again_or_hard),
      median_planned_days = stats::median(sub_sc$last_scheduled_interval_days),
      median_enacted_days = stats::median(sub_sc$next_gap_days),
      median_dev_days = stats::median(dev_d),
      iqr_dev_days = stats::IQR(dev_d),
      sd_dev_log1p = stats::sd(dev_l),
      prop_early_half_day = mean(dev_d <= -0.5),
      prop_on_schedule_half_day = mean(abs(dev_d) < 0.5),
      prop_late_half_day = mean(dev_d >= 0.5),
      stringsAsFactors = FALSE
    )
  }
}
scheduler_breakdown <- do.call(rbind, sched_rows)
write_csv_lf(
  scheduler_breakdown,
  file.path(output_dir, "empirical_scheduler_encoding_breakdown.csv"),
  row.names = FALSE
)

# Structured logging-gap audit relative to the manuscript's decision-time audit
logging_gap_audit <- data.frame(
  audit_step = c(
    "1_Cohort_and_export_entry",
    "2_Opportunity_ledger_and_censoring",
    "3_Pre_decision_system_belief_XtS",
    "4_Policy_version_and_parameters",
    "5_Planned_action_Pt",
    "6_Enacted_action_Et_and_overrides",
    "7_Action_assignment_randomization_and_support",
    "8_Outcome_window_and_measurement"
  ),
  paper_audit_requirement = c(
    "Complete learner enrollment and export retention indicator",
    "All scheduled opportunities including missed or right-censored reviews",
    "Exact pre-decision scheduler state (FSRS stability, difficulty, predicted retrievability)",
    "Verified uniform scheduler algorithm, version, and desired-retention setting",
    "Recorded due interval assigned at decision time before learner return",
    "Realized review delay plus explicit override, custom-study, or postponement reason",
    "Known stochastic assignment probabilities or conditional overlap across history strata",
    "Standardized retention-test contrast or objective error indicator over a fixed window"
  ),
  status_in_12_learner_log = c(
    "Partially observed (12 of 60 enrolled supplied usable complete exports)",
    "Truncated to observed cross-day pairs within 14-day window (2,045 transitions)",
    "Missing from de-identified transition table",
    "Heterogeneous and coarsened (fsrs_like, legacy_like, mixed; invariant within learner)",
    "Observed as last_scheduled_interval_days (with 321 sub-day 60s/330s/600s steps)",
    "Delay observed as next_gap_days; override/postponement reasons unlogged",
    "Deterministic adaptive policy with unlogged learner-driven deviations; P04 has 84.9% of early reviews",
    "Self-rated 1-4 ease at next observed study day; no fixed delayed posttest"
  ),
  inferential_implication = c(
    "80% export non-completion prevents population generalization beyond the 12 completers",
    "Plans due after Day 14 are observed only when reviewed early (30 transitions; dev down to -35.4d), inducing observation selection",
    "Cannot condition directly on X_t^S or verify replay equivalence of scheduler updates",
    "Scheduler encoding is collinear with learner indicators and marks heterogeneous client configurations",
    "Supports descriptive plan conditioning in >=0.5d subset (n = 1,724), not sub-day relearning steps",
    "Residual E_t - P_t reflects learner return behavior and early overrides rather than exogenous variation",
    "Sequential exchangeability and conditional positivity cannot be certified; P04 contributes 53.6% of focal slope information",
    "Targets proximal next-review self-rated failure, not the classical fixed-lag spacing effect"
  ),
  stringsAsFactors = FALSE
)
write_csv_lf(
  logging_gap_audit,
  file.path(output_dir, "empirical_logging_gap_audit.csv"),
  row.names = FALSE
)

# Descriptive binned failure curve (ASCII labels, both n=2045 and n=1724)
breaks_vec <- c(0, 1.25, 2.25, 4.25, 7.25, Inf)
bin_labels <- c("<=1.25d (~1d)", "1.25-2.25d (~2d)", "2.25-4.25d (3-4d)",
                "4.25-7.25d (5-7d)", ">7.25d (>=8d)")
curve_rows <- list()
for (samp_info in list(list(name = "Full_transitions_n2045", df = transitions),
                       list(name = "Schedule_eligible_n1724", df = eligible))) {
  df_c <- samp_info$df
  bins <- cut(df_c$next_gap_days, breaks = breaks_vec, labels = bin_labels,
              include.lowest = FALSE, right = TRUE)
  for (lb in bin_labels) {
    grp <- df_c[as.character(bins) == lb, , drop = FALSE]
    curve_rows[[length(curve_rows) + 1L]] <- data.frame(
      sample = samp_info$name,
      gap_bin = lb,
      n_transitions = nrow(grp),
      mean_enacted_days = mean(grp$next_gap_days),
      mean_planned_days = mean(grp$last_scheduled_interval_days),
      n_again = sum(grp$again),
      again_rate = mean(grp$again),
      n_again_or_hard = sum(grp$again_or_hard),
      again_or_hard_rate = mean(grp$again_or_hard),
      stringsAsFactors = FALSE
    )
  }
}
gap_curve <- do.call(rbind, curve_rows)
write_csv_lf(
  gap_curve,
  file.path(output_dir, "empirical_gap_failure_curve.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 8. Verify read-only input untouched and record session/version logs
# ------------------------------------------------------------------------------
input_sha256_after <- compute_sha256(readonly_data_path)
if (!identical(input_sha256_before, input_sha256_after)) {
  stop("Read-only input checksum changed during execution!")
}

session_lines <- c(
  sprintf("Analysis script: analyse_empirical_jxe.R"),
  sprintf("Execution timestamp (UTC): %s", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  sprintf("R version: %s", R.version.string),
  sprintf("Platform: %s", R.version$platform),
  sprintf("Read-only input relative path: studies/closed_loop_audit/empirical_workflow/data/analysis_transitions_deidentified.csv"),
  sprintf("Read-only input SHA256: %s", input_sha256_after),
  sprintf("Reference action SD (Panel A n=1724 log1p gap): %.12f", ref_action_sd),
  "",
  "--- sessionInfo() ---",
  utils::capture.output(utils::sessionInfo())
)
write_lines_lf(session_lines, file.path(output_dir, "r_session_info.txt"))

manifest_lines <- c(
  "{",
  '  "analysis": "JXE unconfounded descriptive empirical ridge and logging audit",',
  sprintf('  "generated_utc": "%s",', format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
  sprintf('  "r_version": "%s",', R.version.string),
  sprintf('  "platform": "%s",', R.version$platform),
  '  "readonly_input": "studies/closed_loop_audit/empirical_workflow/data/analysis_transitions_deidentified.csv",',
  sprintf('  "readonly_input_sha256": "%s",', input_sha256_after),
  '  "intercept_penalized": false,',
  sprintf('  "reference_sample": "Panel_A_schedule_eligible_n1724",'),
  sprintf('  "reference_action_sd_log1p_days": %.12f,', ref_action_sd),
  sprintf('  "full_sample_action_sd_log1p_days": %.12f,', unname(full_moments$sds["log_actual_gap"])),
  sprintf('  "n_full_transitions": %d,', nrow(transitions)),
  sprintf('  "n_full_again": %d,', sum(transitions$again)),
  sprintf('  "n_eligible_transitions": %d,', nrow(eligible)),
  sprintf('  "n_eligible_again": %d,', sum(eligible$again)),
  sprintf('  "sensitivity_grid_cells": %d,', nrow(sensitivity_grid)),
  sprintf('  "identifiable_cells_total": %d,', sum(sensitivity_grid$identifiable)),
  sprintf('  "identifiable_cells_at_C_Inf": %d,',
          sum(sensitivity_grid$identifiable & is.infinite(sensitivity_grid$regularization_C))),
  sprintf('  "max_abs_gradient_across_identifiable_fits": %.6e',
          max(c(sensitivity_grid$max_abs_gradient, loo_table$max_abs_gradient), na.rm = TRUE)),
  "}"
)
write_lines_lf(manifest_lines, file.path(output_dir, "empirical_fix_manifest.json"))

message(
  "analyse_empirical_jxe.R completed: ",
  nrow(progressive_table), " progressive rows, ",
  nrow(sensitivity_grid), " sensitivity grid cells (",
  sum(sensitivity_grid$identifiable), " identifiable), ",
  nrow(loo_table), " LOO fits; max |grad| = ",
  sprintf("%.3e", max(c(sensitivity_grid$max_abs_gradient, loo_table$max_abs_gradient), na.rm = TRUE))
)
