#!/usr/bin/env Rscript
# Independent Base-R validator for JXE simulation extensions (Extensions A, B, and C).
# Does not invoke Julia or reuse Julia analytic derivatives.

args <- commandArgs(trailingOnly = TRUE)
ext_root <- if (length(args) >= 1L) normalizePath(args[[1]], winslash = "/", mustWork = TRUE) else normalizePath(getwd(), winslash = "/", mustWork = TRUE)
mode <- if (length(args) >= 2L) args[[2]] else "confirmatory"
stopifnot(mode %in% c("smoke", "confirmatory"))

val_dir <- file.path(ext_root, "validation")
log_dir <- file.path(ext_root, "logs")
dir.create(val_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

# Simple numeric/scalar TOML reader for design.toml
parse_design_toml <- function(path) {
  ans <- list()
  sec <- ""
  for (raw in readLines(path, warn = FALSE)) {
    line <- trimws(sub("#.*$", "", raw))
    if (!nzchar(line)) next
    if (grepl("^\\[.*\\]$", line)) {
      sec <- sub("^\\[(.*)\\]$", "\\1", line)
      next
    }
    if (grepl("^[A-Za-z0-9_]+ *= *", line)) {
      eq <- regexpr("=", line, fixed = TRUE)
      k <- trimws(substr(line, 1L, eq - 1L))
      v <- trimws(substr(line, eq + 1L, nchar(line)))
      full_k <- if (nzchar(sec)) paste0(sec, ".", k) else k
      if (grepl("^[-+0-9.eE]+$", v)) {
        ans[[full_k]] <- as.numeric(v)
      } else if (grepl('^".*"$', v)) {
        ans[[full_k]] <- substr(v, 2L, nchar(v) - 1L)
      }
    }
  }
  ans
}

cfg <- parse_design_toml(file.path(ext_root, "config", "design.toml"))
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
logit_fn <- function(p) log(p / (1 - p))

manifest_dir <- if (mode == "smoke") file.path(ext_root, "outputs", "smoke") else file.path(ext_root, "outputs", "frozen_data")
prefix_out <- if (mode == "smoke") "smoke_r_" else "r_"

cat("=== Independent R Validation (mode =", mode, ") ===\n")

# ---------------------------------------------------------------------------
# 1. Validate Extension A Fixed Datasets (Dynamic Likelihoods & Gradients)
# ---------------------------------------------------------------------------
cat("\n[1/4] Validating Extension A dynamic likelihoods, BFGS refits, and Hessians...\n")
man_a <- read.csv(file.path(manifest_dir, "ext_a_refit_manifest.csv"), stringsAsFactors = FALSE)

read_ext_a <- function(rel_path) {
  d <- read.csv(file.path(ext_root, rel_path), stringsAsFactors = FALSE)
  n <- max(d$sequence)
  tmax <- max(d$opportunity)
  act <- matrix(NA_real_, n, tmax)
  ymat <- matrix(NA_integer_, n, tmax)
  act[cbind(d$sequence, d$opportunity)] <- d$action
  ymat[cbind(d$sequence, d$opportunity)] <- d$y
  z0 <- d$z0[match(seq_len(n), d$sequence)]
  list(z0 = z0, action = act, y = ymat)
}

make_nll_ext_a <- function(d, spec) {
  b0_fixed <- cfg[["extension_a.true_intercept"]]
  inc_s <- if (spec == "joint5_misspec_asymmetry") cfg[["extension_a.misspec_symmetric_success_inc"]] else cfg[["extension_a.true_success_inc"]]
  inc_f <- if (spec == "joint5_misspec_asymmetry") cfg[["extension_a.misspec_symmetric_failure_inc"]] else cfg[["extension_a.true_failure_inc"]]

  function(theta) {
    if (spec == "fixed4_correct") {
      b0 <- b0_fixed; bd <- theta[1]; bs <- theta[2]; bv <- theta[3]; phi <- plogis(theta[4]); kap <- 1.0
    } else if (spec == "joint6_correct") {
      b0 <- theta[1]; bd <- theta[2]; bs <- theta[3]; bv <- theta[4]; phi <- plogis(theta[5]); kap <- exp(pmin(pmax(theta[6], -12), 12))
    } else {
      b0 <- theta[1]; bd <- theta[2]; bs <- theta[3]; bv <- theta[4]; phi <- plogis(theta[5]); kap <- 1.0
    }
    m <- d$z0
    v <- rep(0.0, length(m))
    nll <- 0.0
    s_inc <- kap * inc_s
    f_inc <- kap * inc_f
    for (t in seq_len(ncol(d$y))) {
      yt <- d$y[, t]
      eta <- b0 + bd * d$action[, t] + bs * m + bv * v
      nll <- nll - sum(yt * eta - softplus(eta))
      inc <- ifelse(yt == 0L, s_inc, f_inc)
      m <- pmin(pmax(phi * m + inc, -4.5), 4.5)
      v <- as.numeric(yt)
    }
    nll
  }
}

starts_ext_a_r <- function(spec) {
  if (spec == "fixed4_correct") {
    list(c(0.20, -0.50, 0.30, logit_fn(0.70)), c(0.45, -0.85, 0.60, logit_fn(0.85)), c(0.05, -0.25, 0.10, logit_fn(0.45)))
  } else if (spec == "joint6_correct") {
    list(c(-2.30, 0.22, -0.50, 0.30, logit_fn(0.72), log(0.95)),
         c(-2.70, 0.40, -0.80, 0.55, logit_fn(0.84), log(1.25)),
         c(-1.95, 0.08, -0.30, 0.12, logit_fn(0.50), log(0.70)))
  } else {
    list(c(-2.20, 0.20, -0.50, 0.30, logit_fn(0.70)),
         c(-2.80, 0.45, -0.85, 0.60, logit_fn(0.85)),
         c(-1.80, 0.05, -0.25, 0.10, logit_fn(0.45)))
  }
}

keys_a <- unique(man_a[c("dataset", "spec", "adaptivity")])
rows_a <- list()
for (k in seq_len(nrow(keys_a))) {
  ds_path <- keys_a$dataset[k]
  sp <- keys_a$spec[k]
  ad <- keys_a$adaptivity[k]
  sub <- man_a[man_a$dataset == ds_path & man_a$spec == sp & man_a$adaptivity == ad, ]
  sub <- sub[order(sub$param_index), ]
  d <- read_ext_a(ds_path)
  fn <- make_nll_ext_a(d, sp)
  dim_p <- nrow(sub)
  th_j <- sub$theta_raw
  obj_diff <- abs(fn(th_j) - sub$nll[1])

  st_list <- starts_ext_a_r(sp)
  fits <- lapply(st_list, function(st) optim(st, fn, method = "BFGS", control = list(reltol = 1e-13, maxit = 800, ndeps = rep(1e-6, dim_p))))
  vals <- vapply(fits, `[[`, numeric(1), "value")
  best <- fits[[which.min(vals)]]
  th_r <- best$par
  H <- optimHess(th_r, fn, control = list(ndeps = rep(1e-5, dim_p)))
  H <- 0.5 * (H + t(H))
  eig <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  grad_r <- sapply(seq_len(dim_p), function(j) {
    del <- rep(0, dim_p); del[j] <- 1e-5
    (fn(th_r + del) - fn(th_r - del)) / 2e-5
  })
  grad_at_j <- sapply(seq_len(dim_p), function(j) {
    del <- rep(0, dim_p); del[j] <- 1e-5
    (fn(th_j + del) - fn(th_j - del)) / 2e-5
  })
  g_idx <- if (sp == "fixed4_correct") 4L else 5L
  lin_idx <- if (sp == "fixed4_correct") 1:3 else 1:4
  boundary_r <- abs(th_r[g_idx]) >= cfg[["extension_a.gamma_boundary"]] ||
    max(abs(th_r[lin_idx])) >= cfg[["extension_a.parameter_boundary"]] ||
    (sp == "joint6_correct" && abs(th_r[6]) >= cfg[["extension_a.log_kappa_boundary"]])
  valid_r <- (best$convergence == 0) && (min(eig) > 0) && (kappa(H, exact = TRUE) < 1e10) && (max(abs(grad_r)) < 1e-3) && !boundary_r
  score_at_j_ok <- (!as.logical(sub$valid[1])) || (max(abs(grad_at_j)) < 1e-4)

  est_r <- th_r
  est_r[g_idx] <- plogis(th_r[g_idx])
  if (sp == "joint6_correct") est_r[6] <- exp(th_r[6])
  se_r <- rep(NA_real_, dim_p)
  if (valid_r) {
    se_th <- sqrt(diag(solve(H)))
    se_r <- se_th
    se_r[g_idx] <- se_th[g_idx] * est_r[g_idx] * (1 - est_r[g_idx])
    if (sp == "joint6_correct") se_r[6] <- se_th[6] * est_r[6]
  }

  for (j in seq_len(dim_p)) {
    ed <- abs(est_r[j] - sub$estimate[j])
    j_val <- as.logical(sub$valid[j])
    if (j_val && valid_r) {
      sd_diff <- abs(se_r[j] - sub$se[j])
      pass <- score_at_j_ok &&
        (obj_diff < cfg[["validation_tolerances.r_objective_atol"]]) &&
        (ed <= cfg[["validation_tolerances.r_parameter_atol"]] + cfg[["validation_tolerances.r_parameter_rtol"]] * abs(sub$estimate[j])) &&
        (sd_diff <= cfg[["validation_tolerances.r_se_atol"]] + cfg[["validation_tolerances.r_se_rtol"]] * abs(sub$se[j]))
    } else {
      sd_diff <- NA_real_
      pass <- score_at_j_ok && (j_val == valid_r) && (obj_diff < cfg[["validation_tolerances.r_objective_atol"]])
    }
    rows_a[[length(rows_a) + 1L]] <- data.frame(
      dataset = ds_path, spec = sp, adaptivity = ad, parameter = sub$parameter[j],
      julia_estimate = sub$estimate[j], r_estimate = est_r[j],
      julia_se = sub$se[j], r_se = se_r[j],
      objective_diff = obj_diff, estimate_diff = ed, se_diff = sd_diff,
      julia_valid = j_val, r_valid = valid_r, r_grad_max = max(abs(grad_r)), pass = pass,
      stringsAsFactors = FALSE
    )
  }
}
df_a <- do.call(rbind, rows_a)
write.csv(df_a, file.path(val_dir, paste0(prefix_out, "ext_a_refits.csv")), row.names = FALSE)
cat("  Extension A checks:", sum(df_a$pass), "/", nrow(df_a), "passed; max obj diff =", max(df_a$objective_diff), "\n")
stopifnot(all(df_a$pass))

# ---------------------------------------------------------------------------
# 2. Validate Extension B Fixed Datasets (Accumulated Delay & Piecewise GL)
# ---------------------------------------------------------------------------
cat("\n[2/4] Validating Extension B accumulated physical delay and piecewise GL marginal likelihoods...\n")
man_b <- read.csv(file.path(manifest_dir, "ext_b_refit_manifest.csv"), stringsAsFactors = FALSE)

gl_rule <- function(q) {
  J <- matrix(0, q, q)
  k <- seq_len(q - 1L)
  J[cbind(k, k + 1L)] <- k / sqrt(4 * k * k - 1)
  J <- J + t(J)
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(nodes = e$values[o], weights = 2 * e$vectors[1L, o]^2)
}

read_ext_b <- function(rel_path) {
  d <- read.csv(file.path(ext_root, rel_path), stringsAsFactors = FALSE)
  n <- max(d$sequence)
  tmax <- max(d$opportunity)
  mat_col <- function(col) {
    m <- matrix(NA_real_, n, tmax)
    m[cbind(d$sequence, d$opportunity)] <- d[[col]]
    m
  }
  step_a <- mat_col("step_action")
  act <- mat_col("action")
  obs <- mat_col("observed")
  ymat <- mat_col("y")
  # Independently verify physical delay accumulation across skipped opportunities
  max_acc_err <- 0.0
  for (i in seq_len(n)) {
    acc <- 0.0
    for (t in seq_len(tmax)) {
      acc <- acc + exp(step_a[i, t])
      max_acc_err <- max(max_acc_err, abs(act[i, t] - log(acc)))
      if (obs[i, t] == 1) acc <- 0.0
    }
  }
  stopifnot(max_acc_err < 1e-11)
  list(
    z0 = d$z0[match(seq_len(n), d$sequence)],
    a = act, r = obs, y = ymat,
    lambda = d$lambda[1], alpha = d$alpha[1],
    max_accum_error = max_acc_err
  )
}

partition_all_ext_b <- function(phi, d, q) {
  n <- length(d$z0)
  pm <- cfg[["extension_b.posterior_mean_multiplier"]]
  sd0 <- sqrt(cfg[["extension_b.posterior_variance"]])
  suc <- cfg[["extension_b.true_success_inc"]]
  fail <- cfg[["extension_b.true_failure_inc"]]
  out <- vector("list", n)
  for (i in seq_len(n)) {
    a <- sd0; b <- pm * d$z0[i]
    left <- -10; right <- 10; cuts <- c(-10, -6, -3, 0, 3, 6, 10)
    for (t in seq_len(ncol(d$a) - 1L)) {
      inc <- if (d$r[i, t] == 0) 0 else if (d$y[i, t] == 0) suc else fail
      a <- phi * a; b <- phi * b + inc
      if (a > .Machine$double.eps && left < right) {
        low <- (-4.5 - b) / a; high <- (4.5 - b) / a
        if (left < low && low < right) cuts <- c(cuts, low)
        if (left < high && high < right) cuts <- c(cuts, high)
        left <- max(left, low); right <- min(right, high)
      }
    }
    cuts <- sort(unique(cuts))
    half <- diff(cuts) / 2
    mid <- (head(cuts, -1L) + tail(cuts, -1L)) / 2
    z <- as.vector(outer(q$nodes, half) + rep(mid, each = length(q$nodes)))
    w <- rep(q$weights, length(half)) * rep(half, each = length(q$nodes)) * dnorm(z)
    out[[i]] <- list(m = pm * d$z0[i] + sd0 * z, w = w, id = rep(i, length(z)))
  }
  list(m = unlist(lapply(out, `[[`, "m")), w = unlist(lapply(out, `[[`, "w")), id = unlist(lapply(out, `[[`, "id")))
}

make_nll_ext_b <- function(d, q, aware) {
  b0 <- cfg[["extension_b.response_intercept"]]
  suc <- cfg[["extension_b.true_success_inc"]]
  fail <- cfg[["extension_b.true_failure_inc"]]
  cache_phi <- NA_real_
  cache <- NULL
  function(theta) {
    phi <- plogis(theta[4])
    if (is.na(cache_phi) || phi != cache_phi) {
      cache <<- partition_all_ext_b(phi, d, q)
      cache_phi <<- phi
    }
    id <- cache$id; m <- cache$m; ll <- log(cache$w)
    prev <- rep(0, length(d$z0))
    for (t in seq_len(ncol(d$a))) {
      rr <- d$r[id, t]
      yy <- ifelse(rr == 1, d$y[id, t], 0)
      if (aware) {
        eta_r <- d$alpha + d$lambda * m
        ll <- ll + rr * eta_r - softplus(eta_r)
      }
      eta <- b0 + theta[1] * d$a[id, t] + theta[2] * m + theta[3] * prev[id]
      ll <- ll + rr * (yy * eta - softplus(eta))
      inc <- ifelse(rr == 1, ifelse(yy == 0, suc, fail), 0)
      m <- pmin(pmax(phi * m + inc, -4.5), 4.5)
      prev <- ifelse(d$r[, t] == 1, d$y[, t], prev)
    }
    # Stable per-sequence log-sum-exp
    mx <- tapply(ll, id, max)
    s <- rowsum(exp(ll - mx[id]), id, reorder = FALSE)[, 1]
    -sum(mx + log(s))
  }
}

starts_b <- list(c(0.1, -0.4, 0.2, log(0.65 / 0.35)), c(0.5, -0.9, 0.6, log(0.85 / 0.15)), c(-0.1, -0.2, 0.5, log(0.4 / 0.6)))
keys_b <- unique(man_b[c("dataset", "lambda", "aware", "nodes")])
rows_b <- list()
for (k in seq_len(nrow(keys_b))) {
  ds_path <- keys_b$dataset[k]
  lam <- keys_b$lambda[k]
  aw <- as.logical(keys_b$aware[k])
  nd <- keys_b$nodes[k]
  sub <- man_b[man_b$dataset == ds_path & man_b$lambda == lam & as.logical(man_b$aware) == aw & man_b$nodes == nd, ]
  sub <- sub[order(sub$param_index), ]
  d <- read_ext_b(ds_path)
  q <- gl_rule(nd)
  fn <- make_nll_ext_b(d, q, aw)
  th_j <- sub$theta_raw
  obj_diff <- abs(fn(th_j) - sub$nll[1])

  fits <- lapply(starts_b, function(st) optim(st, fn, method = "BFGS", control = list(reltol = 1e-12, maxit = 500, ndeps = rep(1e-5, 4))))
  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  th_r <- best$par
  H <- optimHess(th_r, fn, control = list(ndeps = rep(1e-4, 4)))
  H <- 0.5 * (H + t(H))
  eig <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  grad_r <- sapply(1:4, function(j) { del <- rep(0, 4); del[j] <- 1e-5; (fn(th_r + del) - fn(th_r - del)) / 2e-5 })
  grad_at_j <- sapply(1:4, function(j) { del <- rep(0, 4); del[j] <- 1e-5; (fn(th_j + del) - fn(th_j - del)) / 2e-5 })
  boundary_r <- abs(th_r[4]) >= cfg[["extension_b.gamma_boundary"]] || max(abs(th_r[1:3])) >= cfg[["extension_b.parameter_boundary"]]
  valid_r <- best$convergence == 0 && min(eig) > 0 && kappa(H, exact = TRUE) < 1e10 && max(abs(grad_r)) < 1e-3 && !boundary_r
  score_at_j_ok <- (!as.logical(sub$valid[1])) || (max(abs(grad_at_j)) < 1e-4)
  est_r <- c(th_r[1:3], plogis(th_r[4]))
  se_r <- rep(NA_real_, 4)
  if (valid_r) {
    se_r <- sqrt(diag(solve(H)))
    se_r[4] <- se_r[4] * est_r[4] * (1 - est_r[4])
  }
  for (j in 1:4) {
    ed <- abs(est_r[j] - sub$estimate[j])
    j_val <- as.logical(sub$valid[j])
    if (j_val && valid_r) {
      sd_diff <- abs(se_r[j] - sub$se[j])
      pass <- score_at_j_ok &&
        (obj_diff < cfg[["validation_tolerances.r_objective_atol"]]) &&
        (ed <= cfg[["validation_tolerances.r_parameter_atol"]] + cfg[["validation_tolerances.r_parameter_rtol"]] * abs(sub$estimate[j])) &&
        (sd_diff <= cfg[["validation_tolerances.r_se_atol"]] + cfg[["validation_tolerances.r_se_rtol"]] * abs(sub$se[j]))
    } else {
      sd_diff <- NA_real_
      pass <- score_at_j_ok && (j_val == valid_r) && (obj_diff < cfg[["validation_tolerances.r_objective_atol"]])
    }
    rows_b[[length(rows_b) + 1L]] <- data.frame(
      dataset = ds_path, lambda = lam, aware = aw, parameter = sub$parameter[j],
      max_accum_delay_error = d$max_accum_error,
      julia_estimate = sub$estimate[j], r_estimate = est_r[j],
      julia_se = sub$se[j], r_se = se_r[j],
      objective_diff = obj_diff, estimate_diff = ed, se_diff = sd_diff,
      julia_valid = j_val, r_valid = valid_r, pass = pass,
      stringsAsFactors = FALSE
    )
  }
}
df_b <- do.call(rbind, rows_b)
write.csv(df_b, file.path(val_dir, paste0(prefix_out, "ext_b_refits.csv")), row.names = FALSE)
cat("  Extension B checks:", sum(df_b$pass), "/", nrow(df_b), "passed; max obj diff =", max(df_b$objective_diff),
    "max delay-accum error =", max(df_b$max_accum_delay_error), "\n")
stopifnot(all(df_b$pass))

# ---------------------------------------------------------------------------
# 3. Validate Extension C Fixed Datasets (Recon, IPW, Weighted CR2/Satt)
# ---------------------------------------------------------------------------
cat("\n[3/4] Validating Extension C reconstructions, IPW weights, and CR2/Satterthwaite intervals...\n")
man_c <- read.csv(file.path(manifest_dir, "ext_c_refit_manifest.csv"), stringsAsFactors = FALSE)

verify_ext_c_recursions <- function(d) {
  arch <- d$architecture[1]
  b0 <- d$intercept[1]
  ord <- order(d$person, d$item, d$opportunity)
  z <- d[ord, ]
  key <- paste(z$person, z$item, sep = "_")
  ukeys <- unique(key)
  max_b_err <- 0.0
  max_r_err <- 0.0
  for (uk in ukeys) {
    rows <- z[key == uk, ]
    b_cur <- rows$z0_plat[1]
    r_cur <- rows$z0_ana[1]
    for (t in seq_len(nrow(rows))) {
      max_b_err <- max(max_b_err, abs(rows$belief[t] - b_cur))
      max_r_err <- max(max_r_err, abs(rows$recon[t] - r_cur))
      if (arch == "spaced") {
        fail <- rows$outcome[t]; succ <- 1 - fail
        b_cur <- min(max(0.70 * b_cur + 0.40 * succ - 0.60 * fail, -4.5), 4.5)
        r_cur <- min(max(0.82 * r_cur + 0.35 * succ - 0.50 * fail, -4.5), 4.5)
      } else {
        succ <- 1 - rows$outcome[t]; ac <- rows$actual[t]
        pb <- plogis(b0 + b_cur - ac)
        pr <- plogis(b0 + r_cur - ac)
        b_cur <- min(max(b_cur + 0.25 * (succ - pb) + 0.04, -4.5), 4.5)
        r_cur <- min(max(r_cur + 0.36 * (succ - pr) + 0.03, -4.5), 4.5)
      }
    }
  }
  stopifnot(max_b_err < 1e-11, max_r_err < 1e-11)
  c(max_b_err = max_b_err, max_r_err = max_r_err)
}

tutor_grid_prob_r <- function(dvec, muvec, sig) {
  lo <- -2.25; hi <- 2.25; half <- 0.125
  ans <- numeric(length(dvec))
  left <- dvec <= (lo + 1e-9)
  right <- dvec >= (hi - 1e-9)
  mid <- !(left | right)
  ans[left] <- pnorm((lo + half - muvec[left]) / sig)
  ans[right] <- 1 - pnorm((hi - half - muvec[right]) / sig)
  ans[mid] <- pnorm((dvec[mid] + half - muvec[mid]) / sig) - pnorm((dvec[mid] - half - muvec[mid]) / sig)
  pmax(ans, 1e-15)
}

compute_ipw_r <- function(d) {
  arch <- d$architecture[1]
  n <- nrow(d)
  wlo <- cfg[["extension_c.ipw_weight_lower"]]
  whi <- cfg[["extension_c.ipw_weight_upper"]]

  fit_num <- lm.fit(cbind(1, d$previous), d$actual)
  mu_num <- fit_num$fitted.values
  sig_num <- sqrt(mean(fit_num$residuals^2))

  fit_den <- lm.fit(cbind(1, d$plan, d$belief, d$previous), d$actual)
  mu_den <- fit_den$fitted.values
  sig_den <- sqrt(mean(fit_den$residuals^2))

  if (arch == "spaced") {
    sig0 <- cfg[["extension_c.spaced.enactment_noise_sd"]]
    lf_num <- -log(sig_num) - 0.5 * ((d$actual - mu_num) / sig_num)^2
    lf_den0 <- -log(sig0) - 0.5 * ((d$actual - d$plan) / sig0)^2
    lf_dene <- -log(sig_den) - 0.5 * ((d$actual - mu_den) / sig_den)^2
    raw_k <- exp(pmin(pmax(lf_num - lf_den0, -30), 30))
    raw_e <- exp(pmin(pmax(lf_num - lf_dene, -30), 30))
  } else {
    sig0 <- cfg[["extension_c.tutor.enactment_noise_sd"]]
    p_num <- tutor_grid_prob_r(d$actual, mu_num, sig_num)
    p_den0 <- tutor_grid_prob_r(d$actual, d$plan, sig0)
    p_dene <- tutor_grid_prob_r(d$actual, mu_den, sig_den)
    raw_k <- pmin(pmax(p_num / p_den0, 1e-12), 1e12)
    raw_e <- pmin(pmax(p_num / p_dene, 1e-12), 1e12)
  }
  sw_k <- pmin(pmax(raw_k, wlo), whi)
  sw_e <- pmin(pmax(raw_e, wlo), whi)
  ess <- function(w) sum(w)^2 / sum(w^2)
  list(sw_known = sw_k, sw_est = sw_e, ess_trunc_known = ess(sw_k), ess_trunc_est = ess(sw_e))
}

# Independent R weighted logistic M-estimator + explicit cluster CR2/Satterthwaite
fit_wlogit_cr2_r <- function(X_no_int, y, clusters, w = NULL, focal = 2L) {
  n <- nrow(X_no_int)
  X <- cbind(1, X_no_int)
  p <- ncol(X)
  q <- if (is.null(w)) rep(1, n) else w / mean(w)

  # Solve weighted binomial score sum_i q_i X_i (y_i - plogis(X_i beta)) = 0 via Newton
  ybar <- min(max(sum(q * y) / sum(q), 1e-4), 1 - 1e-4)
  beta <- c(log(ybar / (1 - ybar)), rep(0, p - 1L))
  for (it in 1:100) {
    eta <- pmin(pmax(as.vector(X %*% beta), -35), 35)
    pr <- plogis(eta)
    v <- pmax(pr * (1 - pr), 1e-8)
    sc <- crossprod(X, q * (y - pr))
    info <- crossprod(X, (q * v) * X)
    step <- as.vector(solve(info + diag(1e-12, p), sc))
    beta <- beta + step
    if (max(abs(step)) < 1e-11 && max(abs(sc)) / n < 1e-8) break
  }

  eta <- pmin(pmax(as.vector(X %*% beta), -35), 35)
  pr <- plogis(eta)
  v <- pmax(pr * (1 - pr), 1e-8)
  sv <- sqrt(v)
  r_p <- (y - pr) / sv
  L <- sv * X
  M <- (q * sv) * X
  info <- crossprod(M, L)
  B <- solve(0.5 * (info + t(info)))
  MtM <- crossprod(M)
  BMtMB <- B %*% MtM %*% t(B)

  ug_ids <- sort(unique(clusters))
  G <- length(ug_ids)
  meat <- matrix(0, p, p)
  cvec <- rep(0, p); cvec[focal] <- 1
  Bc <- as.vector(B %*% cvec)

  # Build explicit G x N matrix of l_g^T vectors in R to independently verify Satterthwaite df!
  # Recall l_g^T epsilon = d_g^T epsilon_g - d_g^T L_g B sum_h M_h^T epsilon_h
  L_rows <- matrix(0, G, n)
  for (gi in seq_along(ug_ids)) {
    idx <- which(clusters == ug_ids[gi])
    Lg <- L[idx, , drop = FALSE]
    Mg <- M[idx, , drop = FALSE]
    rg <- r_p[idx]
    ng <- length(idx)
    Omega <- diag(1, ng) - Lg %*% B %*% t(Mg) - Mg %*% t(B) %*% t(Lg) + Lg %*% BMtMB %*% t(Lg)
    Omega <- 0.5 * (Omega + t(Omega))
    eg <- eigen(Omega, symmetric = TRUE)
    inv_s <- ifelse(eg$values > 1e-12, 1 / sqrt(eg$values), 0)
    Ag <- eg$vectors %*% (inv_s * t(eg$vectors))
    ug <- crossprod(Mg, Ag %*% rg)
    meat <- meat + tcrossprod(ug)

    dg <- as.vector(Ag %*% (Mg %*% Bc))
    row_vec <- -as.vector(M %*% (t(B) %*% crossprod(Lg, dg)))
    row_vec[idx] <- row_vec[idx] + dg
    L_rows[gi, ] <- row_vec
  }
  vcov <- B %*% meat %*% t(B)
  se <- sqrt(max(vcov[focal, focal], 0))
  K <- tcrossprod(L_rows)
  df <- (sum(diag(K))^2) / sum(K^2)
  crit <- qt(0.975, df = df)
  est <- beta[focal]
  list(estimate = est, se = se, df = df, ci_low = est - crit * se, ci_high = est + crit * se)
}

ds_c_list <- unique(man_c$dataset)
rows_c <- list()
for (ds_path in ds_c_list) {
  d <- read.csv(file.path(ext_root, ds_path), stringsAsFactors = FALSE)
  rec_chk <- verify_ext_c_recursions(d)
  ipw <- compute_ipw_r(d)

  az <- as.numeric(scale(d$actual))
  pz <- as.numeric(scale(d$plan))
  bz <- as.numeric(scale(d$belief))
  rz <- as.numeric(scale(d$recon))
  sz <- as.numeric(scale(d$state))

  sub_ds <- man_c[man_c$dataset == ds_path, ]
  for (i in seq_len(nrow(sub_ds))) {
    est_nm <- sub_ds$estimator[i]
    w_use <- NULL
    ess_r <- nrow(d)
    if (est_nm == "marginal") {
      Xmat <- cbind(az)
    } else if (est_nm == "recorded_belief") {
      Xmat <- cbind(az, bz, d$previous)
    } else if (est_nm == "reconstructed_history") {
      Xmat <- cbind(az, rz, d$previous)
    } else if (est_nm == "policy_log") {
      Xmat <- cbind(az, pz, d$previous)
    } else if (est_nm == "policy_log_with_recon") {
      Xmat <- cbind(az, pz, rz, d$previous)
    } else if (est_nm == "ipw_known") {
      Xmat <- cbind(az, d$previous); w_use <- ipw$sw_known; ess_r <- ipw$ess_trunc_known
    } else if (est_nm == "ipw_estimated") {
      Xmat <- cbind(az, d$previous); w_use <- ipw$sw_est; ess_r <- ipw$ess_trunc_est
    } else if (est_nm == "oracle_state") {
      Xmat <- cbind(az, sz, d$previous)
    } else {
      stop("Unknown estimator: ", est_nm)
    }
    fr <- fit_wlogit_cr2_r(Xmat, d$outcome, d$person, w = w_use, focal = 2L)
    ed <- abs(fr$estimate - sub_ds$estimate[i])
    sd_d <- abs(fr$se - sub_ds$se[i])
    dfd <- abs(fr$df - sub_ds$df[i])
    cid <- max(abs(fr$ci_low - sub_ds$ci_low[i]), abs(fr$ci_high - sub_ds$ci_high[i]))
    essd <- abs(ess_r - sub_ds$ess_trunc[i])
    pass <- (ed < cfg[["validation_tolerances.r_glm_coef_atol"]]) &&
      (sd_d < cfg[["validation_tolerances.r_glm_se_atol"]]) &&
      (dfd < cfg[["validation_tolerances.r_glm_df_atol"]]) &&
      (cid < 1e-6) && (essd < 1e-6)
    rows_c[[length(rows_c) + 1L]] <- data.frame(
      dataset = ds_path, architecture = sub_ds$architecture[i],
      intercept = sub_ds$intercept[i], reliability = sub_ds$reliability[i],
      estimator = est_nm,
      julia_estimate = sub_ds$estimate[i], r_estimate = fr$estimate, estimate_diff = ed,
      julia_se = sub_ds$se[i], r_se = fr$se, se_diff = sd_d,
      julia_df = sub_ds$df[i], r_df = fr$df, df_diff = dfd,
      ci_diff = cid, ess_diff = essd,
      max_belief_rec_err = rec_chk[["max_b_err"]], max_recon_rec_err = rec_chk[["max_r_err"]],
      pass = pass, stringsAsFactors = FALSE
    )
  }
}
df_c <- do.call(rbind, rows_c)
write.csv(df_c, file.path(val_dir, paste0(prefix_out, "ext_c_refits.csv")), row.names = FALSE)
cat("  Extension C checks:", sum(df_c$pass), "/", nrow(df_c), "passed; max |coef diff| =", max(df_c$estimate_diff),
    "max |se diff| =", max(df_c$se_diff), "max |df diff| =", max(df_c$df_diff), "\n")
stopifnot(all(df_c$pass))

# ---------------------------------------------------------------------------
# 4. In Confirmatory Mode: Independently Recompute All Summary & Contrast CSVs
# ---------------------------------------------------------------------------
if (mode == "confirmatory") {
  cat("\n[4/4] Independently recomputing all confirmatory summary and paired-contrast tables...\n")
  out_dir <- file.path(ext_root, "outputs")
  sum_tol <- cfg[["validation_tolerances.r_summary_atol"]]
  sum_checks <- list()

  add_chk <- function(tbl, key_str, metric, jv, rv) {
    diff_v <- if (is.na(jv) && is.na(rv)) 0.0 else abs(jv - rv)
    sum_checks[[length(sum_checks) + 1L]] <<- data.frame(
      table = tbl, cell = key_str, metric = metric,
      julia_value = jv, r_value = rv, abs_diff = diff_v,
      pass = (!is.na(diff_v) && diff_v < sum_tol), stringsAsFactors = FALSE
    )
  }

  # 4a. Extension A summary & policy contrasts
  ra <- read.csv(file.path(out_dir, "ext_a_replications.csv"), stringsAsFactors = FALSE)
  sa <- read.csv(file.path(out_dir, "ext_a_summary.csv"), stringsAsFactors = FALSE)
  ca_con <- read.csv(file.path(out_dir, "ext_a_policy_contrasts.csv"), stringsAsFactors = FALSE)
  ra$valid_l <- as.logical(ra$valid)
  ra$cov_rebuilt <- ra$valid_l & is.finite(ra$lower) & is.finite(ra$upper) & (ra$lower <= ra$truth) & (ra$truth <= ra$upper)
  stopifnot(all(ra$cov_rebuilt == as.logical(ra$covered)))
  ra$cov_l <- ra$cov_rebuilt

  for (i in seq_len(nrow(sa))) {
    row <- sa[i, ]
    sub <- ra[ra$dgp == row$dgp & ra$spec == row$spec & ra$adaptivity == row$adaptivity & ra$parameter == row$parameter, ]
    stopifnot(length(unique(sub$replication)) == nrow(sub))
    good <- sub[sub$valid_l, ]
    key <- paste(row$spec, row$adaptivity, row$parameter, sep = "|")
    add_chk("ext_a_summary", key, "n_total", row$n_total, nrow(sub))
    add_chk("ext_a_summary", key, "n_valid", row$n_valid, nrow(good))
    add_chk("ext_a_summary", key, "mean_estimate", row$mean_estimate, mean(good$estimate))
    add_chk("ext_a_summary", key, "bias_vs_truth", row$bias_vs_truth, mean(good$estimate) - row$truth)
    add_chk("ext_a_summary", key, "empirical_sd", row$empirical_sd, sd(good$estimate))
    add_chk("ext_a_summary", key, "mean_se", row$mean_se, mean(good$se))
    add_chk("ext_a_summary", key, "coverage_valid", row$coverage_valid, sum(sub$valid_l & sub$cov_l) / nrow(good))
    add_chk("ext_a_summary", key, "coverage_unconditional", row$coverage_unconditional, sum(sub$valid_l & sub$cov_l) / nrow(sub))
  }

  for (i in seq_len(nrow(ca_con))) {
    row <- ca_con[i, ]
    s0 <- ra[ra$dgp == row$dgp & ra$spec == row$spec & ra$adaptivity == 0.0 & ra$parameter == row$parameter, ]
    s7 <- ra[ra$dgp == row$dgp & ra$spec == row$spec & ra$adaptivity == 0.70 & ra$parameter == row$parameter, ]
    s0 <- s0[order(s0$replication), ]; s7 <- s7[order(s7$replication), ]
    bv <- s0$valid_l & s7$valid_l
    diffs <- s7$estimate[bv] - s0$estimate[bv]
    cdiff <- as.integer(s7$valid_l & s7$cov_l) - as.integer(s0$valid_l & s0$cov_l)
    key <- paste(row$spec, row$parameter, sep = "|")
    add_chk("ext_a_contrasts", key, "paired_valid", row$paired_valid, sum(bv))
    add_chk("ext_a_contrasts", key, "mean_policy_shift", row$mean_policy_shift_adaptive_minus_random, mean(diffs))
    add_chk("ext_a_contrasts", key, "policy_shift_mcse", row$policy_shift_mcse, sd(diffs) / sqrt(sum(bv)))
    add_chk("ext_a_contrasts", key, "coverage_diff_unconditional", row$coverage_diff_unconditional, mean(cdiff))
  }

  # 4b. Extension B summary & paired contrasts
  rb <- read.csv(file.path(out_dir, "ext_b_replications.csv"), stringsAsFactors = FALSE)
  sb <- read.csv(file.path(out_dir, "ext_b_summary.csv"), stringsAsFactors = FALSE)
  cb_con <- read.csv(file.path(out_dir, "ext_b_paired_contrasts.csv"), stringsAsFactors = FALSE)
  rb$valid_l <- as.logical(rb$valid)
  rb$cov_rebuilt <- rb$valid_l & is.finite(rb$lower) & is.finite(rb$upper) & (rb$lower <= rb$truth) & (rb$truth <= rb$upper)
  stopifnot(all(rb$cov_rebuilt == as.logical(rb$covered)))
  rb$cov_l <- rb$cov_rebuilt

  for (i in seq_len(nrow(sb))) {
    row <- sb[i, ]
    sub <- rb[rb$lambda == row$lambda & rb$parameter == row$parameter, ]
    stopifnot(length(unique(sub$replication)) == nrow(sub))
    good <- sub[sub$valid_l, ]
    key <- paste(row$lambda, row$parameter, sep = "|")
    add_chk("ext_b_summary", key, "n_total", row$n_total, nrow(sub))
    add_chk("ext_b_summary", key, "n_valid", row$n_valid, nrow(good))
    add_chk("ext_b_summary", key, "mean_estimate", row$mean_estimate, mean(good$estimate))
    add_chk("ext_b_summary", key, "bias", row$bias, mean(good$estimate) - row$truth)
    add_chk("ext_b_summary", key, "empirical_sd", row$empirical_sd, sd(good$estimate))
    add_chk("ext_b_summary", key, "mean_se", row$mean_se, mean(good$se))
    add_chk("ext_b_summary", key, "coverage_valid", row$coverage_valid, sum(sub$valid_l & sub$cov_l) / nrow(good))
    add_chk("ext_b_summary", key, "coverage_unconditional", row$coverage_unconditional, sum(sub$valid_l & sub$cov_l) / nrow(sub))
  }

  for (i in seq_len(nrow(cb_con))) {
    row <- cb_con[i, ]
    s0 <- rb[rb$lambda == 0.0 & rb$parameter == row$parameter, ]
    s2 <- rb[rb$lambda == row$lambda & rb$parameter == row$parameter, ]
    s0 <- s0[order(s0$replication), ]; s2 <- s2[order(s2$replication), ]
    bv <- s0$valid_l & s2$valid_l
    diffs <- s2$estimate[bv] - s0$estimate[bv]
    cdiff <- as.integer(s2$valid_l & s2$cov_l) - as.integer(s0$valid_l & s0$cov_l)
    key <- paste(row$lambda, row$parameter, sep = "|")
    add_chk("ext_b_contrasts", key, "paired_valid", row$paired_valid, sum(bv))
    add_chk("ext_b_contrasts", key, "bias_difference", row$bias_difference, mean(diffs))
    add_chk("ext_b_contrasts", key, "bias_difference_mcse", row$bias_difference_mcse, sd(diffs) / sqrt(sum(bv)))
    add_chk("ext_b_contrasts", key, "coverage_difference_unconditional", row$coverage_difference_unconditional, mean(cdiff))
  }

  # 4c. Extension C summary
  rc <- read.csv(file.path(out_dir, "ext_c_replications.csv"), stringsAsFactors = FALSE)
  sc <- read.csv(file.path(out_dir, "ext_c_summary.csv"), stringsAsFactors = FALSE)
  rc$valid_l <- as.logical(rc$valid)
  rc$cov_rebuilt <- rc$valid_l & is.finite(rc$ci_low) & is.finite(rc$ci_high) & (rc$ci_low <= rc$truth_conditional) & (rc$truth_conditional <= rc$ci_high)
  stopifnot(all(rc$cov_rebuilt == as.logical(rc$covered_conditional)))
  rc$cov_l <- rc$cov_rebuilt

  for (i in seq_len(nrow(sc))) {
    row <- sc[i, ]
    sub <- rc[rc$architecture == row$architecture & rc$intercept == row$intercept &
                rc$reliability == row$reliability & rc$estimator == row$estimator, ]
    stopifnot(length(unique(sub$replication)) == nrow(sub))
    good <- sub[sub$valid_l, ]
    key <- paste(row$architecture, row$intercept, row$reliability, row$estimator, sep = "|")
    add_chk("ext_c_summary", key, "n_total", row$n_total, nrow(sub))
    add_chk("ext_c_summary", key, "n_valid", row$n_valid, nrow(good))
    add_chk("ext_c_summary", key, "mean_estimate", row$mean_estimate, mean(good$estimate))
    add_chk("ext_c_summary", key, "bias_conditional", row$bias_conditional, mean(good$estimate - good$truth_conditional))
    add_chk("ext_c_summary", key, "empirical_sd", row$empirical_sd, sd(good$estimate))
    add_chk("ext_c_summary", key, "mean_se", row$mean_se, mean(good$se))
    add_chk("ext_c_summary", key, "coverage_valid", row$coverage_valid, sum(sub$valid_l & sub$cov_l) / nrow(good))
    add_chk("ext_c_summary", key, "coverage_unconditional", row$coverage_unconditional, sum(sub$valid_l & sub$cov_l) / nrow(sub))
  }

  df_sum <- do.call(rbind, sum_checks)
  write.csv(df_sum, file.path(val_dir, "r_summary_checks.csv"), row.names = FALSE)
  cat("  Summary table checks:", sum(df_sum$pass), "/", nrow(df_sum), "passed; max |diff| =", max(df_sum$abs_diff), "\n")
  stopifnot(all(df_sum$pass))

  overall <- data.frame(
    component = c("Extension A fixed-data refits", "Extension B fixed-data refits", "Extension C fixed-data refits", "All summary & contrast tables"),
    total_checks = c(nrow(df_a), nrow(df_b), nrow(df_c), nrow(df_sum)),
    passed_checks = c(sum(df_a$pass), sum(df_b$pass), sum(df_c$pass), sum(df_sum$pass)),
    max_abs_discrepancy = c(max(df_a$estimate_diff, na.rm = TRUE), max(df_b$estimate_diff, na.rm = TRUE),
                            max(df_c$estimate_diff, na.rm = TRUE), max(df_sum$abs_diff, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
  write.csv(overall, file.path(val_dir, "validation_summary.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(log_dir, "r_sessionInfo.txt"))
}

cat("\nALL INDEPENDENT R VALIDATION CHECKS PASSED.\n")
