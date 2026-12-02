module ExtensionC

using LinearAlgebra
using Random
using Statistics
using Printf
using ..CommonUtils

export simulate_ext_c_spaced, simulate_ext_c_tutor, fit_all_ext_c,
       write_ext_c_dataset, summarize_ext_c

function simulate_ext_c_spaced(
    cc::Dict{String, Any},
    seed::Int,
    intercept::Float64,
    reliability::Float64,
)
    cs = cc["spaced"]
    adaptivity = Float64(cc["adaptivity"])
    n_people = Int(cs["learners"])
    n_items = Int(cs["items_per_learner"])
    tmax = Int(cs["opportunities"])
    npairs = n_people * n_items
    ntot = npairs * tmax

    rng = Xoshiro(seed)
    sd_ab = Float64(cs["ability_sd"])
    sd_df = Float64(cs["difficulty_sd"])
    sd_res = Float64(cs["residual_init_sd"])
    var_pop = sd_ab^2 + sd_df^2 + sd_res^2
    sigma_diag = sqrt(var_pop * (1.0 - reliability) / reliability)

    ab = sd_ab .* randn(rng, n_people)
    df = sd_df .* randn(rng, n_items)
    er = sd_res .* randn(rng, npairs)
    e_plat = randn(rng, npairs)
    e_ana = randn(rng, npairs)

    M = zeros(Float64, npairs)
    person_pair = zeros(Int, npairs)
    item_pair = zeros(Int, npairs)
    for pair in 1:npairs
        i = div(pair - 1, n_items) + 1
        j = mod(pair - 1, n_items) + 1
        person_pair[pair] = i
        item_pair[pair] = j
        M[pair] = ab[i] - df[j] + er[pair]
    end
    z0_plat = M .+ sigma_diag .* e_plat
    z0_ana = M .+ sigma_diag .* e_ana
    B = copy(z0_plat)
    R = copy(z0_ana)
    prev = zeros(Float64, npairs)

    ep = randn(rng, npairs, tmax)
    ea = randn(rng, npairs, tmax)
    uy = rand(rng, npairs, tmax)
    eproc = randn(rng, npairs, tmax)

    pi = Float64(cs["plan_intercept"])
    pv = Float64(cs["plan_prev_coef"])
    pn = Float64(cs["plan_noise_sd"])
    en = Float64(cs["enactment_noise_sd"])
    bd = Float64(cs["true_delay_coef"])
    bs = Float64(cs["true_state_coef"])
    bv = Float64(cs["true_prev_coef"])
    phi = Float64(cs["true_retention"])
    ms0 = Float64(cs["true_success_inc"])
    mf1 = Float64(cs["true_failure_inc"])
    proc_sd = Float64(cs["process_noise_sd"])
    br = Float64(cs["platform_retention"])
    bs0 = Float64(cs["platform_success_inc"])
    bf1 = Float64(cs["platform_failure_inc"])
    rr = Float64(cs["recon_retention"])
    rs0 = Float64(cs["recon_success_inc"])
    rf1 = Float64(cs["recon_failure_inc"])
    lo, hi = Float64(cs["state_clip"][1]), Float64(cs["state_clip"][2])

    person = Vector{Int}(undef, ntot)
    item = Vector{Int}(undef, ntot)
    opp = Vector{Int}(undef, ntot)
    state_col = Vector{Float64}(undef, ntot)
    belief_col = Vector{Float64}(undef, ntot)
    recon_col = Vector{Float64}(undef, ntot)
    plan_col = Vector{Float64}(undef, ntot)
    actual_col = Vector{Float64}(undef, ntot)
    prev_col = Vector{Float64}(undef, ntot)
    outcome_col = Vector{Float64}(undef, ntot)
    z0p_col = Vector{Float64}(undef, ntot)
    z0a_col = Vector{Float64}(undef, ntot)

    idx = 0
    @inbounds for t in 1:tmax
        for p in 1:npairs
            idx += 1
            pl = pi + adaptivity * B[p] + pv * prev[p] + pn * ep[p, t]
            ac = pl + en * ea[p, t]
            eta = intercept + bd * ac + bs * M[p] + bv * prev[p]
            fail = uy[p, t] < logistic(eta) ? 1.0 : 0.0
            succ = 1.0 - fail

            person[idx] = person_pair[p]
            item[idx] = item_pair[p]
            opp[idx] = t
            state_col[idx] = M[p]
            belief_col[idx] = B[p]
            recon_col[idx] = R[p]
            plan_col[idx] = pl
            actual_col[idx] = ac
            prev_col[idx] = prev[p]
            outcome_col[idx] = fail
            z0p_col[idx] = z0_plat[p]
            z0a_col[idx] = z0_ana[p]

            M[p] = clamp(phi * M[p] + ms0 * succ + mf1 * fail + proc_sd * eproc[p, t], lo, hi)
            B[p] = clamp(br * B[p] + bs0 * succ + bf1 * fail, lo, hi)
            R[p] = clamp(rr * R[p] + rs0 * succ + rf1 * fail, lo, hi)
            prev[p] = fail
        end
    end

    Dict{Symbol, Any}(
        :architecture => "spaced",
        :intercept => intercept,
        :reliability => reliability,
        :person => person,
        :item => item,
        :opportunity => opp,
        :state => state_col,
        :belief => belief_col,
        :recon => recon_col,
        :plan => plan_col,
        :actual => actual_col,
        :previous => prev_col,
        :outcome => outcome_col,
        :z0_plat => z0p_col,
        :z0_ana => z0a_col,
    )
end

function simulate_ext_c_tutor(
    cc::Dict{String, Any},
    seed::Int,
    intercept::Float64,
    reliability::Float64,
)
    ct = cc["tutor"]
    adaptivity = Float64(cc["adaptivity"])
    n_people = Int(ct["learners"])
    n_skills = Int(ct["skills_per_learner"])
    tmax = Int(ct["opportunities"])
    npairs = n_people * n_skills
    ntot = npairs * tmax

    rng = Xoshiro(seed)
    gmean = Float64(ct["grand_mean_init"])
    sd_ab = Float64(ct["ability_sd"])
    sd_ch = Float64(ct["challenge_sd"])
    sd_res = Float64(ct["residual_init_sd"])
    var_pop = sd_ab^2 + sd_ch^2 + sd_res^2
    sigma_diag = sqrt(var_pop * (1.0 - reliability) / reliability)

    ab = sd_ab .* randn(rng, n_people)
    ch = sd_ch .* randn(rng, n_skills)
    er = sd_res .* randn(rng, npairs)
    e_plat = randn(rng, npairs)
    e_ana = randn(rng, npairs)

    theta = zeros(Float64, npairs)
    person_pair = zeros(Int, npairs)
    skill_pair = zeros(Int, npairs)
    for pair in 1:npairs
        i = div(pair - 1, n_skills) + 1
        j = mod(pair - 1, n_skills) + 1
        person_pair[pair] = i
        skill_pair[pair] = j
        theta[pair] = gmean + ab[i] - ch[j] + er[pair]
    end
    z0_plat = theta .+ sigma_diag .* e_plat
    z0_ana = theta .+ sigma_diag .* e_ana
    B = copy(z0_plat)
    R = copy(z0_ana)
    prev = fill(0.50, npairs)

    ep = randn(rng, npairs, tmax)
    ea = randn(rng, npairs, tmax)
    uy = rand(rng, npairs, tmax)

    poff = Float64(ct["plan_offset"])
    pn = Float64(ct["plan_noise_sd"])
    en = Float64(ct["enactment_noise_sd"])
    gstep = Float64(ct["difficulty_grid_step"])
    dlo, dhi = Float64(ct["difficulty_clip"][1]), Float64(ct["difficulty_clip"][2])
    tg = Float64(ct["true_gain"])
    td = Float64(ct["true_drift"])
    pg = Float64(ct["platform_gain"])
    pd = Float64(ct["platform_drift"])
    rg = Float64(ct["recon_gain"])
    rd = Float64(ct["recon_drift"])
    slo, shi = Float64(ct["state_clip"][1]), Float64(ct["state_clip"][2])

    person = Vector{Int}(undef, ntot)
    item = Vector{Int}(undef, ntot)
    opp = Vector{Int}(undef, ntot)
    state_col = Vector{Float64}(undef, ntot)
    belief_col = Vector{Float64}(undef, ntot)
    recon_col = Vector{Float64}(undef, ntot)
    plan_col = Vector{Float64}(undef, ntot)
    actual_col = Vector{Float64}(undef, ntot)
    prev_col = Vector{Float64}(undef, ntot)
    outcome_col = Vector{Float64}(undef, ntot)
    z0p_col = Vector{Float64}(undef, ntot)
    z0a_col = Vector{Float64}(undef, ntot)

    idx = 0
    @inbounds for t in 1:tmax
        for p in 1:npairs
            idx += 1
            pl = clamp(adaptivity * B[p] + poff + pn * ep[p, t], dlo, dhi)
            ac = round(clamp(pl + en * ea[p, t], dlo, dhi) / gstep) * gstep
            psucc = logistic(intercept + theta[p] - ac)
            succ = uy[p, t] < psucc ? 1.0 : 0.0
            err = 1.0 - succ

            person[idx] = person_pair[p]
            item[idx] = skill_pair[p]
            opp[idx] = t
            state_col[idx] = theta[p]
            belief_col[idx] = B[p]
            recon_col[idx] = R[p]
            plan_col[idx] = pl
            actual_col[idx] = ac
            prev_col[idx] = prev[p]
            outcome_col[idx] = err
            z0p_col[idx] = z0_plat[p]
            z0a_col[idx] = z0_ana[p]

            theta[p] = clamp(theta[p] + tg * (succ - psucc) + td, slo, shi)
            p_bel = logistic(intercept + B[p] - ac)
            B[p] = clamp(B[p] + pg * (succ - p_bel) + pd, slo, shi)
            p_rec = logistic(intercept + R[p] - ac)
            R[p] = clamp(R[p] + rg * (succ - p_rec) + rd, slo, shi)
            prev[p] = succ
        end
    end

    Dict{Symbol, Any}(
        :architecture => "tutor",
        :intercept => intercept,
        :reliability => reliability,
        :person => person,
        :item => item,
        :opportunity => opp,
        :state => state_col,
        :belief => belief_col,
        :recon => recon_col,
        :plan => plan_col,
        :actual => actual_col,
        :previous => prev_col,
        :outcome => outcome_col,
        :z0_plat => z0p_col,
        :z0_ana => z0a_col,
    )
end

@inline function tutor_grid_prob(d::Float64, mu::Float64, sig::Float64, lo::Float64, hi::Float64, step::Float64)
    half = 0.5 * step
    p = if d <= lo + 1.0e-9
        norm_cdf((lo + half - mu) / sig)
    elseif d >= hi - 1.0e-9
        1.0 - norm_cdf((hi - half - mu) / sig)
    else
        norm_cdf((d + half - mu) / sig) - norm_cdf((d - half - mu) / sig)
    end
    max(p, 1.0e-15)
end

function compute_ipw_ext_c(data::Dict{Symbol, Any}, cc::Dict{String, Any})
    arch = String(data[:architecture])
    actual = data[:actual]::Vector{Float64}
    plan = data[:plan]::Vector{Float64}
    belief = data[:belief]::Vector{Float64}
    prev = data[:previous]::Vector{Float64}
    n = length(actual)
    wlo = Float64(cc["ipw_weight_lower"])
    whi = Float64(cc["ipw_weight_upper"])

    X_num = hcat(ones(Float64, n), prev)
    b_num = (X_num' * X_num) \ (X_num' * actual)
    mu_num = X_num * b_num
    sig_num = sqrt(mean((actual .- mu_num) .^ 2))

    X_den = hcat(ones(Float64, n), plan, belief, prev)
    b_den = (X_den' * X_den) \ (X_den' * actual)
    mu_den = X_den * b_den
    sig_den = sqrt(mean((actual .- mu_den) .^ 2))

    sw_raw_known = Vector{Float64}(undef, n)
    sw_raw_est = Vector{Float64}(undef, n)

    if arch == "spaced"
        sig_true = Float64(cc["spaced"]["enactment_noise_sd"])
        @inbounds for i in 1:n
            lf_num = -log(sig_num) - 0.5 * ((actual[i] - mu_num[i]) / sig_num)^2
            lf_den0 = -log(sig_true) - 0.5 * ((actual[i] - plan[i]) / sig_true)^2
            lf_dene = -log(sig_den) - 0.5 * ((actual[i] - mu_den[i]) / sig_den)^2
            sw_raw_known[i] = exp(clamp(lf_num - lf_den0, -30.0, 30.0))
            sw_raw_est[i] = exp(clamp(lf_num - lf_dene, -30.0, 30.0))
        end
    else
        ct = cc["tutor"]
        sig_true = Float64(ct["enactment_noise_sd"])
        lo, hi = Float64(ct["difficulty_clip"][1]), Float64(ct["difficulty_clip"][2])
        step = Float64(ct["difficulty_grid_step"])
        @inbounds for i in 1:n
            p_num = tutor_grid_prob(actual[i], mu_num[i], sig_num, lo, hi, step)
            p_den0 = tutor_grid_prob(actual[i], plan[i], sig_true, lo, hi, step)
            p_dene = tutor_grid_prob(actual[i], mu_den[i], sig_den, lo, hi, step)
            sw_raw_known[i] = clamp(p_num / p_den0, 1.0e-12, 1.0e12)
            sw_raw_est[i] = clamp(p_num / p_dene, 1.0e-12, 1.0e12)
        end
    end

    sw_known = clamp.(sw_raw_known, wlo, whi)
    sw_est = clamp.(sw_raw_est, wlo, whi)

    kish_ess(w) = (sum(w)^2) / sum(abs2, w)
    trunc_frac(w) = mean((w .< wlo) .| (w .> whi))

    (
        sw_known = sw_known,
        sw_est = sw_est,
        ess_raw_known = kish_ess(sw_raw_known),
        ess_trunc_known = kish_ess(sw_known),
        trunc_frac_known = trunc_frac(sw_raw_known),
        ess_raw_est = kish_ess(sw_raw_est),
        ess_trunc_est = kish_ess(sw_est),
        trunc_frac_est = trunc_frac(sw_raw_est),
    )
end

function fit_all_ext_c(data::Dict{Symbol, Any}, cc::Dict{String, Any})
    arch = String(data[:architecture])
    actual = data[:actual]::Vector{Float64}
    plan = data[:plan]::Vector{Float64}
    belief = data[:belief]::Vector{Float64}
    recon = data[:recon]::Vector{Float64}
    state = data[:state]::Vector{Float64}
    prev = data[:previous]::Vector{Float64}
    outcome = data[:outcome]::Vector{Float64}
    clusters = data[:person]::Vector{Int}
    n = length(actual)

    action_z, scale_a = standardize_vec(actual)
    plan_z, _ = standardize_vec(plan)
    belief_z, _ = standardize_vec(belief)
    recon_z, _ = standardize_vec(recon)
    state_z, _ = standardize_vec(state)

    raw_beta_e = arch == "spaced" ? Float64(cc["spaced"]["true_delay_coef"]) : 1.0
    raw_beta_s = arch == "spaced" ? abs(Float64(cc["spaced"]["true_state_coef"])) : 1.0
    truth_cond = raw_beta_e * scale_a

    # Residual variance of true latent state given (1, plan, previous) for S10.1 diagnostic
    Xp = hcat(ones(Float64, n), plan, prev)
    bp = (Xp' * Xp) \ (Xp' * state)
    resid_state_var = var(state .- Xp * bp)
    c_zla = 16.0 * sqrt(3.0) / (15.0 * pi)
    zla_benchmark = truth_cond / sqrt(1.0 + (c_zla^2) * (raw_beta_s^2) * resid_state_var)

    ipw = compute_ipw_ext_c(data, cc)

    max_it = Int(cc["glm_max_iterations"])
    stol = Float64(cc["glm_step_tolerance"])
    gtol = Float64(cc["glm_gradient_tolerance"])
    fbound = Float64(cc["glm_focal_boundary"])

    specs = Tuple{String, Matrix{Float64}, Union{Nothing, Vector{Float64}}, Float64, Float64, Float64}[
        ("marginal", reshape(action_z, n, 1), nothing, Float64(n), Float64(n), 0.0),
        ("recorded_belief", hcat(action_z, belief_z, prev), nothing, Float64(n), Float64(n), 0.0),
        ("reconstructed_history", hcat(action_z, recon_z, prev), nothing, Float64(n), Float64(n), 0.0),
        ("policy_log", hcat(action_z, plan_z, prev), nothing, Float64(n), Float64(n), 0.0),
    ]
    if arch == "tutor"
        push!(specs, ("policy_log_with_recon", hcat(action_z, plan_z, recon_z, prev), nothing, Float64(n), Float64(n), 0.0))
    end
    push!(specs, ("ipw_known", hcat(action_z, prev), ipw.sw_known, ipw.ess_raw_known, ipw.ess_trunc_known, ipw.trunc_frac_known))
    push!(specs, ("ipw_estimated", hcat(action_z, prev), ipw.sw_est, ipw.ess_raw_est, ipw.ess_trunc_est, ipw.trunc_frac_est))
    push!(specs, ("oracle_state", hcat(action_z, state_z, prev), nothing, Float64(n), Float64(n), 0.0))

    out_rate = mean(outcome)
    rows = NamedTuple[]
    for (label, Xmat, wvec, ess_raw, ess_tr, tr_frac) in specs
        fit = weighted_logistic_cr2_satt(
            Xmat, outcome, clusters;
            weights = wvec,
            focal_col = 2,
            max_iter = max_it,
            step_tol = stol,
            grad_tol = gtol,
            focal_boundary = fbound,
        )
        cov_cond = fit.valid && (fit.ci_low <= truth_cond <= fit.ci_high)
        cov_zla = fit.valid && (fit.ci_low <= zla_benchmark <= fit.ci_high)
        push!(rows, (
            estimator = label,
            truth_conditional = truth_cond,
            zla_attenuated_benchmark = zla_benchmark,
            resid_state_var_given_plan = resid_state_var,
            action_sd = scale_a,
            outcome_rate = out_rate,
            estimate = fit.estimate,
            se = fit.se,
            df = fit.df,
            ci_low = fit.ci_low,
            ci_high = fit.ci_high,
            valid = fit.valid,
            status = fit.status,
            covered_conditional = cov_cond,
            covered_zla = cov_zla,
            sign_error = fit.valid && (fit.estimate < 0.0),
            ess_raw = ess_raw,
            ess_trunc = ess_tr,
            trunc_frac = tr_frac,
        ))
    end
    rows
end

function write_ext_c_dataset(path::AbstractString, data::Dict{Symbol, Any})
    n = length(data[:actual])
    rows = [
        (
            architecture = String(data[:architecture]),
            intercept = Float64(data[:intercept]),
            reliability = Float64(data[:reliability]),
            person = data[:person][i],
            item = data[:item][i],
            opportunity = data[:opportunity][i],
            state = data[:state][i],
            belief = data[:belief][i],
            recon = data[:recon][i],
            plan = data[:plan][i],
            actual = data[:actual][i],
            previous = data[:previous][i],
            outcome = data[:outcome][i],
            z0_plat = data[:z0_plat][i],
            z0_ana = data[:z0_ana][i],
        )
        for i in 1:n
    ]
    write_csv(path, rows)
end

function summarize_ext_c(rep_rows::Vector{<:NamedTuple})
    summary_rows = NamedTuple[]
    # Group in deterministic order by architecture, intercept, reliability, estimator
    archs = unique(r.architecture for r in rep_rows)
    for arch in archs
        sub_a = filter(r -> r.architecture == arch, rep_rows)
        intercepts = unique(r.intercept for r in sub_a)
        rels = unique(r.reliability for r in sub_a)
        ests_names = unique(r.estimator for r in sub_a)
        for b0 in intercepts, rel in rels, est_name in ests_names
            sub = filter(r -> r.intercept == b0 && r.reliability == rel && r.estimator == est_name, sub_a)
            isempty(sub) && continue
            ntot = length(sub)
            val_sub = filter(r -> r.valid, sub)
            nval = length(val_sub)
            ests = [r.estimate for r in val_sub]
            truths = [r.truth_conditional for r in val_sub]
            zlas = [r.zla_attenuated_benchmark for r in val_sub]
            ses = [r.se for r in val_sub]
            dfs = [r.df for r in val_sub]

            cov_cond = [r.valid && r.covered_conditional for r in sub]
            cov_zla = [r.valid && r.covered_zla for r in sub]
            sign_errs = [r.valid && r.sign_error for r in val_sub]

            mean_truth = mean(r.truth_conditional for r in sub)
            mean_zla = mean(r.zla_attenuated_benchmark for r in sub)
            mean_est = nval > 0 ? mean(ests) : NaN
            mean_bias = nval > 0 ? mean(ests .- truths) : NaN
            mean_bias_zla = nval > 0 ? mean(ests .- zlas) : NaN
            emp_sd = nval > 1 ? std(ests) : NaN
            bias_sd = nval > 1 ? std(ests .- truths) : NaN
            mean_se = nval > 0 ? mean(ses) : NaN
            pc = nval > 0 ? sum(cov_cond) / nval : NaN
            pu = sum(cov_cond) / ntot
            pz_u = sum(cov_zla) / ntot

            push!(summary_rows, (
                architecture = arch,
                intercept = b0,
                reliability = rel,
                estimator = est_name,
                n_total = ntot,
                n_valid = nval,
                n_failed = ntot - nval,
                mean_outcome_rate = mean(r.outcome_rate for r in sub),
                mean_resid_state_var = mean(r.resid_state_var_given_plan for r in sub),
                mean_truth_conditional = mean_truth,
                mean_zla_benchmark = mean_zla,
                mean_estimate = mean_est,
                bias_conditional = mean_bias,
                bias_conditional_mcse = nval > 1 ? bias_sd / sqrt(nval) : NaN,
                bias_vs_zla = mean_bias_zla,
                empirical_sd = emp_sd,
                mean_se = mean_se,
                se_sd_ratio = emp_sd > 0 ? mean_se / emp_sd : NaN,
                mean_df = nval > 0 ? mean(dfs) : NaN,
                coverage_valid = pc,
                coverage_valid_mcse = nval > 0 ? sqrt(pc * (1.0 - pc) / nval) : NaN,
                coverage_unconditional = pu,
                coverage_unconditional_mcse = sqrt(pu * (1.0 - pu) / ntot),
                coverage_zla_unconditional = pz_u,
                sign_error_rate_valid = nval > 0 ? mean(sign_errs) : NaN,
                mean_ess_raw = mean(r.ess_raw for r in sub),
                mean_ess_trunc = mean(r.ess_trunc for r in sub),
                mean_trunc_frac = mean(r.trunc_frac for r in sub),
            ))
        end
    end
    summary_rows
end

end
