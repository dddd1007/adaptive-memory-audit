module ExtensionA

using LinearAlgebra
using Random
using Statistics
using Printf
using ..CommonUtils

export ExtADataset, simulate_ext_a_pair, fit_ext_a, objective_ext_a,
       write_ext_a_dataset, read_ext_a_dataset, compute_ext_a_pseudotrue,
       summarize_ext_a

struct ExtADataset
    z0::Vector{Float64}
    plan::Matrix{Float64}
    action::Matrix{Float64}
    y::Matrix{Int8}
    adaptivity::Float64
    process_noise_sd::Float64
end

"""
Simulate a common-random-numbers pair (or single adaptivity) of spaced-retrieval
dynamic datasets. Pre-draws all Gaussian and Uniform arrays before policy/outcome
evolution so that a = 0.0 and a = 0.70 share identical learners, items, initial
states, plan/action shocks, uniform response draws, and process innovations.
When n_super > 1, stacks n_super independent (learners x items) blocks to preserve
the exact crossed variance structure in large-sample pseudo-true calibration.
"""
function simulate_ext_a_from_draws(
    ca::Dict{String, Any},
    z0::Vector{Float64},
    ep::Matrix{Float64},
    ea::Matrix{Float64},
    uy::Matrix{Float64},
    eproc::Matrix{Float64},
    adaptivity::Float64,
    proc_sd::Float64,
)
    nseq, tmax = size(ep)
    pi::Float64 = Float64(ca["plan_intercept"])
    pv::Float64 = Float64(ca["plan_prev_coef"])
    pn::Float64 = Float64(ca["plan_noise_sd"])
    en::Float64 = Float64(ca["enactment_noise_sd"])
    br::Float64 = Float64(ca["platform_retention"])
    bs0::Float64 = Float64(ca["platform_success_inc"])
    bf1::Float64 = Float64(ca["platform_failure_inc"])
    blo::Float64 = Float64(ca["belief_clip"][1])
    bhi::Float64 = Float64(ca["belief_clip"][2])

    b0::Float64 = Float64(ca["true_intercept"])
    bd::Float64 = Float64(ca["true_delay_coef"])
    bs::Float64 = Float64(ca["true_state_coef"])
    bv::Float64 = Float64(ca["true_prev_coef"])
    phi::Float64 = Float64(ca["true_retention"])
    ms0::Float64 = Float64(ca["true_success_inc"])
    mf1::Float64 = Float64(ca["true_failure_inc"])
    mlo::Float64 = Float64(ca["state_clip"][1])
    mhi::Float64 = Float64(ca["state_clip"][2])

    M = copy(z0)
    B = copy(z0)
    V = zeros(Float64, nseq)
    plan = zeros(Float64, nseq, tmax)
    action = zeros(Float64, nseq, tmax)
    y = zeros(Int8, nseq, tmax)

    @inbounds for t in 1:tmax, i in 1:nseq
        p_it = pi + adaptivity * B[i] + pv * V[i] + pn * ep[i, t]
        a_it = p_it + en * ea[i, t]
        plan[i, t] = p_it
        action[i, t] = a_it
        eta = b0 + bd * a_it + bs * M[i] + bv * V[i]
        y_it = uy[i, t] < logistic(eta) ? Int8(1) : Int8(0)
        y[i, t] = y_it
        inc_m = y_it == 0 ? ms0 : mf1
        inc_b = y_it == 0 ? bs0 : bf1
        M[i] = clamp(phi * M[i] + inc_m + proc_sd * eproc[i, t], mlo, mhi)
        B[i] = clamp(br * B[i] + inc_b, blo, bhi)
        V[i] = Float64(y_it)
    end

    ExtADataset(copy(z0), plan, action, y, adaptivity, proc_sd)
end

function predraw_ext_a(ca::Dict{String, Any}, seed::Int; n_super::Int = 1)
    rng = Xoshiro(seed)
    n_people = Int(ca["learners"])
    n_items = Int(ca["items_per_learner"])
    tmax = Int(ca["opportunities"])
    block_seq = n_people * n_items
    nseq = n_super * block_seq

    sd_ab = Float64(ca["ability_sd"])
    sd_df = Float64(ca["difficulty_sd"])
    sd_res = Float64(ca["residual_init_sd"])

    z0 = zeros(Float64, nseq)
    offset = 0
    for _ in 1:n_super
        ab = sd_ab .* randn(rng, n_people)
        df = sd_df .* randn(rng, n_items)
        er = sd_res .* randn(rng, block_seq)
        for pair in 1:block_seq
            i = div(pair - 1, n_items) + 1
            j = mod(pair - 1, n_items) + 1
            z0[offset + pair] = ab[i] - df[j] + er[pair]
        end
        offset += block_seq
    end
    ep = randn(rng, nseq, tmax)
    ea = randn(rng, nseq, tmax)
    uy = rand(rng, nseq, tmax)
    eproc = randn(rng, nseq, tmax)
    (z0 = z0, ep = ep, ea = ea, uy = uy, eproc = eproc)
end

function simulate_ext_a_pair(ca::Dict{String, Any}, seed::Int; proc_sd::Float64 = 0.0, n_super::Int = 1)
    draws = predraw_ext_a(ca, seed; n_super = n_super)
    Dict(
        Float64(a) => simulate_ext_a_from_draws(
            ca, draws.z0, draws.ep, draws.ea, draws.uy, draws.eproc, Float64(a), proc_sd
        )
        for a in ca["adaptivities"]
    )
end

"""
Evaluate NLL, analytic gradient, Gauss-Newton preconditioner, and per-sequence
score matrix for Extension A working models:
  mode == :fixed4 -> theta = [bd, bs, bv, gamma]
  mode == :joint5 -> theta = [b0, bd, bs, bv, gamma]
  mode == :joint6 -> theta = [b0, bd, bs, bv, gamma, log_kappa]
"""
function objective_ext_a(
    theta::AbstractVector{<:Real},
    d::ExtADataset,
    ca::Dict{String, Any};
    mode::Symbol = :joint5,
    inc_suc_base::Float64 = Float64(ca["true_success_inc"]),
    inc_fail_base::Float64 = Float64(ca["true_failure_inc"]),
    derivatives::Bool = true,
    return_seq_scores::Bool = false,
)
    mlo::Float64 = Float64(ca["state_clip"][1])
    mhi::Float64 = Float64(ca["state_clip"][2])
    dim = length(theta)
    b0::Float64 = 0.0
    bd::Float64 = 0.0
    bs::Float64 = 0.0
    bv::Float64 = 0.0
    gamma::Float64 = 0.0
    kappa::Float64 = 1.0
    if mode === :fixed4
        @assert dim == 4
        b0 = Float64(ca["true_intercept"])::Float64
        bd = Float64(theta[1])
        bs = Float64(theta[2])
        bv = Float64(theta[3])
        gamma = Float64(theta[4])
        kappa = 1.0
    elseif mode === :joint5
        @assert dim == 5
        b0 = Float64(theta[1])
        bd = Float64(theta[2])
        bs = Float64(theta[3])
        bv = Float64(theta[4])
        gamma = Float64(theta[5])
        kappa = 1.0
    elseif mode === :joint6
        @assert dim == 6
        b0 = Float64(theta[1])
        bd = Float64(theta[2])
        bs = Float64(theta[3])
        bv = Float64(theta[4])
        gamma = Float64(theta[5])
        log_k = clamp(Float64(theta[6]), -12.0, 12.0)
        kappa = exp(log_k)
    else
        error("Unsupported Extension A mode: $mode")
    end

    phi::Float64 = logistic(gamma)
    dp::Float64 = phi * (1.0 - phi)
    inc_suc::Float64 = kappa * inc_suc_base
    inc_fail::Float64 = kappa * inc_fail_base

    nseq, tmax = size(d.y)
    nll = 0.0
    grad = zeros(Float64, dim)
    gn = zeros(Float64, dim, dim)
    seq_scores = return_seq_scores ? zeros(Float64, nseq, dim) : zeros(Float64, 0, 0)
    jvec = zeros(Float64, dim)

    @inbounds for i in 1:nseq
        m = d.z0[i]
        dm_dg = 0.0
        dm_dlk = 0.0
        v = 0.0
        for t in 1:tmax
            yt = Int(d.y[i, t])
            ait = d.action[i, t]
            eta = b0 + bd * ait + bs * m + bv * v
            nll -= logbern(yt, eta)
            if derivatives
                py = logistic(eta)
                res = Float64(yt) - py
                w = py * (1.0 - py)
                if mode === :fixed4
                    jvec[1] = ait
                    jvec[2] = m
                    jvec[3] = v
                    jvec[4] = bs * dm_dg
                elseif mode === :joint5
                    jvec[1] = 1.0
                    jvec[2] = ait
                    jvec[3] = m
                    jvec[4] = v
                    jvec[5] = bs * dm_dg
                else
                    jvec[1] = 1.0
                    jvec[2] = ait
                    jvec[3] = m
                    jvec[4] = v
                    jvec[5] = bs * dm_dg
                    jvec[6] = bs * dm_dlk
                end
                for u in 1:dim
                    gu = -res * jvec[u]
                    grad[u] += gu
                    if return_seq_scores
                        seq_scores[i, u] += gu
                    end
                    for z in 1:dim
                        gn[u, z] += w * jvec[u] * jvec[z]
                    end
                end
            end
            inc = yt == 0 ? inc_suc : inc_fail
            raw = phi * m + inc
            if mlo < raw < mhi
                new_dg = dp * m + phi * dm_dg
                new_dlk = phi * dm_dlk + inc
                m = raw
                dm_dg = new_dg
                dm_dlk = new_dlk
            else
                m = clamp(raw, mlo, mhi)
                dm_dg = 0.0
                dm_dlk = 0.0
            end
            v = Float64(yt)
        end
    end
    (nll = nll, grad = grad, gn = gn, seq_scores = seq_scores)
end

function exact_hessian_ext_a(
    theta::Vector{Float64},
    d::ExtADataset,
    ca::Dict{String, Any};
    mode::Symbol = :joint5,
    inc_suc_base::Float64 = Float64(ca["true_success_inc"]),
    inc_fail_base::Float64 = Float64(ca["true_failure_inc"]),
    step::Float64 = Float64(ca["hessian_step"]),
)
    dim = length(theta)
    H = zeros(Float64, dim, dim)
    for j in 1:dim
        delta = zeros(Float64, dim)
        delta[j] = step
        gp = objective_ext_a(theta .+ delta, d, ca; mode = mode, inc_suc_base = inc_suc_base, inc_fail_base = inc_fail_base).grad
        gm = objective_ext_a(theta .- delta, d, ca; mode = mode, inc_suc_base = inc_suc_base, inc_fail_base = inc_fail_base).grad
        H[:, j] = (gp .- gm) ./ (2.0 * step)
    end
    Matrix(Symmetric(0.5 .* (H .+ H')))
end

function starts_ext_a(mode::Symbol)
    if mode === :fixed4
        return [
            [0.20, -0.50, 0.30, logit(0.70)],
            [0.45, -0.85, 0.60, logit(0.85)],
            [0.05, -0.25, 0.10, logit(0.45)],
        ]
    elseif mode === :joint5
        return [
            [-2.20, 0.20, -0.50, 0.30, logit(0.70)],
            [-2.80, 0.45, -0.85, 0.60, logit(0.85)],
            [-1.80, 0.05, -0.25, 0.10, logit(0.45)],
        ]
    elseif mode === :joint6
        return [
            [-2.30, 0.22, -0.50, 0.30, logit(0.72), log(0.95)],
            [-2.70, 0.40, -0.80, 0.55, logit(0.84), log(1.25)],
            [-1.95, 0.08, -0.30, 0.12, logit(0.50), log(0.70)],
        ]
    else
        error("Unsupported mode: $mode")
    end
end

function optimize_ext_a_start(
    x0::Vector{Float64},
    d::ExtADataset,
    ca::Dict{String, Any},
    mode::Symbol,
    inc_suc_base::Float64,
    inc_fail_base::Float64,
)
    x = copy(x0)
    max_iter = Int(ca["max_iterations"])
    nseq_scale = max(1.0, size(d.y, 1) / 600.0)
    gtol = Float64(ca["gradient_tolerance"]) * nseq_scale
    reason = "maximum_iterations"
    iters = 0
    for iter in 1:max_iter
        iters = iter
        res = objective_ext_a(x, d, ca; mode = mode, inc_suc_base = inc_suc_base, inc_fail_base = inc_fail_base)
        f, g, gn = res.nll, res.grad, res.gn
        if !(isfinite(f) && all(isfinite, g) && all(isfinite, gn))
            reason = "nonfinite"
            break
        end
        gmax = maximum(abs.(g))
        if gmax < 0.01 * gtol
            reason = "gradient"
            break
        end
        # Use Gauss-Newton globally and exact central-difference Hessian near stationarity
        H_work = gmax < 0.5 * nseq_scale ? exact_hessian_ext_a(x, d, ca; mode = mode, inc_suc_base = inc_suc_base, inc_fail_base = inc_fail_base) : gn
        ev = eigvals(Symmetric(H_work))
        shift = max(0.0, 1.0e-4 - minimum(ev))
        step = -(Symmetric(H_work) + shift * I) \ g
        if norm(step) > 2.5
            step .*= 2.5 / norm(step)
        end
        slope = dot(g, step)
        if slope >= 0.0
            step = -g ./ max(norm(g), 1.0)
            slope = dot(g, step)
        end
        scale = 1.0
        accepted = false
        for _ in 1:35
            cand = x .+ scale .* step
            if mode === :joint6 && abs(cand[6]) > 6.0
                scale *= 0.5
                continue
            end
            nf = objective_ext_a(cand, d, ca; mode = mode, inc_suc_base = inc_suc_base, inc_fail_base = inc_fail_base, derivatives = false).nll
            if isfinite(nf) && nf <= f + 1.0e-4 * scale * slope
                x = cand
                accepted = true
                break
            end
            scale *= 0.5
        end
        if !accepted
            if gmax < gtol
                reason = "gradient"
            else
                reason = "line_search"
            end
            break
        end
    end
    final = objective_ext_a(x, d, ca; mode = mode, inc_suc_base = inc_suc_base, inc_fail_base = inc_fail_base, return_seq_scores = true)
    (theta = x, nll = final.nll, grad = final.grad, seq_scores = final.seq_scores, iterations = iters, reason = reason)
end

function spec_metadata_ext_a(spec::String, ca::Dict{String, Any})
    b0 = Float64(ca["true_intercept"])
    bd = Float64(ca["true_delay_coef"])
    bs = Float64(ca["true_state_coef"])
    bv = Float64(ca["true_prev_coef"])
    phi = Float64(ca["true_retention"])
    kap = Float64(ca["true_update_scale"])
    s_true = Float64(ca["true_success_inc"])
    f_true = Float64(ca["true_failure_inc"])
    s_sym = Float64(ca["misspec_symmetric_success_inc"])
    f_sym = Float64(ca["misspec_symmetric_failure_inc"])

    if spec == "fixed4_correct"
        return (
            mode = :fixed4,
            inc_suc = s_true,
            inc_fail = f_true,
            names = ["delay_coefficient", "state_coefficient", "previous_failure_coefficient", "retention"],
            truths = [bd, bs, bv, phi],
        )
    elseif spec == "joint5_correct" || spec == "joint5_misspec_omitted_noise"
        return (
            mode = :joint5,
            inc_suc = s_true,
            inc_fail = f_true,
            names = ["intercept", "delay_coefficient", "state_coefficient", "previous_failure_coefficient", "retention"],
            truths = [b0, bd, bs, bv, phi],
        )
    elseif spec == "joint5_misspec_asymmetry"
        return (
            mode = :joint5,
            inc_suc = s_sym,
            inc_fail = f_sym,
            names = ["intercept", "delay_coefficient", "state_coefficient", "previous_failure_coefficient", "retention"],
            truths = [b0, bd, bs, bv, phi],
        )
    elseif spec == "joint6_correct"
        return (
            mode = :joint6,
            inc_suc = s_true,
            inc_fail = f_true,
            names = ["intercept", "delay_coefficient", "state_coefficient", "previous_failure_coefficient", "retention", "update_scale"],
            truths = [b0, bd, bs, bv, phi, kap],
        )
    else
        error("Unknown Extension A specification: $spec")
    end
end

function fit_ext_a(d::ExtADataset, ca::Dict{String, Any}, spec::String)
    meta = spec_metadata_ext_a(spec, ca)
    starts = starts_ext_a(meta.mode)
    fits = [optimize_ext_a_start(s0, d, ca, meta.mode, meta.inc_suc, meta.inc_fail) for s0 in starts]

    nseq_scale = max(1.0, size(d.y, 1) / 600.0)
    gtol = Float64(ca["gradient_tolerance"]) * nseq_scale
    eq_tol = Float64(ca["equivalent_nll_atol"]) * nseq_scale
    nlls = [isfinite(f.nll) ? f.nll : Inf for f in fits]
    min_nll = minimum(nlls)
    eligible = findall(i -> nlls[i] <= min_nll + eq_tol && maximum(abs.(fits[i].grad)) < gtol, eachindex(fits))
    best = isempty(eligible) ? fits[argmin(nlls)] : fits[eligible[argmin([maximum(abs.(fits[i].grad)) for i in eligible])]]

    x = best.theta
    dim = length(x)
    H = exact_hessian_ext_a(x, d, ca; mode = meta.mode, inc_suc_base = meta.inc_suc, inc_fail_base = meta.inc_fail)
    ev = eigvals(Symmetric(H))
    cond_H = cond(Symmetric(H))
    gmax = maximum(abs.(best.grad))

    gamma_idx = meta.mode === :fixed4 ? 4 : 5
    lin_indices = meta.mode === :fixed4 ? (1:3) : (1:4)
    boundary = abs(x[gamma_idx]) >= Float64(ca["gamma_boundary"]) ||
               maximum(abs.(x[lin_indices])) >= Float64(ca["parameter_boundary"]) ||
               (meta.mode === :joint6 && abs(x[6]) >= Float64(ca["log_kappa_boundary"]))

    valid = all(isfinite, x) && isfinite(best.nll) && gmax < gtol &&
            minimum(ev) > 0.0 && cond_H < Float64(ca["maximum_hessian_condition"]) && !boundary

    status = valid ? "valid" :
             boundary ? "boundary" :
             minimum(ev) <= 0.0 ? "hessian_not_positive" :
             cond_H >= Float64(ca["maximum_hessian_condition"]) ? "ill_conditioned" : "not_converged"

    phi = logistic(x[gamma_idx])
    estimates = if meta.mode === :fixed4
        [x[1], x[2], x[3], phi]
    elseif meta.mode === :joint5
        [x[1], x[2], x[3], x[4], phi]
    else
        [x[1], x[2], x[3], x[4], phi, exp(x[6])]
    end

    se = fill(NaN, dim)
    se_sand = fill(NaN, dim)
    lower = fill(NaN, dim)
    upper = fill(NaN, dim)
    z975 = 1.959963984540054

    if valid
        V_inv = Matrix(inv(Symmetric(H)))
        se_theta = sqrt.(diag(V_inv))
        meat = best.seq_scores' * best.seq_scores
        V_sand = Symmetric(V_inv * meat * V_inv')
        se_theta_sand = sqrt.(max.(diag(V_sand), 0.0))

        se = copy(se_theta)
        se_sand = copy(se_theta_sand)
        se[gamma_idx] *= phi * (1.0 - phi)
        se_sand[gamma_idx] *= phi * (1.0 - phi)
        lower = estimates .- z975 .* se
        upper = estimates .+ z975 .* se
        lower[gamma_idx] = logistic(x[gamma_idx] - z975 * se_theta[gamma_idx])
        upper[gamma_idx] = logistic(x[gamma_idx] + z975 * se_theta[gamma_idx])
        if meta.mode === :joint6
            kap = estimates[6]
            se[6] = kap * se_theta[6]
            se_sand[6] = kap * se_theta_sand[6]
            lower[6] = exp(x[6] - z975 * se_theta[6])
            upper[6] = exp(x[6] + z975 * se_theta[6])
        end
    end

    (
        spec = spec,
        names = meta.names,
        truths = meta.truths,
        theta = x,
        estimates = estimates,
        se = se,
        se_sandwich = se_sand,
        lower = lower,
        upper = upper,
        nll = best.nll,
        grad_max = gmax,
        hessian_min_eig = minimum(ev),
        hessian_cond = cond_H,
        valid = valid,
        boundary = boundary,
        status = status,
        failure_rate = mean(d.y),
    )
end

function write_ext_a_dataset(path::AbstractString, d::ExtADataset)
    nseq, tmax = size(d.y)
    rows = [
        (
            sequence = i,
            opportunity = t,
            z0 = d.z0[i],
            plan = d.plan[i, t],
            action = d.action[i, t],
            y = Int(d.y[i, t]),
            adaptivity = d.adaptivity,
            process_noise_sd = d.process_noise_sd,
        )
        for t in 1:tmax for i in 1:nseq
    ]
    write_csv(path, rows)
end

function read_ext_a_dataset(path::AbstractString)
    lines = readlines(path)
    parsed = [split(line, ',') for line in lines[2:end]]
    nseq = maximum(parse(Int, r[1]) for r in parsed)
    tmax = maximum(parse(Int, r[2]) for r in parsed)
    z0 = zeros(Float64, nseq)
    plan = zeros(Float64, nseq, tmax)
    action = zeros(Float64, nseq, tmax)
    y = zeros(Int8, nseq, tmax)
    for r in parsed
        i = parse(Int, r[1])
        t = parse(Int, r[2])
        z0[i] = parse(Float64, r[3])
        plan[i, t] = parse(Float64, r[4])
        action[i, t] = parse(Float64, r[5])
        y[i, t] = Int8(parse(Int, r[6]))
    end
    ExtADataset(z0, plan, action, y, parse(Float64, parsed[1][7]), parse(Float64, parsed[1][8]))
end

function compute_ext_a_pseudotrue(cfg::Dict{String, Any})
    ca = cfg["extension_a"]
    base_seed = Int(cfg["master_seed"]) + Int(cfg["namespaces"]["ext_a_pseudotrue_offset"])
    n_super = div(Int(ca["pseudotrue_sequences"]), Int(ca["learners"]) * Int(ca["items_per_learner"]))
    rows = NamedTuple[]

    pair_clean = simulate_ext_a_pair(ca, base_seed + 1; proc_sd = 0.0, n_super = n_super)
    pair_noisy = simulate_ext_a_pair(ca, base_seed + 2; proc_sd = Float64(ca["misspec_omitted_process_noise_sd"]), n_super = n_super)

    for a in Float64.(ca["adaptivities"])
        for (dgp_name, ds, spec) in (
            ("clean_asymmetric", pair_clean[a], "joint5_correct"),
            ("clean_asymmetric", pair_clean[a], "joint5_misspec_asymmetry"),
            ("stochastic_process_noise", pair_noisy[a], "joint5_misspec_omitted_noise"),
        )
            fit = fit_ext_a(ds, ca, spec)
            @assert fit.valid "Pseudo-true calibration fit failed for $spec at a=$a"
            for j in eachindex(fit.names)
                push!(rows, (
                    dgp = dgp_name,
                    spec = spec,
                    adaptivity = a,
                    n_sequences = size(ds.y, 1),
                    parameter = fit.names[j],
                    structural_truth = fit.truths[j],
                    pseudotrue_value = fit.estimates[j],
                    pseudotrue_minus_truth = fit.estimates[j] - fit.truths[j],
                    large_sample_se_sandwich = fit.se_sandwich[j],
                    failure_rate = fit.failure_rate,
                ))
            end
        end
    end
    rows
end

function summarize_ext_a(rep_rows::Vector{<:NamedTuple}, pseudotrue_rows::Vector{<:NamedTuple})
    pt_map = Dict{Tuple{String, Float64, String}, Float64}()
    for r in pseudotrue_rows
        k = (r.spec, r.adaptivity, r.parameter)
        haskey(pt_map, k) && error("Duplicate pseudo-true reference key: $k")
        pt_map[k] = r.pseudotrue_value
    end
    lookup_pt(spec::String, a::Float64, p::String, truth::Float64) = begin
        if occursin("misspec", spec)
            haskey(pt_map, (spec, a, p)) || error("Missing pseudo-true reference key: ($spec, $a, $p)")
            return pt_map[(spec, a, p)]
        end
        get(pt_map, (spec, a, p), truth)
    end

    specs_order = [
        ("clean_asymmetric", "fixed4_correct"),
        ("clean_asymmetric", "joint5_correct"),
        ("clean_asymmetric", "joint6_correct"),
        ("clean_asymmetric", "joint5_misspec_asymmetry"),
        ("stochastic_process_noise", "joint5_misspec_omitted_noise"),
    ]
    summary_rows = NamedTuple[]
    contrast_rows = NamedTuple[]

    for (dgp_name, spec) in specs_order
        sub_spec = filter(r -> r.dgp == dgp_name && r.spec == spec, rep_rows)
        params = unique(r.parameter for r in sub_spec)
        for a in (0.0, 0.70)
            for p in params
                sub = filter(r -> r.adaptivity == a && r.parameter == p, sub_spec)
                ntot = length(sub)
                val_sub = filter(r -> r.valid, sub)
                nval = length(val_sub)
                truth = first(sub).truth
                pt_val = lookup_pt(spec, a, p, truth)
                ests = [r.estimate for r in val_sub]
                ses = [r.se for r in val_sub]
                ses_sand = [r.se_sandwich for r in val_sub]
                cov_flags = [r.valid && (r.lower <= truth <= r.upper) for r in sub]
                cov_pt_flags = [r.valid && (r.lower <= pt_val <= r.upper) for r in sub]

                mean_est = nval > 0 ? mean(ests) : NaN
                emp_sd = nval > 1 ? std(ests) : NaN
                mean_se = nval > 0 ? mean(ses) : NaN
                mean_se_sand = nval > 0 ? mean(ses_sand) : NaN
                cov_val = nval > 0 ? sum(cov_flags) / nval : NaN
                cov_unc = sum(cov_flags) / ntot
                cov_pt_unc = sum(cov_pt_flags) / ntot

                push!(summary_rows, (
                    dgp = dgp_name,
                    spec = spec,
                    adaptivity = a,
                    parameter = p,
                    truth = truth,
                    pseudotrue = pt_val,
                    n_total = ntot,
                    n_valid = nval,
                    n_failed = ntot - nval,
                    mean_estimate = mean_est,
                    bias_vs_truth = mean_est - truth,
                    bias_vs_pseudotrue = mean_est - pt_val,
                    bias_mcse = nval > 1 ? emp_sd / sqrt(nval) : NaN,
                    empirical_sd = emp_sd,
                    mean_se = mean_se,
                    mean_se_sandwich = mean_se_sand,
                    se_sd_ratio = emp_sd > 0 ? mean_se / emp_sd : NaN,
                    coverage_valid = cov_val,
                    coverage_valid_mcse = nval > 0 ? sqrt(cov_val * (1.0 - cov_val) / nval) : NaN,
                    coverage_unconditional = cov_unc,
                    coverage_unconditional_mcse = sqrt(cov_unc * (1.0 - cov_unc) / ntot),
                    coverage_pseudotrue_unconditional = cov_pt_unc,
                    mean_failure_rate = mean(r.failure_rate for r in sub),
                ))
            end
        end

        # Paired policy contrast (a = 0.70 minus a = 0.0) across common replication IDs
        for p in params
            s0 = sort(filter(r -> r.adaptivity == 0.0 && r.parameter == p, sub_spec); by = r -> r.replication)
            s7 = sort(filter(r -> r.adaptivity == 0.70 && r.parameter == p, sub_spec); by = r -> r.replication)
            @assert length(s0) == length(s7)
            ntot = length(s0)
            both_valid = [s0[i].valid && s7[i].valid for i in 1:ntot]
            npair = sum(both_valid)
            diffs = [s7[i].estimate - s0[i].estimate for i in 1:ntot if both_valid[i]]
            truth = first(s0).truth
            c0 = [Int(s0[i].valid && s0[i].lower <= truth <= s0[i].upper) for i in 1:ntot]
            c7 = [Int(s7[i].valid && s7[i].lower <= truth <= s7[i].upper) for i in 1:ntot]
            cdiff = c7 .- c0
            pt0 = lookup_pt(spec, 0.0, p, truth)
            pt7 = lookup_pt(spec, 0.70, p, truth)
            push!(contrast_rows, (
                dgp = dgp_name,
                spec = spec,
                parameter = p,
                n_total = ntot,
                paired_valid = npair,
                mean_policy_shift_adaptive_minus_random = npair > 0 ? mean(diffs) : NaN,
                policy_shift_mcse = npair > 1 ? std(diffs) / sqrt(npair) : NaN,
                pseudotrue_policy_shift = pt7 - pt0,
                coverage_diff_unconditional = mean(cdiff),
                coverage_diff_unconditional_mcse = std(cdiff) / sqrt(ntot),
            ))
        end
    end
    (summary = summary_rows, contrasts = contrast_rows)
end

end
