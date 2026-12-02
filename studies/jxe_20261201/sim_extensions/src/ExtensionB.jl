module ExtensionB

using LinearAlgebra
using Random
using Statistics
using Printf
using ..CommonUtils

export ExtBDataset, simulate_ext_b, calibrate_ext_b, objective_ext_b,
       exact_hessian_ext_b, fit_ext_b, write_ext_b_dataset, read_ext_b_dataset,
       summarize_ext_b, audit_quadrature_ext_b

struct ExtBDataset
    z0::Vector{Float64}
    plan::Matrix{Float64}
    step_action::Matrix{Float64}
    action::Matrix{Float64}
    observed::BitMatrix
    y::Matrix{Int8}
    lambda::Float64
    alpha::Float64
end

"""
Simulate informative observation with realistic accumulated physical delay on
skipped opportunities. All random arrays are generated before any observation
branch so paired replications across lambda share identical underlying draws.
Physical elapsed delay accumulates across consecutive skipped opportunities:
  exp(L_eff[i, t]) = sum_{s = last_obs + 1}^t exp(L_step[i, s])
computed stably via logaddexp, and resets to zero immediately after R[i, t] = 1.
"""
function simulate_ext_b(
    cb::Dict{String, Any},
    seed::Int,
    lambda::Real,
    alpha::Real;
    nseq::Int = Int(cb["learners"]) * Int(cb["items_per_learner"]),
)
    tmax = Int(cb["opportunities"])
    rng = Xoshiro(seed)

    pi::Float64 = Float64(cb["plan_intercept"])
    pa::Float64 = Float64(cb["adaptivity"])
    pv::Float64 = Float64(cb["plan_prev_coef"])
    pn::Float64 = Float64(cb["plan_noise_sd"])
    en::Float64 = Float64(cb["enactment_noise_sd"])
    br::Float64 = Float64(cb["platform_retention"])
    bs0::Float64 = Float64(cb["platform_success_inc"])
    bf1::Float64 = Float64(cb["platform_failure_inc"])
    blo::Float64 = Float64(cb["belief_clip"][1])
    bhi::Float64 = Float64(cb["belief_clip"][2])

    ri::Float64 = Float64(cb["response_intercept"])
    rd::Float64 = Float64(cb["true_delay_coef"])
    rs::Float64 = Float64(cb["true_state_coef"])
    rv::Float64 = Float64(cb["true_prev_coef"])
    phi::Float64 = Float64(cb["true_retention"])
    ms0::Float64 = Float64(cb["true_success_inc"])
    mf1::Float64 = Float64(cb["true_failure_inc"])
    mlo::Float64 = Float64(cb["state_clip"][1])
    mhi::Float64 = Float64(cb["state_clip"][2])
    accum::Bool = String(cb["skip_delay_rule"]) == "accumulated_physical_delay"

    initial = randn(rng, nseq) .* sqrt(Float64(cb["initial_state_variance"]))
    z0 = initial .+ randn(rng, nseq) .* sqrt(Float64(cb["baseline_error_variance"]))
    ep = randn(rng, nseq, tmax)
    ea = randn(rng, nseq, tmax)
    ur = rand(rng, nseq, tmax)
    uy = rand(rng, nseq, tmax)

    plan = zeros(Float64, nseq, tmax)
    step_action = zeros(Float64, nseq, tmax)
    action = zeros(Float64, nseq, tmax)
    obs = falses(nseq, tmax)
    y = fill(Int8(-1), nseq, tmax)

    M = copy(initial)
    B = copy(z0)
    V = zeros(Float64, nseq)
    log_pending = fill(-Inf, nseq)
    lam = Float64(lambda)
    alp = Float64(alpha)

    @inbounds for t in 1:tmax, i in 1:nseq
        p_it = pi + pa * B[i] + pv * V[i] + pn * ep[i, t]
        s_it = p_it + en * ea[i, t]
        eff_it = (accum && isfinite(log_pending[i])) ? logaddexp(log_pending[i], s_it) : s_it
        plan[i, t] = p_it
        step_action[i, t] = s_it
        action[i, t] = eff_it

        r_it = ur[i, t] < logistic(alp + lam * M[i])
        obs[i, t] = r_it
        if r_it
            eta = ri + rd * eff_it + rs * M[i] + rv * V[i]
            y_it = uy[i, t] < logistic(eta) ? Int8(1) : Int8(0)
            y[i, t] = y_it
            M[i] = clamp(phi * M[i] + (y_it == 0 ? ms0 : mf1), mlo, mhi)
            B[i] = clamp(br * B[i] + (y_it == 0 ? bs0 : bf1), blo, bhi)
            V[i] = Float64(y_it)
            log_pending[i] = -Inf
        else
            M[i] = clamp(phi * M[i], mlo, mhi)
            B[i] = clamp(br * B[i], blo, bhi)
            if accum
                log_pending[i] = eff_it
            end
        end
    end

    ExtBDataset(z0, plan, step_action, action, obs, y, lam, alp)
end

function calibrate_ext_b(cfg::Dict{String, Any})
    cb = cfg["extension_b"]
    base_seed = Int(cfg["master_seed"]) + Int(cfg["namespaces"]["ext_b_calibration_offset"])
    cal_seed = base_seed + 1
    hold_seed = base_seed + 2
    n_cal = Int(cb["calibration_sequences"])
    n_hold = Int(cb["holdout_sequences"])
    target = Float64(cb["target_observation_rate"])
    tol = Float64(cb["calibration_holdout_tolerance"])

    scan_rows = NamedTuple[]
    conds = Dict{String, Any}[]
    grid = collect(-6.0:0.5:6.0)

    for lam in Float64.(cb["lambdas"])
        rate_fn(a) = mean(simulate_ext_b(cb, cal_seed, lam, a; nseq = n_cal).observed)
        rates = [rate_fn(a) for a in grid]
        for (a, r) in zip(grid, rates)
            push!(scan_rows, (lambda = lam, alpha = a, observed_rate = r, stage = "scan"))
        end
        if any(diff(rates) .< -0.002)
            error("Calibration curve substantially nonmonotone at lambda=$lam")
        end
        left = findlast(<(target), rates)
        (left === nothing || left == length(grid)) && error("Target rate $target not bracketed at lambda=$lam")
        lo, hi = grid[left], grid[left + 1]
        if lam == 0.0
            alpha = logit(target)
        else
            for _ in 1:26
                mid = 0.5 * (lo + hi)
                if rate_fn(mid) < target
                    lo = mid
                else
                    hi = mid
                end
            end
            alpha = 0.5 * (lo + hi)
        end
        train_rate = rate_fn(alpha)
        hold_rate = mean(simulate_ext_b(cb, hold_seed, lam, alpha; nseq = n_hold).observed)
        abs(hold_rate - target) <= tol || error("Holdout rate $hold_rate outside tolerance $tol for lambda=$lam")
        push!(conds, Dict(
            "lambda" => lam,
            "alpha" => alpha,
            "training_rate" => train_rate,
            "holdout_rate" => hold_rate,
        ))
    end

    cal_obj = Dict(
        "status" => "calibrated_on_independent_data",
        "skip_delay_rule" => String(cb["skip_delay_rule"]),
        "calibration_seed" => cal_seed,
        "holdout_seed" => hold_seed,
        "calibration_sequences" => n_cal,
        "holdout_sequences" => n_hold,
        "target_observation_rate" => target,
        "conditions" => conds,
    )
    (calibrated = cal_obj, scan_rows = scan_rows)
end

function partition_rule_ext_b(phi::Float64, d::ExtBDataset, cb::Dict{String, Any}, q, i::Int)
    pm::Float64 = Float64(cb["posterior_mean_multiplier"])
    sd::Float64 = sqrt(Float64(cb["posterior_variance"])::Float64)
    lo::Float64 = Float64(cb["state_clip"][1])
    hi::Float64 = Float64(cb["state_clip"][2])
    suc::Float64 = Float64(cb["true_success_inc"])
    fail::Float64 = Float64(cb["true_failure_inc"])

    a = sd
    b = pm * d.z0[i]
    left = -10.0
    right = 10.0
    breaks = Float64[-10.0, -6.0, -3.0, 0.0, 3.0, 6.0, 10.0]
    for t in 1:(size(d.y, 2) - 1)
        inc = d.observed[i, t] ? (d.y[i, t] == 0 ? suc : fail) : 0.0
        a *= phi
        b = phi * b + inc
        if a > eps(Float64) && left < right
            low = (lo - b) / a
            high = (hi - b) / a
            if left < low < right
                push!(breaks, low)
            end
            if left < high < right
                push!(breaks, high)
            end
            left = max(left, low)
            right = min(right, high)
        end
    end
    sort!(unique!(breaks))
    n_iv = length(breaks) - 1
    n_nodes = n_iv * length(q.nodes)
    nodes = Vector{Float64}(undef, n_nodes)
    weights = Vector{Float64}(undef, n_nodes)
    idx = 0
    inv_sqrt2pi = 1.0 / sqrt(2.0 * pi)
    @inbounds for j in 1:n_iv
        mid = 0.5 * (breaks[j] + breaks[j + 1])
        half = 0.5 * (breaks[j + 1] - breaks[j])
        for k in eachindex(q.nodes)
            idx += 1
            z = mid + half * q.nodes[k]
            nodes[idx] = z
            weights[idx] = half * q.weights[k] * exp(-0.5 * z * z) * inv_sqrt2pi
        end
    end
    (nodes = nodes, weights = weights)
end

function objective_ext_b(
    theta::AbstractVector{<:Real},
    d::ExtBDataset,
    cb::Dict{String, Any},
    q;
    aware::Bool = false,
    derivatives::Bool = true,
)
    bd::Float64 = Float64(theta[1])
    bs::Float64 = Float64(theta[2])
    bv::Float64 = Float64(theta[3])
    gamma::Float64 = Float64(theta[4])
    phi::Float64 = logistic(gamma)
    dp::Float64 = phi * (1.0 - phi)
    ddp::Float64 = dp * (1.0 - 2.0 * phi)
    intercept::Float64 = Float64(cb["response_intercept"])
    lo::Float64 = Float64(cb["state_clip"][1])
    hi::Float64 = Float64(cb["state_clip"][2])
    suc::Float64 = Float64(cb["true_success_inc"])
    fail::Float64 = Float64(cb["true_failure_inc"])
    pm::Float64 = Float64(cb["posterior_mean_multiplier"])
    sd::Float64 = sqrt(Float64(cb["posterior_variance"])::Float64)

    n, tmax = size(d.y)
    G = zeros(Float64, 4)
    H = zeros(Float64, 4, 4)
    value = 0.0

    @inbounds for i in 1:n
        iq = partition_rule_ext_b(phi, d, cb, q, i)
        nq = length(iq.nodes)
        ll = Vector{Float64}(undef, nq)
        scores = derivatives ? zeros(Float64, 4, nq) : zeros(Float64, 0, 0)
        hs = derivatives ? zeros(Float64, 4, 4, nq) : zeros(Float64, 0, 0, 0)

        for k in 1:nq
            m = pm * d.z0[i] + sd * iq.nodes[k]
            dm = 0.0
            ddm = 0.0
            v = 0.0
            lk = log(iq.weights[k])
            for t in 1:tmax
                obs_it = d.observed[i, t]
                if aware
                    s = d.alpha + d.lambda * m
                    ps = logistic(s)
                    lk += logbern(obs_it ? 1 : 0, s)
                    if derivatives
                        a4 = d.lambda * dm
                        scores[4, k] += (Float64(obs_it) - ps) * a4
                        hs[4, 4, k] += (Float64(obs_it) - ps) * d.lambda * ddm - ps * (1.0 - ps) * a4 * a4
                    end
                end
                if obs_it
                    yt = Int(d.y[i, t])
                    a1 = d.action[i, t]
                    eta = intercept + bd * a1 + bs * m + bv * v
                    py = logistic(eta)
                    lk += logbern(yt, eta)
                    if derivatives
                        avec = (a1, m, v, bs * dm)
                        residual = Float64(yt) - py
                        w = py * (1.0 - py)
                        for u in 1:4
                            scores[u, k] += residual * avec[u]
                            for z in 1:4
                                hs[u, z, k] -= w * avec[u] * avec[z]
                            end
                        end
                        hs[2, 4, k] += residual * dm
                        hs[4, 2, k] += residual * dm
                        hs[4, 4, k] += residual * bs * ddm
                    end
                    inc = yt == 0 ? suc : fail
                    v = Float64(yt)
                else
                    inc = 0.0
                end
                raw = phi * m + inc
                newdm = dp * m + phi * dm
                newddm = ddp * m + 2.0 * dp * dm + phi * ddm
                if lo < raw < hi
                    m = raw
                    dm = newdm
                    ddm = newddm
                else
                    m = clamp(raw, lo, hi)
                    dm = 0.0
                    ddm = 0.0
                end
            end
            ll[k] = lk
        end

        mx = maximum(ll)
        denom = 0.0
        for k in 1:nq
            denom += exp(ll[k] - mx)
        end
        value -= mx + log(denom)

        if derivatives
            sg = zeros(Float64, 4)
            for k in 1:nq
                w = exp(ll[k] - mx) / denom
                for u in 1:4
                    sg[u] += w * scores[u, k]
                    for z in 1:4
                        H[u, z] -= w * (hs[u, z, k] + scores[u, k] * scores[z, k])
                    end
                end
            end
            G .-= sg
            H .+= sg * sg'
        end
    end
    (nll = value, grad = G, hessian_precond = H)
end

function exact_hessian_ext_b(
    theta::Vector{Float64},
    d::ExtBDataset,
    cb::Dict{String, Any},
    q;
    aware::Bool = false,
    step::Float64 = Float64(cb["hessian_step"]),
)
    H = zeros(Float64, 4, 4)
    for j in 1:4
        delta = zeros(Float64, 4)
        delta[j] = step
        gp = objective_ext_b(theta .+ delta, d, cb, q; aware = aware).grad
        gm = objective_ext_b(theta .- delta, d, cb, q; aware = aware).grad
        H[:, j] = (gp .- gm) ./ (2.0 * step)
    end
    Matrix(Symmetric(0.5 .* (H .+ H')))
end

function optimize_ext_b_start(
    x0::Vector{Float64},
    d::ExtBDataset,
    cb::Dict{String, Any},
    q;
    aware::Bool = false,
)
    x = copy(x0)
    max_iter = Int(cb["max_iterations"])
    gtol = Float64(cb["gradient_tolerance"])
    iters = 0
    reason = "maximum_iterations"
    for iter in 1:max_iter
        iters = iter
        res = objective_ext_b(x, d, cb, q; aware = aware)
        f, g, H = res.nll, res.grad, res.hessian_precond
        if !(isfinite(f) && all(isfinite, g) && all(isfinite, H))
            reason = "nonfinite"
            break
        end
        if maximum(abs.(g)) < gtol
            reason = "gradient"
            break
        end
        ev = eigvals(Symmetric(H))
        shift = max(0.0, 1.0e-4 - minimum(ev))
        step = -(Symmetric(H) + shift * I) \ g
        if norm(step) > 3.0
            step .*= 3.0 / norm(step)
        end
        slope = dot(g, step)
        scale = 1.0
        accepted = false
        for _ in 1:35
            cand = x .+ scale .* step
            nf = objective_ext_b(cand, d, cb, q; aware = aware, derivatives = false).nll
            if isfinite(nf) && nf <= f + 1.0e-4 * scale * slope
                x = cand
                accepted = true
                break
            end
            scale *= 0.5
        end
        if !accepted
            reason = "line_search"
            break
        end
    end
    final = objective_ext_b(x, d, cb, q; aware = aware)
    (theta = x, nll = final.nll, grad = final.grad, iterations = iters, reason = reason)
end

function delay_diagnostics_ext_b(d::ExtBDataset)
    n, tmax = size(d.y)
    obs_delays = Float64[]
    post_skip_delays = Float64[]
    no_skip_delays = Float64[]
    obs_outcomes = Float64[]
    @inbounds for i in 1:n
        prev_skipped = false
        for t in 1:tmax
            if d.observed[i, t]
                a = d.action[i, t]
                push!(obs_delays, a)
                push!(obs_outcomes, Float64(d.y[i, t]))
                if prev_skipped
                    push!(post_skip_delays, a)
                else
                    push!(no_skip_delays, a)
                end
                prev_skipped = false
            else
                prev_skipped = true
            end
        end
    end
    (
        mean_obs_delay = isempty(obs_delays) ? NaN : mean(obs_delays),
        mean_post_skip_delay = isempty(post_skip_delays) ? NaN : mean(post_skip_delays),
        mean_no_skip_delay = isempty(no_skip_delays) ? NaN : mean(no_skip_delays),
        obs_failure_rate = isempty(obs_outcomes) ? NaN : mean(obs_outcomes),
    )
end

function fit_ext_b(
    d::ExtBDataset,
    cb::Dict{String, Any};
    nodes::Int = Int(cb["integration_nodes_main"]),
    aware::Bool = false,
    hess_step::Float64 = Float64(cb["hessian_step"]),
)
    t0 = time_ns()
    q = gauss_legendre(nodes)
    starts = [Float64.(s) for s in cb["starts"]]
    fits = [optimize_ext_b_start(s0, d, cb, q; aware = aware) for s0 in starts]

    gtol = Float64(cb["gradient_tolerance"])
    eq_tol = Float64(cb["equivalent_nll_atol"])
    nlls = [isfinite(f.nll) ? f.nll : Inf for f in fits]
    min_nll = minimum(nlls)
    eligible = findall(i -> nlls[i] <= min_nll + eq_tol && maximum(abs.(fits[i].grad)) < gtol, eachindex(fits))
    best = isempty(eligible) ? fits[argmin(nlls)] : fits[eligible[argmin([maximum(abs.(fits[i].grad)) for i in eligible])]]

    x = best.theta
    H = exact_hessian_ext_b(x, d, cb, q; aware = aware, step = hess_step)
    phi = logistic(x[4])
    estimates = [x[1], x[2], x[3], phi]
    ev = eigvals(Symmetric(H))
    cond_H = cond(Symmetric(H))
    gmax = maximum(abs.(best.grad))
    boundary = abs(x[4]) >= Float64(cb["gamma_boundary"]) || maximum(abs.(x[1:3])) >= Float64(cb["parameter_boundary"])
    valid = all(isfinite, x) && isfinite(best.nll) && gmax < gtol &&
            minimum(ev) > 0.0 && cond_H < Float64(cb["maximum_hessian_condition"]) && !boundary

    status = valid ? "valid" :
             boundary ? "boundary" :
             minimum(ev) <= 0.0 ? "hessian_not_positive" :
             cond_H >= Float64(cb["maximum_hessian_condition"]) ? "ill_conditioned" : "not_converged"

    se = fill(NaN, 4)
    se_theta = fill(NaN, 4)
    lower = fill(NaN, 4)
    upper = fill(NaN, 4)
    z975 = 1.959963984540054
    if valid
        cov_mat = inv(Symmetric(H))
        se_theta = sqrt.(diag(cov_mat))
        se = copy(se_theta)
        se[4] *= phi * (1.0 - phi)
        lower = estimates .- z975 .* se
        upper = estimates .+ z975 .* se
        lower[4] = logistic(x[4] - z975 * se_theta[4])
        upper[4] = logistic(x[4] + z975 * se_theta[4])
    end

    diag_delay = delay_diagnostics_ext_b(d)
    Dict{String, Any}(
        "theta" => x,
        "estimate" => estimates,
        "se" => se,
        "se_theta" => se_theta,
        "lower" => lower,
        "upper" => upper,
        "nll" => best.nll,
        "gradient_max" => gmax,
        "hessian_min_eigenvalue" => minimum(ev),
        "hessian_condition" => cond_H,
        "valid" => valid,
        "status" => status,
        "boundary" => boundary,
        "nodes" => nodes,
        "aware" => aware,
        "observed_rate" => mean(d.observed),
        "all_missing_sequences" => count(i -> !any(d.observed[i, :]), axes(d.y, 1)),
        "mean_obs_delay" => diag_delay.mean_obs_delay,
        "mean_post_skip_delay" => diag_delay.mean_post_skip_delay,
        "mean_no_skip_delay" => diag_delay.mean_no_skip_delay,
        "obs_failure_rate" => diag_delay.obs_failure_rate,
        "iterations" => best.iterations,
        "stop_reason" => best.reason,
        "elapsed_seconds" => (time_ns() - t0) / 1.0e9,
    )
end

function write_ext_b_dataset(path::AbstractString, d::ExtBDataset)
    n, tmax = size(d.y)
    rows = [
        (
            sequence = i,
            opportunity = t,
            z0 = d.z0[i],
            plan = d.plan[i, t],
            step_action = d.step_action[i, t],
            action = d.action[i, t],
            observed = Int(d.observed[i, t]),
            y = Int(d.y[i, t]),
            lambda = d.lambda,
            alpha = d.alpha,
        )
        for t in 1:tmax for i in 1:n
    ]
    write_csv(path, rows)
end

function read_ext_b_dataset(path::AbstractString)
    lines = readlines(path)
    parsed = [split(line, ',') for line in lines[2:end]]
    n = maximum(parse(Int, r[1]) for r in parsed)
    tmax = maximum(parse(Int, r[2]) for r in parsed)
    z0 = zeros(Float64, n)
    plan = zeros(Float64, n, tmax)
    step_a = zeros(Float64, n, tmax)
    act = zeros(Float64, n, tmax)
    obs = falses(n, tmax)
    y = fill(Int8(-1), n, tmax)
    for r in parsed
        i = parse(Int, r[1])
        t = parse(Int, r[2])
        z0[i] = parse(Float64, r[3])
        plan[i, t] = parse(Float64, r[4])
        step_a[i, t] = parse(Float64, r[5])
        act[i, t] = parse(Float64, r[6])
        obs[i, t] = parse(Int, r[7]) == 1
        y[i, t] = Int8(parse(Int, r[8]))
    end
    ExtBDataset(z0, plan, step_a, act, obs, y, parse(Float64, parsed[1][9]), parse(Float64, parsed[1][10]))
end

function summarize_ext_b(all_fits::Dict{Float64, Vector{Dict{String, Any}}}, cb::Dict{String, Any})
    truths = [
        Float64(cb["true_delay_coef"]),
        Float64(cb["true_state_coef"]),
        Float64(cb["true_prev_coef"]),
        Float64(cb["true_retention"]),
    ]
    names = ["delay_coefficient", "state_coefficient", "previous_failure_coefficient", "retention"]
    lambdas = sort(collect(keys(all_fits)))

    summary_rows = NamedTuple[]
    long_rows = NamedTuple[]
    contrast_rows = NamedTuple[]

    for lam in lambdas
        fs = sort(all_fits[lam]; by = f -> Int(f["replication"]))
        ntot = length(fs)
        valid_mask = [Bool(f["valid"]) for f in fs]
        nval = sum(valid_mask)
        good = fs[valid_mask]

        for j in 1:4
            ests = [Float64(f["estimate"][j]) for f in good]
            ses = [Float64(f["se"][j]) for f in good]
            cov_flags = [Bool(f["valid"]) && (Float64(f["lower"][j]) <= truths[j] <= Float64(f["upper"][j])) for f in fs]
            pc = nval > 0 ? sum(cov_flags) / nval : NaN
            pu = sum(cov_flags) / ntot
            emp_sd = nval > 1 ? std(ests) : NaN
            mean_se = nval > 0 ? mean(ses) : NaN

            push!(summary_rows, (
                lambda = lam,
                parameter = names[j],
                truth = truths[j],
                n_total = ntot,
                n_valid = nval,
                n_failed = ntot - nval,
                mean_estimate = mean(ests),
                bias = mean(ests) - truths[j],
                bias_mcse = emp_sd / sqrt(nval),
                empirical_sd = emp_sd,
                mean_se = mean_se,
                se_sd_ratio = mean_se / emp_sd,
                coverage_valid = pc,
                coverage_valid_mcse = sqrt(pc * (1.0 - pc) / nval),
                coverage_unconditional = pu,
                coverage_unconditional_mcse = sqrt(pu * (1.0 - pu) / ntot),
                mean_observed_rate = mean(Float64(f["observed_rate"]) for f in fs),
                mean_obs_delay = mean(Float64(f["mean_obs_delay"]) for f in fs),
                mean_post_skip_delay = mean(Float64(f["mean_post_skip_delay"]) for f in fs),
                mean_no_skip_delay = mean(Float64(f["mean_no_skip_delay"]) for f in fs),
                mean_obs_failure_rate = mean(Float64(f["obs_failure_rate"]) for f in fs),
            ))

            for (idx, f) in enumerate(fs)
                push!(long_rows, (
                    lambda = lam,
                    replication = Int(f["replication"]),
                    parameter = names[j],
                    truth = truths[j],
                    estimate = Float64(f["estimate"][j]),
                    se = Float64(f["se"][j]),
                    lower = Float64(f["lower"][j]),
                    upper = Float64(f["upper"][j]),
                    valid = Bool(f["valid"]),
                    status = String(f["status"]),
                    covered = cov_flags[idx],
                    observed_rate = Float64(f["observed_rate"]),
                    mean_obs_delay = Float64(f["mean_obs_delay"]),
                    mean_post_skip_delay = Float64(f["mean_post_skip_delay"]),
                    mean_no_skip_delay = Float64(f["mean_no_skip_delay"]),
                    obs_failure_rate = Float64(f["obs_failure_rate"]),
                    seed = Int(f["seed"]),
                    gradient_max = Float64(f["gradient_max"]),
                    hessian_condition = Float64(f["hessian_condition"]),
                ))
            end
        end
    end

    ctrl = sort(all_fits[0.0]; by = f -> Int(f["replication"]))
    for lam in filter(!=(0.0), lambdas)
        trt = sort(all_fits[lam]; by = f -> Int(f["replication"]))
        ntot = length(ctrl)
        both_valid = [Bool(ctrl[i]["valid"]) && Bool(trt[i]["valid"]) for i in 1:ntot]
        npair = sum(both_valid)
        for j in 1:4
            diffs = [Float64(trt[i]["estimate"][j]) - Float64(ctrl[i]["estimate"][j]) for i in 1:ntot if both_valid[i]]
            c_ctrl = [Int(Bool(ctrl[i]["valid"]) && Float64(ctrl[i]["lower"][j]) <= truths[j] <= Float64(ctrl[i]["upper"][j])) for i in 1:ntot]
            c_trt = [Int(Bool(trt[i]["valid"]) && Float64(trt[i]["lower"][j]) <= truths[j] <= Float64(trt[i]["upper"][j])) for i in 1:ntot]
            cdiff = c_trt .- c_ctrl
            cdiff_valid = cdiff[both_valid]
            push!(contrast_rows, (
                lambda = lam,
                parameter = names[j],
                paired_valid = npair,
                n_total = ntot,
                bias_difference = mean(diffs),
                bias_difference_mcse = std(diffs) / sqrt(npair),
                coverage_difference_paired_valid = mean(cdiff_valid),
                coverage_difference_paired_valid_mcse = std(cdiff_valid) / sqrt(npair),
                coverage_difference_unconditional = mean(cdiff),
                coverage_difference_unconditional_mcse = std(cdiff) / sqrt(ntot),
            ))
        end
    end
    (summary = summary_rows, replications = long_rows, contrasts = contrast_rows)
end

function audit_quadrature_ext_b(
    all_fits::Dict{Float64, Vector{Dict{String, Any}}},
    cal_conditions::Vector,
    cfg::Dict{String, Any},
)
    cb = cfg["extension_b"]
    tols = cfg["validation_tolerances"]
    n_pre = Int(cb["preselected_quadrature_check_reps"])
    nodes_check = Int(cb["integration_nodes_check"])
    step_check = Float64(cb["hessian_step_check"])
    alpha_map = Dict(Float64(c["lambda"]) => Float64(c["alpha"]) for c in cal_conditions)

    audit_rows = NamedTuple[]
    for lam in sort(collect(keys(all_fits)))
        fs = sort(all_fits[lam]; by = f -> Int(f["replication"]))
        selected_reps = Set{Int}(1:min(n_pre, length(fs)))
        valid_fs = filter(f -> Bool(f["valid"]), fs)
        if !isempty(valid_fs)
            worst_valid = valid_fs[argmax([Float64(f["hessian_condition"]) for f in valid_fs])]
            push!(selected_reps, Int(worst_valid["replication"]))
        end
        for f in fs
            if !Bool(f["valid"])
                push!(selected_reps, Int(f["replication"]))
            end
        end

        for rep in sort(collect(selected_reps))
            f16 = fs[rep]
            seed = Int(f16["seed"])
            d = simulate_ext_b(cb, seed, lam, alpha_map[lam])
            f32 = fit_ext_b(d, cb; nodes = nodes_check, aware = false, hess_step = step_check)
            nll_diff = abs(Float64(f16["nll"]) - Float64(f32["nll"]))
            status_match = String(f16["status"]) == String(f32["status"])
            for j in 1:4
                e16 = Float64(f16["estimate"][j])
                e32 = Float64(f32["estimate"][j])
                ediff = abs(e16 - e32)
                epass = ediff <= Float64(tols["quadrature_parameter_atol"]) + Float64(tols["quadrature_parameter_rtol"]) * abs(e16)
                if Bool(f16["valid"]) && Bool(f32["valid"])
                    s16 = Float64(f16["se"][j])
                    s32 = Float64(f32["se"][j])
                    sdiff = abs(s16 - s32)
                    spass = sdiff <= Float64(tols["quadrature_se_atol"]) + Float64(tols["quadrature_se_rtol"]) * abs(s16)
                else
                    sdiff = NaN
                    spass = true
                end
                pass = status_match && (nll_diff <= Float64(tols["quadrature_nll_atol"])) && epass && spass
                push!(audit_rows, (
                    lambda = lam,
                    replication = rep,
                    parameter = j,
                    status_16 = String(f16["status"]),
                    status_32 = String(f32["status"]),
                    estimate_16 = e16,
                    estimate_32 = e32,
                    estimate_diff = ediff,
                    se_16 = Float64(f16["se"][j]),
                    se_32 = Float64(f32["se"][j]),
                    se_diff = sdiff,
                    nll_diff = nll_diff,
                    pass = pass,
                ))
            end
        end
    end
    audit_rows
end

end
