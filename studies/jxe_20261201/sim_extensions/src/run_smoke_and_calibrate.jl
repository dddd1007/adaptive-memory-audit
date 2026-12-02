#!/usr/bin/env julia

using LinearAlgebra
using Random
using Statistics
using TOML
using Printf
using Dates
using InteractiveUtils

include(joinpath(@__DIR__, "CommonUtils.jl"))
include(joinpath(@__DIR__, "ExtensionA.jl"))
include(joinpath(@__DIR__, "ExtensionB.jl"))
include(joinpath(@__DIR__, "ExtensionC.jl"))

using .CommonUtils
using .ExtensionA
using .ExtensionB
using .ExtensionC

BLAS.set_num_threads(1)

function run_derivative_and_unit_tests(cfg::Dict{String, Any})
    println("=== Running unit and numerical-derivative checks ===")
    # 1. Gauss-Legendre and normal CDF checks
    gl16 = gauss_legendre(16)
    @assert abs(sum(gl16.weights) - 2.0) < 1.0e-14
    @assert abs(sum(gl16.weights .* (gl16.nodes .^ 2)) - 2.0 / 3.0) < 1.0e-14
    @assert abs(norm_cdf(0.0) - 0.5) < 1.0e-15
    @assert abs(norm_cdf(1.959963984540054) - 0.975) < 1.0e-14
    @assert abs(norm_cdf(-1.959963984540054) - 0.025) < 1.0e-14

    # 2. Student-t quantile checks against authoritative values (verified against R qt(0.975, df) and closed forms)
    @assert abs(student_t_quantile_975(1.0) - 12.706204736174694) < 1.0e-12
    @assert abs(student_t_quantile_975(2.0) - 4.302652729749462) < 1.0e-12
    @assert abs(student_t_quantile_975(11.0) - 2.200985160091639) < 1.0e-12
    @assert abs(student_t_quantile_975(29.0) - 2.045229642132703) < 1.0e-12
    @assert abs(student_t_quantile_975(59.0) - 2.000995378088267) < 1.0e-12

    # 3. Extension A analytic gradient vs central finite difference (small 10-seq slice < 1e-8 + full 600-seq < 1e-6)
    ca = cfg["extension_a"]
    seed_a = Int(cfg["master_seed"]) + Int(cfg["namespaces"]["ext_a_smoke_offset"]) + 1
    pair_a = simulate_ext_a_pair(ca, seed_a; proc_sd = 0.0)
    da = pair_a[0.70]
    da_small = ExtADataset(da.z0[1:10], da.plan[1:10, :], da.action[1:10, :], da.y[1:10, :], da.adaptivity, da.process_noise_sd)
    for (mode, th) in (
        (:fixed4, [0.23, -0.52, 0.31, logit(0.73)]),
        (:joint5, [-2.35, 0.23, -0.52, 0.31, logit(0.73)]),
        (:joint6, [-2.35, 0.23, -0.52, 0.31, logit(0.73), log(1.08)]),
    )
        res_s = objective_ext_a(th, da_small, ca; mode = mode)
        hs = 1.0e-5
        fd_s = zeros(length(th))
        for j in eachindex(th)
            dp = zeros(length(th)); dp[j] = hs
            fp = objective_ext_a(th .+ dp, da_small, ca; mode = mode, derivatives = false).nll
            fm = objective_ext_a(th .- dp, da_small, ca; mode = mode, derivatives = false).nll
            fd_s[j] = (fp - fm) / (2.0 * hs)
        end
        err_s = maximum(abs.(res_s.grad .- fd_s))
        @assert err_s < 1.0e-8 "Small-slice Ext A gradient mismatch ($mode): $err_s"

        res = objective_ext_a(th, da, ca; mode = mode)
        h = 1.0e-5
        fd = zeros(length(th))
        for j in eachindex(th)
            dp = zeros(length(th)); dp[j] = h
            fp = objective_ext_a(th .+ dp, da, ca; mode = mode, derivatives = false).nll
            fm = objective_ext_a(th .- dp, da, ca; mode = mode, derivatives = false).nll
            fd[j] = (fp - fm) / (2.0 * h)
        end
        max_err = maximum(abs.(res.grad .- fd))
        println("Extension A gradient check ($mode): small10=", @sprintf("%.3e", err_s), " full600=", @sprintf("%.3e", max_err))
        @assert max_err < 1.0e-6
    end

    # 4. Extension B accumulated delay identity and lambda=0 invariance check
    cb = cfg["extension_b"]
    seed_b = Int(cfg["master_seed"]) + Int(cfg["namespaces"]["ext_b_smoke_offset"]) + 1
    db0 = simulate_ext_b(cb, seed_b, 0.0, logit(0.81))
    db2 = simulate_ext_b(cb, seed_b, 2.0, 1.0)
    # Verify physical accumulation: exp(action[i,t]) == sum of exp(step_action[i,s]) since previous obs
    for dtest in (db0, db2)
        for i in axes(dtest.y, 1)
            acc = 0.0
            for t in axes(dtest.y, 2)
                acc += exp(dtest.step_action[i, t])
                @assert abs(dtest.action[i, t] - log(acc)) < 1.0e-12
                if dtest.observed[i, t]
                    acc = 0.0
                end
            end
        end
    end
    q16 = gauss_legendre(16)
    th_b = [0.22, -0.53, 0.33, logit(0.74)]
    u0 = objective_ext_b(th_b, db0, cb, q16; aware = false)
    w0 = objective_ext_b(th_b, db0, cb, q16; aware = true)
    # At lambda = 0, aware and unaware gradients must match to machine precision,
    # and NLL difference must be constant across parameter vectors!
    @assert maximum(abs.(u0.grad .- w0.grad)) < 1.0e-11
    th_b2 = [0.35, -0.70, 0.15, logit(0.60)]
    u0_alt = objective_ext_b(th_b2, db0, cb, q16; aware = false)
    w0_alt = objective_ext_b(th_b2, db0, cb, q16; aware = true)
    @assert abs((w0.nll - u0.nll) - (w0_alt.nll - u0_alt.nll)) < 1.0e-10

    # Analytic gradient vs central FD on Extension B (small 10-seq slice < 1e-8 + full 600-seq < 1e-6)
    db2_small = ExtBDataset(
        db2.z0[1:10], db2.plan[1:10, :], db2.step_action[1:10, :], db2.action[1:10, :],
        db2.observed[1:10, :], db2.y[1:10, :], db2.lambda, db2.alpha,
    )
    for aw in (false, true)
        rb_s = objective_ext_b(th_b, db2_small, cb, q16; aware = aw)
        fd_s = zeros(4)
        hs = 1.0e-5
        for j in 1:4
            dp = zeros(4); dp[j] = hs
            fp = objective_ext_b(th_b .+ dp, db2_small, cb, q16; aware = aw, derivatives = false).nll
            fm = objective_ext_b(th_b .- dp, db2_small, cb, q16; aware = aw, derivatives = false).nll
            fd_s[j] = (fp - fm) / (2.0 * hs)
        end
        err_s = maximum(abs.(rb_s.grad .- fd_s))
        @assert err_s < 1.0e-8 "Small-slice Ext B gradient mismatch (aware=$aw): $err_s"

        rb = objective_ext_b(th_b, db2, cb, q16; aware = aw)
        fd = zeros(4)
        h = 1.0e-5
        for j in 1:4
            dp = zeros(4); dp[j] = h
            fp = objective_ext_b(th_b .+ dp, db2, cb, q16; aware = aw, derivatives = false).nll
            fm = objective_ext_b(th_b .- dp, db2, cb, q16; aware = aw, derivatives = false).nll
            fd[j] = (fp - fm) / (2.0 * h)
        end
        max_err = maximum(abs.(rb.grad .- fd))
        println("Extension B gradient check (aware=$aw): small10=", @sprintf("%.3e", err_s), " full600=", @sprintf("%.3e", max_err))
        @assert max_err < 1.0e-6
    end
    println("All unit and derivative checks passed.")
end

function main()
    cfg = load_design()
    mkpath(joinpath(EXT_ROOT, "logs"))
    mkpath(joinpath(EXT_ROOT, "outputs", "smoke", "frozen_data"))
    mkpath(joinpath(EXT_ROOT, "outputs", "calibration"))

    open(joinpath(EXT_ROOT, "logs", "julia_versioninfo.txt"), "w") do io
        InteractiveUtils.versioninfo(io; verbose = false)
    end

    run_derivative_and_unit_tests(cfg)

    println("\n=== Calibrating Extension B observation intercepts (100k train + 100k holdout) ===")
    t_cal = time()
    cal_res = calibrate_ext_b(cfg)
    cal_path = joinpath(EXT_ROOT, "config", "calibrated_ext_b.toml")
    write_toml_atomic(cal_path, cal_res.calibrated)
    write_csv(joinpath(EXT_ROOT, "outputs", "calibration", "ext_b_calibration_scan.csv"), cal_res.scan_rows)
    for c in cal_res.calibrated["conditions"]
        println(@sprintf("  lambda=%.1f  alpha=%.10f  train_rate=%.6f  holdout_rate=%.6f",
            c["lambda"], c["alpha"], c["training_rate"], c["holdout_rate"]))
    end
    println("Calibration completed in ", round(time() - t_cal; digits = 2), " s")

    println("\n=== Computing Extension A large-sample (60,000-sequence) pseudo-true reference ===")
    t_pt = time()
    pt_rows = compute_ext_a_pseudotrue(cfg)
    write_csv(joinpath(EXT_ROOT, "outputs", "calibration", "ext_a_pseudotrue_reference.csv"), pt_rows)
    for r in pt_rows
        println(@sprintf("  %-28s a=%.2f %-28s truth=%7.4f pseudotrue=%7.4f diff=%+7.4f",
            r.spec, r.adaptivity, r.parameter, r.structural_truth, r.pseudotrue_value, r.pseudotrue_minus_truth))
    end
    println("Pseudo-true reference completed in ", round(time() - t_pt; digits = 2), " s")

    println("\n=== Generating smoke fits in isolated smoke namespaces for pre-freeze R validation ===")
    # Extension A smoke
    ca = cfg["extension_a"]
    seed_a = Int(cfg["master_seed"]) + Int(cfg["namespaces"]["ext_a_smoke_offset"]) + 1
    pair_a_clean = simulate_ext_a_pair(ca, seed_a; proc_sd = 0.0)
    pair_a_noisy = simulate_ext_a_pair(ca, seed_a + 10; proc_sd = Float64(ca["misspec_omitted_process_noise_sd"]))
    ext_a_manifest = NamedTuple[]
    for a in (0.0, 0.70)
        rel_clean = @sprintf("outputs/smoke/frozen_data/ext_a_clean_a%02d_rep1.csv", Int(round(100 * a)))
        write_ext_a_dataset(joinpath(EXT_ROOT, rel_clean), pair_a_clean[a])
        for spec in ("fixed4_correct", "joint5_correct", "joint6_correct", "joint5_misspec_asymmetry")
            fit = fit_ext_a(pair_a_clean[a], ca, spec)
            println(@sprintf("  Smoke ExtA %-28s a=%.2f status=%s grad=%.2e cond=%.2e",
                spec, a, fit.status, fit.grad_max, fit.hessian_cond))
            for j in eachindex(fit.names)
                push!(ext_a_manifest, (
                    dataset = rel_clean,
                    spec = spec,
                    adaptivity = a,
                    param_index = j,
                    parameter = fit.names[j],
                    theta_raw = fit.theta[j],
                    estimate = fit.estimates[j],
                    se = fit.se[j],
                    nll = fit.nll,
                    valid = fit.valid,
                ))
            end
        end
        rel_noisy = @sprintf("outputs/smoke/frozen_data/ext_a_noisy_a%02d_rep1.csv", Int(round(100 * a)))
        write_ext_a_dataset(joinpath(EXT_ROOT, rel_noisy), pair_a_noisy[a])
        fit_n = fit_ext_a(pair_a_noisy[a], ca, "joint5_misspec_omitted_noise")
        println(@sprintf("  Smoke ExtA %-28s a=%.2f status=%s grad=%.2e cond=%.2e",
            "joint5_misspec_omitted_noise", a, fit_n.status, fit_n.grad_max, fit_n.hessian_cond))
        for j in eachindex(fit_n.names)
            push!(ext_a_manifest, (
                dataset = rel_noisy,
                spec = "joint5_misspec_omitted_noise",
                adaptivity = a,
                param_index = j,
                parameter = fit_n.names[j],
                theta_raw = fit_n.theta[j],
                estimate = fit_n.estimates[j],
                se = fit_n.se[j],
                nll = fit_n.nll,
                valid = fit_n.valid,
            ))
        end
    end
    write_csv(joinpath(EXT_ROOT, "outputs", "smoke", "ext_a_refit_manifest.csv"), ext_a_manifest)

    # Extension B smoke
    cb = cfg["extension_b"]
    ext_b_manifest = NamedTuple[]
    seed_b = Int(cfg["master_seed"]) + Int(cfg["namespaces"]["ext_b_smoke_offset"]) + 1
    for cond in cal_res.calibrated["conditions"]
        lam = Float64(cond["lambda"])
        alp = Float64(cond["alpha"])
        db = simulate_ext_b(cb, seed_b, lam, alp)
        rel_b = @sprintf("outputs/smoke/frozen_data/ext_b_lam%d_rep1.csv", Int(lam))
        write_ext_b_dataset(joinpath(EXT_ROOT, rel_b), db)
        for aw in (false, true)
            fb = fit_ext_b(db, cb; aware = aw)
            println(@sprintf("  Smoke ExtB lambda=%.1f aware=%-5s status=%s nll=%.4f obs_delay=%.3f post_skip_delay=%.3f",
                lam, string(aw), fb["status"], fb["nll"], fb["mean_obs_delay"], fb["mean_post_skip_delay"]))
            pnames = ["delay_coefficient", "state_coefficient", "previous_failure_coefficient", "retention"]
            for j in 1:4
                push!(ext_b_manifest, (
                    dataset = rel_b,
                    lambda = lam,
                    aware = aw,
                    nodes = Int(fb["nodes"]),
                    param_index = j,
                    parameter = pnames[j],
                    theta_raw = Float64(fb["theta"][j]),
                    estimate = Float64(fb["estimate"][j]),
                    se = Float64(fb["se"][j]),
                    nll = Float64(fb["nll"]),
                    valid = Bool(fb["valid"]),
                ))
            end
        end
    end
    write_csv(joinpath(EXT_ROOT, "outputs", "smoke", "ext_b_refit_manifest.csv"), ext_b_manifest)

    # Extension C smoke
    cc = cfg["extension_c"]
    seed_c = Int(cfg["master_seed"]) + Int(cfg["namespaces"]["ext_c_smoke_offset"]) + 1
    ext_c_manifest = NamedTuple[]
    for (arch, b0, rel) in (
        ("spaced", -2.40, 0.90),
        ("spaced", -1.00, 0.60),
        ("tutor", 0.35, 0.90),
        ("tutor", 2.00, 0.60),
    )
        dc = arch == "spaced" ? simulate_ext_c_spaced(cc, seed_c, b0, rel) : simulate_ext_c_tutor(cc, seed_c + 1, b0, rel)
        tag = replace(@sprintf("%s_b%.2f_r%.2f", arch, b0, rel), "-" => "m", "." => "p")
        rel_c = "outputs/smoke/frozen_data/ext_c_$(tag)_rep1.csv"
        write_ext_c_dataset(joinpath(EXT_ROOT, rel_c), dc)
        fits_c = fit_all_ext_c(dc, cc)
        for fc in fits_c
            println(@sprintf("  Smoke ExtC %-6s b0=%5.2f rel=%.2f %-24s est=%+7.4f se=%.4f df=%5.2f ess=%.1f",
                arch, b0, rel, fc.estimator, fc.estimate, fc.se, fc.df, fc.ess_trunc))
            push!(ext_c_manifest, (
                dataset = rel_c,
                architecture = arch,
                intercept = b0,
                reliability = rel,
                estimator = fc.estimator,
                truth_conditional = fc.truth_conditional,
                zla_attenuated_benchmark = fc.zla_attenuated_benchmark,
                estimate = fc.estimate,
                se = fc.se,
                df = fc.df,
                ci_low = fc.ci_low,
                ci_high = fc.ci_high,
                ess_raw = fc.ess_raw,
                ess_trunc = fc.ess_trunc,
                valid = fc.valid,
            ))
        end
    end
    write_csv(joinpath(EXT_ROOT, "outputs", "smoke", "ext_c_refit_manifest.csv"), ext_c_manifest)
    println("\nSmoke and calibration stage finished cleanly.")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
