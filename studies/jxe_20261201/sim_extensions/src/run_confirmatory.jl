#!/usr/bin/env julia

using Distributed
using LinearAlgebra
using Random
using Statistics
using TOML
using SHA
using Printf
using Dates

include(joinpath(@__DIR__, "CommonUtils.jl"))
include(joinpath(@__DIR__, "ExtensionA.jl"))
include(joinpath(@__DIR__, "ExtensionB.jl"))
include(joinpath(@__DIR__, "ExtensionC.jl"))

using .CommonUtils
using .ExtensionA
using .ExtensionB
using .ExtensionC

BLAS.set_num_threads(1)

function run_ext_b_job(job, cb::Dict{String, Any}, master_seed::Int, offset::Int, ckpt_dir::String, frozen_dir::String, hash_sig::String)
    cond, rep = job
    lam = Float64(cond["lambda"])
    alp = Float64(cond["alpha"])
    seed = master_seed + offset + rep
    out_toml = joinpath(ckpt_dir, @sprintf("lambda%d", Int(lam)), @sprintf("rep%04d.toml", rep))
    if isfile(out_toml)
        old = TOML.parsefile(out_toml)
        if Int(old["seed"]) == seed && String(old["pre_run_hashes_sha256"]) == hash_sig
            return old
        else
            error("Checkpoint hash/seed mismatch in $out_toml")
        end
    end
    d = simulate_ext_b(cb, seed, lam, alp)
    res = try
        fit_ext_b(d, cb)
    catch err
        Dict{String, Any}(
            "theta" => fill(NaN, 4),
            "estimate" => fill(NaN, 4),
            "se" => fill(NaN, 4),
            "se_theta" => fill(NaN, 4),
            "lower" => fill(NaN, 4),
            "upper" => fill(NaN, 4),
            "nll" => NaN,
            "gradient_max" => NaN,
            "hessian_min_eigenvalue" => NaN,
            "hessian_condition" => Inf,
            "valid" => false,
            "status" => "exception",
            "error" => sprint(showerror, err),
            "boundary" => false,
            "nodes" => Int(cb["integration_nodes_main"]),
            "aware" => false,
            "observed_rate" => mean(d.observed),
            "all_missing_sequences" => count(i -> !any(d.observed[i, :]), axes(d.y, 1)),
            "mean_obs_delay" => NaN,
            "mean_post_skip_delay" => NaN,
            "mean_no_skip_delay" => NaN,
            "obs_failure_rate" => NaN,
            "iterations" => 0,
            "stop_reason" => "exception",
            "elapsed_seconds" => NaN,
        )
    end
    res["lambda"] = lam
    res["alpha"] = alp
    res["replication"] = rep
    res["seed"] = seed
    res["pre_run_hashes_sha256"] = hash_sig
    write_toml_atomic(out_toml, res)
    if rep <= 3
        write_ext_b_dataset(joinpath(frozen_dir, @sprintf("ext_b_lam%d_rep%04d.csv", Int(lam), rep)), d)
    end
    if rep % 50 == 0 || rep == 1
        println(@sprintf("  [ExtB] lambda=%.1f rep=%04d status=%s sec=%.2f", lam, rep, res["status"], res["elapsed_seconds"]))
        flush(stdout)
    end
    res
end

function main()
    n_workers = isempty(ARGS) ? 4 : parse(Int, ARGS[1])
    t_start_wall = time()
    ts_started = string(now())

    hash_file = joinpath(EXT_ROOT, "config", "PRE_RUN_HASHES.sha256")
    n_verified = verify_pre_run_hashes(hash_file)
    hash_sig = file_sha256(hash_file)
    println("Verified $n_verified frozen source/config files against PRE_RUN_HASHES.sha256 ($hash_sig)")
    flush(stdout)

    cfg = load_design()
    cal_b = TOML.parsefile(joinpath(EXT_ROOT, "config", "calibrated_ext_b.toml"))
    master_seed = Int(cfg["master_seed"])
    ns = cfg["namespaces"]

    out_dir = joinpath(EXT_ROOT, "outputs")
    frozen_dir = joinpath(out_dir, "frozen_data")
    ckpt_dir = joinpath(out_dir, "ext_b_checkpoints")
    mkpath(frozen_dir)
    mkpath(ckpt_dir)
    mkpath(joinpath(EXT_ROOT, "logs"))

    # -------------------------------------------------------------------------
    # EXTENSION A: Dynamic Likelihood Joint Nuisance & Update Misspecification
    # -------------------------------------------------------------------------
    println("\n=== Running Extension A (400 paired replications x 2 policies x 5 model/DGP specs) ===")
    flush(stdout)
    t_a = time()
    ca = cfg["extension_a"]
    n_reps_a = Int(ca["replications"])
    off_a = Int(ns["ext_a_confirmatory_offset"])
    proc_sd_noisy = Float64(ca["misspec_omitted_process_noise_sd"])

    ext_a_rows = NamedTuple[]
    ext_a_refits = NamedTuple[]

    for rep in 1:n_reps_a
        seed_clean = master_seed + off_a + rep
        seed_noisy = master_seed + off_a + 100_000 + rep
        pair_clean = simulate_ext_a_pair(ca, seed_clean; proc_sd = 0.0)
        pair_noisy = simulate_ext_a_pair(ca, seed_noisy; proc_sd = proc_sd_noisy)

        for a in Float64.(ca["adaptivities"])
            ds_clean = pair_clean[a]
            ds_noisy = pair_noisy[a]
            rel_clean = ""
            rel_noisy = ""
            if rep <= 2
                rel_clean = @sprintf("outputs/frozen_data/ext_a_clean_a%02d_rep%04d.csv", Int(round(100 * a)), rep)
                write_ext_a_dataset(joinpath(EXT_ROOT, rel_clean), ds_clean)
                rel_noisy = @sprintf("outputs/frozen_data/ext_a_noisy_a%02d_rep%04d.csv", Int(round(100 * a)), rep)
                write_ext_a_dataset(joinpath(EXT_ROOT, rel_noisy), ds_noisy)
            end

            for (dgp_name, ds, spec, rel_path, s_used) in (
                ("clean_asymmetric", ds_clean, "fixed4_correct", rel_clean, seed_clean),
                ("clean_asymmetric", ds_clean, "joint5_correct", rel_clean, seed_clean),
                ("clean_asymmetric", ds_clean, "joint6_correct", rel_clean, seed_clean),
                ("clean_asymmetric", ds_clean, "joint5_misspec_asymmetry", rel_clean, seed_clean),
                ("stochastic_process_noise", ds_noisy, "joint5_misspec_omitted_noise", rel_noisy, seed_noisy),
            )
                fit = fit_ext_a(ds, ca, spec)
                for j in eachindex(fit.names)
                    cov_ok = fit.valid && (fit.lower[j] <= fit.truths[j] <= fit.upper[j])
                    push!(ext_a_rows, (
                        dgp = dgp_name,
                        spec = spec,
                        adaptivity = a,
                        replication = rep,
                        seed = s_used,
                        parameter = fit.names[j],
                        truth = fit.truths[j],
                        theta_raw = fit.theta[j],
                        estimate = fit.estimates[j],
                        se = fit.se[j],
                        se_sandwich = fit.se_sandwich[j],
                        lower = fit.lower[j],
                        upper = fit.upper[j],
                        valid = fit.valid,
                        status = fit.status,
                        covered = cov_ok,
                        nll = fit.nll,
                        grad_max = fit.grad_max,
                        hessian_cond = fit.hessian_cond,
                        failure_rate = fit.failure_rate,
                    ))
                    if rep <= 2
                        push!(ext_a_refits, (
                            dataset = rel_path,
                            spec = spec,
                            adaptivity = a,
                            replication = rep,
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
            end
        end
        if rep % 100 == 0
            println("  [ExtA] Completed replication $rep / $n_reps_a ($(round(time() - t_a; digits=1)) s)")
            flush(stdout)
        end
    end

    # Read pre-computed independent pseudo-true calibration CSV
    pt_lines = readlines(joinpath(out_dir, "calibration", "ext_a_pseudotrue_reference.csv"))
    pt_rows = NamedTuple[]
    for ln in pt_lines[2:end]
        p = split(ln, ',')
        push!(pt_rows, (
            dgp = String(p[1]),
            spec = String(p[2]),
            adaptivity = parse(Float64, p[3]),
            n_sequences = parse(Int, p[4]),
            parameter = String(p[5]),
            structural_truth = parse(Float64, p[6]),
            pseudotrue_value = parse(Float64, p[7]),
            pseudotrue_minus_truth = parse(Float64, p[8]),
            large_sample_se_sandwich = parse(Float64, p[9]),
            failure_rate = parse(Float64, p[10]),
        ))
    end

    sum_a = summarize_ext_a(ext_a_rows, pt_rows)
    write_csv(joinpath(out_dir, "ext_a_replications.csv"), ext_a_rows)
    write_csv(joinpath(out_dir, "ext_a_summary.csv"), sum_a.summary)
    write_csv(joinpath(out_dir, "ext_a_policy_contrasts.csv"), sum_a.contrasts)
    write_csv(joinpath(frozen_dir, "ext_a_refit_manifest.csv"), ext_a_refits)
    println("Extension A finished in ", round(time() - t_a; digits = 2), " s")

    # -------------------------------------------------------------------------
    # EXTENSION B: Accumulated Physical Delay in Informative Observation
    # -------------------------------------------------------------------------
    println("\n=== Running Extension B (400 paired replications x lambda in {0, 2}, workers=$n_workers) ===")
    flush(stdout)
    t_b = time()
    cb = cfg["extension_b"]
    n_reps_b = Int(cb["replications"])
    off_b = Int(ns["ext_b_confirmatory_offset"])
    jobs_b = [(cond, rep) for rep in 1:n_reps_b for cond in cal_b["conditions"]]

    if n_workers > 1 && nprocs() == 1
        addprocs(n_workers; exeflags = `--startup-file=no --threads=1`)
        this_file = abspath(@__FILE__)
        @everywhere workers() begin
            include($this_file)
        end
    end

    results_b = if nprocs() > 1
        pmap(j -> run_ext_b_job(j, cb, master_seed, off_b, ckpt_dir, frozen_dir, hash_sig), jobs_b)
    else
        map(j -> run_ext_b_job(j, cb, master_seed, off_b, ckpt_dir, frozen_dir, hash_sig), jobs_b)
    end

    all_fits_b = Dict{Float64, Vector{Dict{String, Any}}}(0.0 => Dict{String, Any}[], 2.0 => Dict{String, Any}[])
    for r in results_b
        push!(all_fits_b[Float64(r["lambda"])], r)
    end

    sum_b = summarize_ext_b(all_fits_b, cb)
    write_csv(joinpath(out_dir, "ext_b_replications.csv"), sum_b.replications)
    write_csv(joinpath(out_dir, "ext_b_summary.csv"), sum_b.summary)
    write_csv(joinpath(out_dir, "ext_b_paired_contrasts.csv"), sum_b.contrasts)

    println("  Running Extension B preselected 32-node / half-step numerical quadrature audit...")
    quad_audit = audit_quadrature_ext_b(all_fits_b, cal_b["conditions"], cfg)
    write_csv(joinpath(out_dir, "ext_b_quadrature_audit.csv"), quad_audit)
    n_quad_pass = count(r -> r.pass, quad_audit)
    println("  Quadrature audit: $n_quad_pass / $(length(quad_audit)) checks passed.")
    @assert n_quad_pass == length(quad_audit) "Extension B quadrature precision check failed!"

    # Build Extension B R refit manifest (rep 1..3 unaware + rep 1 aware per lambda)
    ext_b_refits = NamedTuple[]
    pnames_b = ["delay_coefficient", "state_coefficient", "previous_failure_coefficient", "retention"]
    for cond in cal_b["conditions"]
        lam = Float64(cond["lambda"])
        fs = sort(all_fits_b[lam]; by = f -> Int(f["replication"]))
        for rep in 1:3
            rel_b = @sprintf("outputs/frozen_data/ext_b_lam%d_rep%04d.csv", Int(lam), rep)
            f_un = fs[rep]
            for j in 1:4
                push!(ext_b_refits, (
                    dataset = rel_b,
                    lambda = lam,
                    replication = rep,
                    aware = false,
                    nodes = Int(f_un["nodes"]),
                    param_index = j,
                    parameter = pnames_b[j],
                    theta_raw = Float64(f_un["theta"][j]),
                    estimate = Float64(f_un["estimate"][j]),
                    se = Float64(f_un["se"][j]),
                    nll = Float64(f_un["nll"]),
                    valid = Bool(f_un["valid"]),
                ))
            end
            if rep == 1
                db1 = read_ext_b_dataset(joinpath(EXT_ROOT, rel_b))
                f_aw = fit_ext_b(db1, cb; aware = true)
                for j in 1:4
                    push!(ext_b_refits, (
                        dataset = rel_b,
                        lambda = lam,
                        replication = rep,
                        aware = true,
                        nodes = Int(f_aw["nodes"]),
                        param_index = j,
                        parameter = pnames_b[j],
                        theta_raw = Float64(f_aw["theta"][j]),
                        estimate = Float64(f_aw["estimate"][j]),
                        se = Float64(f_aw["se"][j]),
                        nll = Float64(f_aw["nll"]),
                        valid = Bool(f_aw["valid"]),
                    ))
                end
            end
        end
    end
    write_csv(joinpath(frozen_dir, "ext_b_refit_manifest.csv"), ext_b_refits)
    println("Extension B finished in ", round(time() - t_b; digits = 2), " s")

    # -------------------------------------------------------------------------
    # EXTENSION C: Multi-Period (T = 8), Non-Collapsibility, Recon & IPW
    # -------------------------------------------------------------------------
    println("\n=== Running Extension C (400 replications x 2x2 Spaced + 2x2 Tutor, T=8) ===")
    flush(stdout)
    t_c = time()
    cc = cfg["extension_c"]
    n_reps_c = Int(cc["replications"])
    off_cs = Int(ns["ext_c_spaced_offset"])
    off_ct = Int(ns["ext_c_tutor_offset"])

    ext_c_rows = NamedTuple[]
    ext_c_refits = NamedTuple[]

    cells_c = [
        ("spaced", -2.40, 0.90, off_cs + 10_000),
        ("spaced", -2.40, 0.60, off_cs + 20_000),
        ("spaced", -1.00, 0.90, off_cs + 30_000),
        ("spaced", -1.00, 0.60, off_cs + 40_000),
        ("tutor", 0.35, 0.90, off_ct + 10_000),
        ("tutor", 0.35, 0.60, off_ct + 20_000),
        ("tutor", 2.00, 0.90, off_ct + 30_000),
        ("tutor", 2.00, 0.60, off_ct + 40_000),
    ]

    for (arch, b0, rel, cell_off) in cells_c
        for rep in 1:n_reps_c
            seed = master_seed + cell_off + rep
            dc = arch == "spaced" ? simulate_ext_c_spaced(cc, seed, b0, rel) : simulate_ext_c_tutor(cc, seed, b0, rel)
            fits = fit_all_ext_c(dc, cc)
            rel_c = ""
            if rep <= 2
                tag = replace(@sprintf("%s_b%.2f_r%.2f", arch, b0, rel), "-" => "m", "." => "p")
                rel_c = @sprintf("outputs/frozen_data/ext_c_%s_rep%04d.csv", tag, rep)
                write_ext_c_dataset(joinpath(EXT_ROOT, rel_c), dc)
            end
            for fc in fits
                push!(ext_c_rows, (
                    architecture = arch,
                    intercept = b0,
                    reliability = rel,
                    replication = rep,
                    seed = seed,
                    estimator = fc.estimator,
                    truth_conditional = fc.truth_conditional,
                    zla_attenuated_benchmark = fc.zla_attenuated_benchmark,
                    resid_state_var_given_plan = fc.resid_state_var_given_plan,
                    action_sd = fc.action_sd,
                    outcome_rate = fc.outcome_rate,
                    estimate = fc.estimate,
                    se = fc.se,
                    df = fc.df,
                    ci_low = fc.ci_low,
                    ci_high = fc.ci_high,
                    valid = fc.valid,
                    status = fc.status,
                    covered_conditional = fc.covered_conditional,
                    covered_zla = fc.covered_zla,
                    sign_error = fc.sign_error,
                    ess_raw = fc.ess_raw,
                    ess_trunc = fc.ess_trunc,
                    trunc_frac = fc.trunc_frac,
                ))
                if rep <= 2
                    push!(ext_c_refits, (
                        dataset = rel_c,
                        architecture = arch,
                        intercept = b0,
                        reliability = rel,
                        replication = rep,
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
        end
        println(@sprintf("  [ExtC] Completed cell %-6s b0=%5.2f rel=%.2f (elapsed %.1f s)", arch, b0, rel, time() - t_c))
        flush(stdout)
    end

    sum_c = summarize_ext_c(ext_c_rows)
    write_csv(joinpath(out_dir, "ext_c_replications.csv"), ext_c_rows)
    write_csv(joinpath(out_dir, "ext_c_summary.csv"), sum_c)
    write_csv(joinpath(frozen_dir, "ext_c_refit_manifest.csv"), ext_c_refits)
    println("Extension C finished in ", round(time() - t_c; digits = 2), " s")

    # Shut down extra workers cleanly
    if nprocs() > 1
        rmprocs(workers())
    end

    wall_total = time() - t_start_wall
    ts_finished = string(now())
    manifest_out = Dict(
        "status" => "completed",
        "started" => ts_started,
        "finished" => ts_finished,
        "wall_seconds" => wall_total,
        "julia_version" => string(VERSION),
        "workers_ext_b" => n_workers,
        "blas_threads" => 1,
        "pre_run_hashes_sha256" => hash_sig,
        "verified_frozen_files" => n_verified,
        "ext_a_rows" => length(ext_a_rows),
        "ext_b_rows" => length(sum_b.replications),
        "ext_c_rows" => length(ext_c_rows),
    )
    write_toml_atomic(joinpath(out_dir, "confirmatory_manifest.toml"), manifest_out)
    println("\nAll confirmatory simulations completed in $(round(wall_total; digits=2)) s.")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
