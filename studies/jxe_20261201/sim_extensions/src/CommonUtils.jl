module CommonUtils

using LinearAlgebra
using Random
using Statistics
using TOML
using SHA
using Printf
using Dates

export EXT_ROOT, load_design, file_sha256, logistic, logit, softplus, logbern,
       logaddexp, gauss_legendre, norm_cdf, student_t_quantile_975,
       standardize_vec, weighted_logistic_cr2_satt, write_csv, write_toml_atomic,
       verify_pre_run_hashes

const EXT_ROOT = normpath(joinpath(@__DIR__, ".."))

load_design() = TOML.parsefile(joinpath(EXT_ROOT, "config", "design.toml"))
file_sha256(path::AbstractString) = bytes2hex(sha256(read(path)))

@inline logistic(x::Real) = x >= 0 ? inv(1.0 + exp(-Float64(x))) : (z = exp(Float64(x)); z / (1.0 + z))
@inline logit(p::Real) = log(Float64(p) / (1.0 - Float64(p)))
@inline softplus(x::Real) = (v = Float64(x); max(v, 0.0) + log1p(exp(-abs(v))))
@inline logbern(y::Real, eta::Real) = y == 1 ? -softplus(-eta) : -softplus(eta)

@inline function logaddexp(a::Real, b::Real)
    fa = Float64(a)
    fb = Float64(b)
    if !isfinite(fa) && fa < 0
        return fb
    elseif !isfinite(fb) && fb < 0
        return fa
    end
    m = max(fa, fb)
    m + log1p(exp(-abs(fa - fb)))
end

function gauss_legendre(n::Int)
    eb = [k / sqrt(4.0 * k * k - 1.0) for k in 1:(n - 1)]
    eg = eigen(SymTridiagonal(zeros(Float64, n), eb))
    (nodes = eg.values, weights = 2.0 .* vec(eg.vectors[1, :] .^ 2))
end

const GL64 = gauss_legendre(64)

"""
Exact standard normal CDF via 64-node Gauss-Legendre integration on [0, |z|],
accurate to IEEE Float64 precision (~1e-15) without external packages.
"""
function norm_cdf(z::Real)
    x = Float64(z)
    isnan(x) && return NaN
    x <= -12.0 && return 0.0
    x >= 12.0 && return 1.0
    x == 0.0 && return 0.5
    ax = abs(x)
    half = 0.5 * ax
    acc = 0.0
    @inbounds for k in eachindex(GL64.nodes)
        u = half * (GL64.nodes[k] + 1.0)
        acc += GL64.weights[k] * exp(-0.5 * u * u)
    end
    area = half * acc / sqrt(2.0 * pi)
    x > 0.0 ? 0.5 + area : 0.5 - area
end

"""
Exact two-sided 95% Student-t quantile qt(0.975, df) for any df >= 1.0.
Uses the smooth trigonometric representation integral_0^theta cos(u)^(df-1) du
evaluated with 64-node Gauss-Legendre quadrature and polished with Newton steps.
"""
function student_t_quantile_975(df::Real)
    nu = Float64(df)
    (isnan(nu) || nu <= 0.0) && return NaN
    z = 1.959963984540054
    if nu > 1.0e5
        return z + (z^3 + z) / (4.0 * nu) + (5.0 * z^5 + 16.0 * z^3 + 3.0 * z) / (96.0 * nu^2)
    end
    upper_theta = min(0.5 * pi, 14.0 / sqrt(max(nu, 1.0)))
    function cos_integral(a::Float64, b::Float64)
        b <= a && return 0.0
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        s = 0.0
        @inbounds for k in eachindex(GL64.nodes)
            th = mid + half * GL64.nodes[k]
            c = max(cos(th), 0.0)
            s += GL64.weights[k] * exp((nu - 1.0) * log(max(c, 1.0e-300)))
        end
        half * s
    end
    total_int = cos_integral(0.0, upper_theta)
    t = nu >= 4.0 ? (z + (z^3 + z) / (4.0 * nu) + (5.0 * z^5 + 16.0 * z^3 + 3.0 * z) / (96.0 * nu^2)) :
        (nu >= 2.0 ? 2.0 + 3.0 / nu : 12.706204736432095)
    for _ in 1:14
        th0 = min(atan(t / sqrt(nu)), upper_theta)
        num_int = cos_integral(0.0, th0)
        ratio = num_int / total_int
        err = ratio - 0.95
        abs(err) < 1.0e-15 && break
        deriv = exp(0.5 * (nu + 1.0) * log(1.0 / (1.0 + t * t / nu))) / (sqrt(nu) * total_int)
        step = err / max(deriv, 1.0e-30)
        t = max(t - step, 1.0e-6)
        abs(step) < 1.0e-14 * (1.0 + t) && break
    end
    t
end

function standardize_vec(values::AbstractVector{<:Real})
    n = length(values)
    mu = mean(Float64(v) for v in values)
    s = std(Float64.(values); corrected = true)
    if !isfinite(s) || s <= 0.0
        return zeros(Float64, n), 1.0
    end
    ([(Float64(v) - mu) / s for v in values], s)
end

"""
Weighted (or unweighted when weights = ones) logistic regression M-estimator
with exact Bell-McCaffrey / Pustejovsky-Tipton CR2 bias-reduced cluster
covariance and Satterthwaite degrees of freedom in standardized Bernoulli
innovation coordinates:
  score_g(beta) = sum_{i in g} q_i X_i (y_i - p_i)
  Var_working(y_i | X_i) = v_i = p_i (1 - p_i)   (sampling/IPW weights q_i do NOT alter Var(y_i))
When q_i == 1 for all i, this reduces identically to Pearson-linearized CR2/Satterthwaite.
"""
function weighted_logistic_cr2_satt(
    X_no_intercept::Matrix{Float64},
    y::Vector{Float64},
    clusters::Vector{Int};
    weights::Union{Nothing, Vector{Float64}} = nothing,
    focal_col::Int = 2,
    max_iter::Int = 100,
    step_tol::Float64 = 1.0e-9,
    grad_tol::Float64 = 1.0e-6,
    focal_boundary::Float64 = 15.0,
)
    n, p0 = size(X_no_intercept)
    X = hcat(ones(Float64, n), X_no_intercept)
    p = p0 + 1
    q = weights === nothing ? ones(Float64, n) : copy(weights)
    q_mean = mean(q)
    q ./= q_mean

    ybar = clamp(sum(q .* y) / sum(q), 1.0e-4, 1.0 - 1.0e-4)
    beta = zeros(Float64, p)
    beta[1] = logit(ybar)

    function neg_wll(b::Vector{Float64})
        val = 0.0
        @inbounds for i in 1:n
            eta = clamp(dot(view(X, i, :), b), -35.0, 35.0)
            val -= q[i] * logbern(y[i], eta)
        end
        val
    end

    converged = false
    f_cur = neg_wll(beta)
    grad_max = Inf
    for _ in 1:max_iter
        eta = clamp.(X * beta, -35.0, 35.0)
        prob = logistic.(eta)
        v = max.(prob .* (1.0 .- prob), 1.0e-8)
        u = q .* v
        score = X' * (q .* (y .- prob))
        grad_max = maximum(abs.(score)) / n
        info = Symmetric(X' * (u .* X))
        ev_min = minimum(eigvals(info))
        reg = ev_min < 1.0e-10 ? (1.0e-10 - ev_min) : 0.0
        step = (info + reg * I) \ score
        if grad_max < grad_tol && maximum(abs.(step)) < step_tol
            converged = true
            break
        end
        scale = 1.0
        accepted = false
        for _ in 1:25
            cand = beta .+ scale .* step
            f_cand = neg_wll(cand)
            if isfinite(f_cand) && (
                f_cand <= f_cur + 1.0e-12 ||
                (scale == 1.0 && maximum(abs.(step)) < 1.0e-5 &&
                 maximum(abs.(X' * (q .* (y .- logistic.(clamp.(X * cand, -35.0, 35.0)))))) / n < grad_max)
            )
                beta = cand
                f_cur = f_cand
                accepted = true
                break
            end
            scale *= 0.5
        end
        if !accepted
            eta2 = clamp.(X * beta, -35.0, 35.0)
            prob2 = logistic.(eta2)
            grad_max = maximum(abs.(X' * (q .* (y .- prob2)))) / n
            converged = grad_max < grad_tol
            break
        end
        if maximum(abs.(scale .* step)) < step_tol
            eta2 = clamp.(X * beta, -35.0, 35.0)
            prob2 = logistic.(eta2)
            grad_max = maximum(abs.(X' * (q .* (y .- prob2)))) / n
            if grad_max < grad_tol
                converged = true
                break
            end
        end
    end

    eta = clamp.(X * beta, -35.0, 35.0)
    prob = logistic.(eta)
    v = max.(prob .* (1.0 .- prob), 1.0e-8)
    sqrt_v = sqrt.(v)
    r_pearson = (y .- prob) ./ sqrt_v
    L = sqrt_v .* X
    M = (q .* sqrt_v) .* X
    info = Symmetric(M' * L)
    ev_info = eigvals(info)
    boundary = !all(isfinite, beta) || abs(beta[focal_col]) >= focal_boundary
    posdef_ok = minimum(ev_info) > 1.0e-10 && cond(info) < 1.0e10
    valid = converged && posdef_ok && !boundary

    if !valid
        status = boundary ? "boundary" : (!posdef_ok ? "singular_information" : "not_converged")
        return (
            beta = beta,
            estimate = beta[focal_col],
            se = NaN,
            df = NaN,
            ci_low = NaN,
            ci_high = NaN,
            valid = false,
            converged = converged,
            boundary = boundary,
            status = status,
            grad_max = grad_max,
        )
    end

    B = Matrix(inv(info))
    MtM = M' * M
    BMtMB = Symmetric(B * MtM * B')
    unique_g = sort(unique(clusters))
    G = length(unique_g)

    meat = zeros(Float64, p, p)
    c_vec = zeros(Float64, p)
    c_vec[focal_col] = 1.0
    Bc = B * c_vec

    d_list = Vector{Vector{Float64}}(undef, G)
    Lg_list = Vector{Matrix{Float64}}(undef, G)
    Mg_list = Vector{Matrix{Float64}}(undef, G)
    d_dot_L = zeros(Float64, G, p)
    d_dot_M = zeros(Float64, G, p)
    d_norm2 = zeros(Float64, G)

    for (gi, g) in enumerate(unique_g)
        idx = findall(==(g), clusters)
        Lg = L[idx, :]
        Mg = M[idx, :]
        rg = r_pearson[idx]
        ng = length(idx)
        # Omega_g = I_{ng} - Lg*B*Mg' - Mg*B'*Lg' + Lg*B*MtM*B'*Lg'
        # Since ng is modest (160 in spaced, 48 in tutor), explicit Symmetric(Omega_g)
        # is exact, fast (<0.1 ms), and avoids any low-rank subspace mismatch.
        LB = Lg * B
        Omega_g = Symmetric(Matrix{Float64}(I, ng, ng) - LB * Mg' - Mg * LB' + Lg * BMtMB * Lg')
        eg = eigen(Omega_g)
        inv_sqrt_vals = [lam > 1.0e-12 ? (1.0 / sqrt(lam)) : 0.0 for lam in eg.values]
        Ag = eg.vectors * Diagonal(inv_sqrt_vals) * eg.vectors'
        adj = Ag * rg
        ug = Mg' * adj
        meat .+= ug * ug'

        # l_g^T = c^T B M_g^T A_g (I - H)_g = d_g^T (I - H)_g, where d_g = A_g M_g B c
        dg = Ag * (Mg * Bc)
        d_list[gi] = dg
        Lg_list[gi] = Lg
        Mg_list[gi] = Mg
        d_norm2[gi] = dot(dg, dg)
        d_dot_L[gi, :] = vec(dg' * Lg)
        d_dot_M[gi, :] = vec(dg' * Mg)
    end

    vcov = Symmetric(B * meat * B')
    se_vec = sqrt.(max.(diag(vcov), 0.0))
    se_focal = se_vec[focal_col]

    # Exact Satterthwaite Gram matrix K_{g, h} = l_g^T l_h:
    # Since l_g = e_g(d_g) - M (B' L_g' d_g), where e_g embeds d_g into cluster g:
    # l_g^T l_h = delta_{gh} (d_g^T d_g) - (d_g^T M_g) B L_h^T d_h - (d_g^T L_g) B M_h^T d_h
    #             + (d_g^T L_g) B (M' M) B' (L_h^T d_h)
    K = Diagonal(d_norm2) - (d_dot_M * B * d_dot_L') - (d_dot_L * B * d_dot_M') +
        (d_dot_L * BMtMB * d_dot_L')
    denom_K = sum(abs2, K)
    df_satt = denom_K > 0.0 ? (tr(K)^2) / denom_K : NaN
    crit = (isfinite(df_satt) && df_satt > 0.0) ? student_t_quantile_975(df_satt) : NaN

    est = beta[focal_col]
    ci_lo = est - crit * se_focal
    ci_hi = est + crit * se_focal
    inf_ok = isfinite(est) && isfinite(se_focal) && se_focal > 0.0 &&
             isfinite(df_satt) && df_satt > 0.0 && isfinite(crit) &&
             isfinite(ci_lo) && isfinite(ci_hi)
    if !inf_ok
        return (
            beta = beta,
            estimate = est,
            se = NaN,
            df = NaN,
            ci_low = NaN,
            ci_high = NaN,
            valid = false,
            converged = true,
            boundary = false,
            status = "invalid_inference",
            grad_max = grad_max,
        )
    end
    (
        beta = beta,
        estimate = est,
        se = se_focal,
        df = df_satt,
        ci_low = ci_lo,
        ci_high = ci_hi,
        valid = true,
        converged = true,
        boundary = false,
        status = "valid",
        grad_max = grad_max,
    )
end

function csv_escape(val)
    if val === missing || val === nothing
        return ""
    elseif val isa Bool
        return val ? "true" : "false"
    elseif val isa AbstractFloat
        return isfinite(val) ? @sprintf("%.15g", Float64(val)) : "NA"
    end
    s = string(val)
    if occursin(',', s) || occursin('"', s) || occursin('\n', s)
        return "\"" * replace(s, "\"" => "\"\"") * "\""
    end
    s
end

function write_csv(path::AbstractString, rows::AbstractVector)
    isempty(rows) && error("Cannot write empty CSV: $path")
    mkpath(dirname(path))
    cols = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(string.(cols), ","))
        for r in rows
            println(io, join((csv_escape(getproperty(r, c)) for c in cols), ","))
        end
    end
end

function write_toml_atomic(path::AbstractString, obj)
    mkpath(dirname(path))
    tmp = path * ".tmp-" * string(getpid()) * "-" * string(rand(UInt32))
    open(tmp, "w") do io
        TOML.print(io, obj; sorted = true)
    end
    mv(tmp, path; force = true)
end

function verify_pre_run_hashes(hash_file::AbstractString)
    isfile(hash_file) || error("Missing pre-run hash freeze file: $hash_file")
    lines = filter(!isempty, strip.(readlines(hash_file)))
    checked = 0
    for line in lines
        startswith(line, "#") && continue
        parts = split(line)
        length(parts) >= 2 || error("Malformed line in $hash_file: $line")
        expected = lowercase(parts[1])
        rel = strip(line[(length(parts[1]) + 1):end])
        full = normpath(joinpath(EXT_ROOT, rel))
        isfile(full) || error("Frozen file missing on disk: $full")
        actual = lowercase(file_sha256(full))
        actual == expected || error("SHA256 mismatch for $rel: expected $expected, got $actual")
        checked += 1
    end
    checked > 0 || error("No files verified in $hash_file")
    checked
end

end
