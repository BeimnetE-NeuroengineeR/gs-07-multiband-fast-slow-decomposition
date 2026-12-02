using LinearAlgebra, Statistics, Random, Printf

function zscore_vec(x::Vector{Float64})
    mu = mean(x)
    sd = std(x; corrected=false)
    sd < 1e-12 ? zeros(length(x)) : (x .- mu) ./ sd
end

function shift_vec(x::Vector{Float64}, lag_steps::Float64)
    T = length(x)
    out = zeros(T)
    for t in 1:T
        src = Float64(t) - lag_steps
        i0 = floor(Int, src)
        frac = src - i0
        c0 = clamp(i0, 1, T)
        c1 = clamp(i0 + 1, 1, T)
        out[t] = (1.0 - frac) * x[c0] + frac * x[c1]
    end
    return out
end

function moving_avg(x::Vector{Float64}, half_win::Int)
    T = length(x)
    out = zeros(T)
    for t in 1:T
        lo = clamp(t - half_win, 1, T)
        hi = clamp(t + half_win, 1, T)
        out[t] = mean(x[lo:hi])
    end
    return out
end

function regress_out_cols(y::Vector{Float64}, X::Matrix{Float64})
    p = size(X, 2)
    p == 0 && return copy(y)
    XtX = X' * X + 1e-8 * I(p)
    beta = XtX \ (X' * y)
    return y .- X * beta
end

function safe_r2(a::Vector{Float64}, b::Vector{Float64})
    if std(a; corrected=false) < 1e-12 || std(b; corrected=false) < 1e-12
        return 0.0
    end
    r = cor(a, b)
    return isnan(r) ? 0.0 : clamp(r^2, 0.0, 1.0)
end

function run_trial(noise_std::Float64, seed::Int)
    rng = MersenneTwister(seed)
    T = 240
    N = 60
    tr = 2.0
    t = collect(0:(T-1)) .* tr

    true_arousal = zscore_vec(sin.(2pi * 0.018 .* t .+ 0.35) .+ 0.30 .* cos.(2pi * 0.023 .* t .- 0.25))
    vasc_fast = zscore_vec(sin.(2pi * 0.078 .* t .+ 0.9) .+ 0.40 .* cos.(2pi * 0.105 .* t .+ 0.4))
    net_waves = [zscore_vec(randn(rng, T)) for _ in 1:6]
    lags_sec = collect(range(-2.0, 2.0; length=N))

    bold = zeros(T, N)
    vasc_parcels = zeros(T, N)
    for n in 1:N
        vp = shift_vec(vasc_fast, lags_sec[n] / tr)
        vasc_parcels[:, n] = vp
        ar_load = 0.70 + 0.25 * sin(pi * n / N)
        bold[:, n] = 0.80 .* net_waves[mod1(n, 6)] .+ 0.75 * ar_load .* true_arousal .+ 0.90 .* vp .+ noise_std .* randn(rng, T)
    end

    gs = vec(mean(bold; dims=2))
    slow_gs = zscore_vec(moving_avg(gs, 7))
    fast_gs = zscore_vec(gs .- moving_avg(gs, 5))
    hf_gs = zscore_vec(vcat([0.0], [gs[k] - 0.85 * gs[k-1] for k in 2:T]))

    est_lags = zeros(N)
    for n in 1:N
        p_ts = bold[:, n]
        hf_p = zscore_vec(vcat([0.0], [p_ts[k] - 0.85 * p_ts[k-1] for k in 2:T]))
        best_r = -2.0
        best_l = 0.0
        for step in -12:12
            cand = step * 0.25
            r = cor(hf_p, shift_vec(hf_gs, cand))
            if !isnan(r) && r > best_r
                best_r = r
                best_l = cand
            end
        end
        est_lags[n] = best_l
    end

    methods = ["Mean_GSR", "SingleBand_Lag_Reg", "Joint_Multiband_Reg"]
    out = Dict{String, Tuple{Float64, Float64, Float64}}()
    for m in methods
        ar_acc = 0.0
        va_acc = 0.0
        for n in 1:N
            y = bold[:, n]
            cleaned = if m == "Mean_GSR"
                regress_out_cols(y, reshape(gs, T, 1))
            elseif m == "SingleBand_Lag_Reg"
                regress_out_cols(y, reshape(shift_vec(gs, est_lags[n]), T, 1))
            else
                lag_fast = shift_vec(fast_gs, est_lags[n])
                lag_slow = shift_vec(slow_gs, est_lags[n])
                # Preserve slow arousal by only regressing lagged fast component orthogonal to slow_gs
                fast_orth = regress_out_cols(lag_fast, reshape(slow_gs, T, 1))
                slow_vasc_leak = regress_out_cols(lag_slow, reshape(slow_gs, T, 1))
                regress_out_cols(y, hcat(fast_orth, slow_vasc_leak))
            end
            ar_acc += safe_r2(cleaned, true_arousal)
            va_acc += safe_r2(cleaned, vasc_parcels[:, n])
        end
        mar = ar_acc / N
        mva = va_acc / N
        out[m] = (mar, mva, mar / (mva + 1e-6))
    end
    return out
end

function main()
    length(ARGS) < 1 && error("Usage: julia multiband_decomposition.jl <out_csv>")
    out_csv = ARGS[1]
    noises = [0.2, 0.5, 0.8, 1.2]
    seeds = [11, 22, 33, 44]
    open(out_csv, "w") do io
        println(io, "noise_std,method,arousal_r2,vasc_leakage_r2,selectivity")
        for nz in noises
            acc = Dict(m => [0.0, 0.0, 0.0] for m in ["Mean_GSR", "SingleBand_Lag_Reg", "Joint_Multiband_Reg"])
            for s in seeds
                res = run_trial(nz, s)
                for (m, tup) in res
                    acc[m][1] += tup[1]
                    acc[m][2] += tup[2]
                    acc[m][3] += tup[3]
                end
            end
            ns = Float64(length(seeds))
            for m in ["Mean_GSR", "SingleBand_Lag_Reg", "Joint_Multiband_Reg"]
                @printf(io, "%.2f,%s,%.6f,%.6f,%.6f\n", nz, m, acc[m][1]/ns, acc[m][2]/ns, acc[m][3]/ns)
            end
        end
    end
end

main()
