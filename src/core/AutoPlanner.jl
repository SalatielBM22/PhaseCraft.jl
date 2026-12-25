# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module AutoPlanner

using ..Spec: FIRDesignSpec, HardConstraints, PHASE_LINEAR,
    PHASE_MINIMUM_KOLMOGOROV, PHASE_MINIMUM_DHCT, MAX_N_TAPS, default_band_high_hz, validate_spec
using ..SpectralFFTL: SpectralWorkspace, next_pow2
using ..FixedPoint: estimate_dsp_slices
using ..WindowCatalog: build_window
using ..Synthesis: makima_interp, synthesize_fir
using ..CrossoversAndPhase: CrossoverSpec
using ..ParametricWorkbench: WorkbenchSpec, compile_parametric_workbench

export AutoPlanConfig,
    AutoPlanResult,
    SolverOrderBudget,
    SolverBudgetPlan,
    SOLVER_ORDER_BUDGETS,
    plan_solver_budget,
    estimate_auto_f_res,
    plan_filter_dimensions,
    compile_multirate_set

"""
    AutoPlanConfig(; f_res_hz=nothing, f_res_bounds_hz=(1.0, 40.0), bins_per_feature=2.5,
                   cepstral_oversample=8, max_n_taps_cap=131_071, slope_tolerance_db=1.0,
                   max_group_delay_ms=nothing)

Contract-driven sizing policy. `f_res_hz = nothing` derives the resolution from the contract's own
features (`estimate_auto_f_res`); `bins_per_feature` resolution cells must fit inside the narrowest
feature; `cepstral_oversample * n_taps` is the minimum FFT for cepstral minimum-phase synthesis.
"""
struct AutoPlanConfig
    f_res_hz::Union{Nothing, Float64}
    f_res_bounds_hz::Tuple{Float64, Float64}
    bins_per_feature::Float64
    cepstral_oversample::Int
    max_n_taps_cap::Int
    slope_tolerance_db::Float64
    max_group_delay_ms::Union{Nothing, Float64}
end

function AutoPlanConfig(;
    f_res_hz::Union{Nothing, Real}=nothing,
    f_res_bounds_hz::Tuple{Real, Real}=(1.0, 40.0),
    bins_per_feature::Real=2.5,
    cepstral_oversample::Int=8,
    max_n_taps_cap::Int=MAX_N_TAPS,
    slope_tolerance_db::Real=1.0,
    max_group_delay_ms::Union{Nothing, Real}=nothing,
)
    lo, hi = Float64.(f_res_bounds_hz)
    (0.0 < lo <= hi) || throw(ArgumentError("f_res_bounds_hz must satisfy 0 < lo <= hi"))
    (f_res_hz === nothing || f_res_hz > 0) || throw(ArgumentError("f_res_hz must be > 0"))
    bins_per_feature >= 1 || throw(ArgumentError("bins_per_feature must be >= 1"))
    cepstral_oversample >= 1 || throw(ArgumentError("cepstral_oversample must be >= 1"))
    3 <= max_n_taps_cap <= MAX_N_TAPS || throw(ArgumentError("max_n_taps_cap must lie in 3..$MAX_N_TAPS"))
    slope_tolerance_db > 0 || throw(ArgumentError("slope_tolerance_db must be > 0"))
    (max_group_delay_ms === nothing || max_group_delay_ms > 0) || throw(ArgumentError("max_group_delay_ms must be > 0"))
    return AutoPlanConfig(
        f_res_hz === nothing ? nothing : Float64(f_res_hz), (lo, hi), Float64(bins_per_feature),
        cepstral_oversample, max_n_taps_cap, Float64(slope_tolerance_db),
        max_group_delay_ms === nothing ? nothing : Float64(max_group_delay_ms),
    )
end

struct AutoPlanResult
    fs_hz::Float64
    f_res_hz::Float64
    phase_mode::Symbol            # final phase class after escalation (:linear | :minimum)
    enbw_bins::Float64
    n_taps_resolution::Int
    n_taps_selectivity::Int
    n_taps_gd_cap::Int            # typemax(Int) = unconstrained
    n_taps_dsp_cap::Int          # typemax(Int) = unconstrained
    recommended_n_taps::Int
    recommended_n_fft::Int
    actual_bin_hz::Float64
    actual_gd_ms::Float64         # NaN for minimum phase (signal dependent; certify on realized taps)
    escalate_to_minphase::Bool
    diagnostics::Vector{String}
end

# Equivalent noise bandwidth (bins) of the synthesis window: N * sum(w^2) / sum(w)^2
function _enbw_bins(kind::Symbol; beta::Real=6.5)::Float64
    w = build_window(kind, 4097; beta=beta)
    return length(w) * sum(abs2, w) / sum(w)^2
end

# Kaiser (1974) length estimate for attenuation `a_db` over transition `df_hz`
_kaiser_taps(a_db::Float64, df_hz::Float64, fs::Float64)::Int =
    a_db > 21.0 ? ceil(Int, (a_db - 7.95) / (14.36 * df_hz / fs)) + 1 : ceil(Int, 0.9222 * fs / df_hz) + 1

function _required_taps(pm::Symbol, enbw, fs, f_res, atten, df)::Tuple{Int, Int}
    # one-sided (causal) decay needs half the support of a two-sided linear-phase response: tau = 1/(pi df)
    n_res = ceil(Int, enbw * fs / f_res * (pm == :minimum ? 0.5 : 1.0))
    n_sel = (atten === nothing || df === nothing) ? 0 :
        pm == :linear ? _kaiser_taps(Float64(atten), Float64(df), fs) :
        cld(_kaiser_taps(2.0 * Float64(atten), Float64(df), fs) + 1, 2) # Herrmann-Schuessler: |H_min|^2 = H_lin
    return n_res, n_sel
end

function _caps(pm::Symbol, fs, max_gd_ms, dsp_budget, family, in_bits, coeff_bits)::Tuple{Int, Int}
    gd_cap = (pm == :linear && max_gd_ms !== nothing) ? floor(Int, 2.0 * max_gd_ms * 1e-3 * fs) + 1 : typemax(Int)
    dsp_cap = if dsp_budget === nothing
        typemax(Int)
    else
        fold = pm == :linear # symmetric pre-adders: ceil(N/2) multipliers, one extra input bit
        m = dsp_budget ÷ estimate_dsp_slices(family, in_bits + (fold ? 1 : 0), coeff_bits, 1)
        fold ? max(2m - 1, 0) : m
    end
    return gd_cap, dsp_cap
end

"""
    plan_filter_dimensions(fs_hz; f_res_hz, window_kind=:blackman_harris_4term, window_beta=6.5,
                           phase_mode=:linear, min_stopband_atten_db=nothing, transition_hz=nothing,
                           max_group_delay_ms=nothing, max_dsp_slices=nothing, silicon_family="XC7A50T",
                           coeff_bits=24, input_bits=24, config=AutoPlanConfig()) -> AutoPlanResult

Size an FIR for sample rate `fs_hz` from its contract: `n_taps_resolution = ceil(ENBW * fs / f_res)`
(halved for minimum phase), Kaiser selectivity (Herrmann-Schuessler for minimum phase), the linear-phase
group-delay cap `2 * gd * fs + 1`, and the multiplier cap from `estimate_dsp_slices`. Linear phase escalates to
minimum phase when the group-delay or multiplier cap cannot hold the required length. The FFT is
`next_pow2(max(8N, 4 fs / f_res, cepstral_oversample * N))`, so `actual_bin_hz <= f_res / 4`.
"""
function plan_filter_dimensions(
    fs_hz::Real;
    f_res_hz::Real,
    window_kind::Symbol=:blackman_harris_4term,
    window_beta::Real=6.5,
    phase_mode::Symbol=:linear,
    min_stopband_atten_db::Union{Nothing, Real}=nothing,
    transition_hz::Union{Nothing, Real}=nothing,
    max_group_delay_ms::Union{Nothing, Real}=nothing,
    max_dsp_slices::Union{Nothing, Int}=nothing,
    silicon_family::AbstractString="XC7A50T",
    coeff_bits::Int=24,
    input_bits::Int=24,
    config::AutoPlanConfig=AutoPlanConfig(),
)::AutoPlanResult
    fs, f_res = Float64(fs_hz), Float64(f_res_hz)
    (fs > 0 && 0 < f_res < 0.5 * fs) || throw(ArgumentError("Require fs_hz > 0 and 0 < f_res_hz < fs/2"))
    phase_mode in (:linear, :minimum) || throw(ArgumentError("phase_mode must be :linear or :minimum"))
    (transition_hz === nothing || 0 < transition_hz < 0.5 * fs) || throw(ArgumentError("transition_hz must lie in (0, fs/2)"))
    diag = String[]
    enbw = _enbw_bins(window_kind; beta=window_beta)
    pm = phase_mode
    n_res, n_sel = _required_taps(pm, enbw, fs, f_res, min_stopband_atten_db, transition_hz)
    gd_cap, dsp_cap = _caps(pm, fs, max_group_delay_ms, max_dsp_slices, silicon_family, input_bits, coeff_bits)
    need = max(n_res, n_sel, 3)
    escalate = pm == :linear && need > min(gd_cap, dsp_cap)
    if escalate
        push!(diag, "linear phase needs $need taps but group-delay and DSP-slice caps allow $(min(gd_cap, dsp_cap)): escalating to minimum phase")
        pm = :minimum
        n_res, n_sel = _required_taps(pm, enbw, fs, f_res, min_stopband_atten_db, transition_hz)
        gd_cap, dsp_cap = _caps(pm, fs, max_group_delay_ms, max_dsp_slices, silicon_family, input_bits, coeff_bits)
        need = max(n_res, n_sel, 3)
    end
    cap = min(gd_cap, dsp_cap, config.max_n_taps_cap)
    cap >= 3 || throw(ArgumentError("Contract caps leave fewer than 3 taps (group-delay or DSP-slice budget too small) at fs=$fs Hz"))
    n = min(need, cap)
    need > cap && push!(diag, "contract needs $need taps at fs=$fs Hz but caps allow $cap: clipped, effective resolution ~$(round(enbw * fs / cap; sigdigits=3)) Hz")
    pm == :linear && iseven(n) && (n = n + 1 <= cap ? n + 1 : n - 1) # Type-I: integer (N-1)/2 delay
    cep = pm == :minimum ? config.cepstral_oversample * n : 0
    n_fft = next_pow2(max(8 * n, ceil(Int, 4.0 * fs / f_res), cep, 16))
    gd_ms = pm == :linear ? 0.5 * (n - 1) / fs * 1e3 : NaN
    pm == :minimum && push!(diag, "minimum-phase group delay is signal dependent: certify it on the realized taps")
    return AutoPlanResult(fs, f_res, pm, enbw, n_res, n_sel, gd_cap, dsp_cap, n, n_fft, fs / n_fft, gd_ms, escalate, diag)
end

# Narrowest transition of a crossover: knee width fc*(2^(1/2n) - 2^(-1/2n)) for n-th order analog slopes,
# exact transition spans for brickwall, Hermite-C2 ([fc/R, fc*R]) and Horbach-Keele ([fc, R*fc])
function _xo_widths(xo::CrossoverSpec)::Vector{Float64}
    fcs = xo.pass_type == :band_pass ? Float64[xo.fc_hz, something(xo.fc_high_hz, xo.fc_hz)] : Float64[xo.fc_hz]
    w = if xo.family == :brickwall
        2.0^(0.5 * xo.brickwall_transition_oct) - 2.0^(-0.5 * xo.brickwall_transition_oct)
    elseif xo.family == :hermite_c2
        xo.hk_ratio - 1.0 / xo.hk_ratio
    elseif xo.family == :horbach_keele
        xo.hk_ratio - 1.0
    else
        2.0^(0.5 / xo.order) - 2.0^(-0.5 / xo.order)
    end
    return fcs .* w
end

# Frequency step over which a curve changes by `tol_db`: tol / max |dG/df| over `mask`
function _curve_feature(f::Vector{Float64}, g_db::Vector{Float64}, mask::AbstractVector{Bool}, tol_db::Float64)::Union{Nothing, Float64}
    s = 0.0
    for i in 1:(length(f) - 1)
        (mask[i] && mask[i + 1] && f[i + 1] > f[i]) || continue
        s = max(s, abs(g_db[i + 1] - g_db[i]) / (f[i + 1] - f[i]))
    end
    return s > 0.0 ? tol_db / s : nothing
end

function _features(wb::WorkbenchSpec, cfg::AutoPlanConfig)::Vector{Float64}
    df = Float64[b.fc_hz / b.q for b in wb.eq_bands if b.enabled]
    append!(df, [b.fc_hz / b.q for b in wb.phase_bands if b.enabled])
    wb.rew_filters !== nothing && append!(df, [b.fc_hz / b.q for b in wb.rew_filters.filters if b.enabled && b.q > 0])
    append!(df, [ap.fc_hz / ap.q for ap in wb.allpass_sections])
    for lt in wb.linkwitz_transforms
        push!(df, lt.f0_hz / lt.q0, lt.fp_hz / lt.qp)
    end
    foreach(xo -> append!(df, _xo_widths(xo)), vcat(wb.crossovers, wb.phase_linearizers))
    if wb.measurement !== nothing
        r = wb.measurement.response
        coh = wb.measurement.coherence
        mask = [wb.band_low_hz <= r.freqs_hz[i] <= wb.band_high_hz && (coh === nothing || coh[i] >= wb.min_coherence) for i in eachindex(r.freqs_hz)]
        c = _curve_feature(r.freqs_hz, r.mag_db, mask, cfg.slope_tolerance_db)
        c === nothing || push!(df, c)
    end
    return df
end

function _features(spec::FIRDesignSpec, cfg::AutoPlanConfig)::Vector{Float64}
    m, c = spec.measured, spec.constraints
    eq_db = makima_interp(spec.target.freqs_hz, spec.target.mag_db, m.freqs_hz) .- m.mag_db # realized correction curve
    mask = [c.band_low_hz <= f <= c.band_high_hz for f in m.freqs_hz]
    f = _curve_feature(m.freqs_hz, eq_db, mask, cfg.slope_tolerance_db)
    return f === nothing ? Float64[] : [f]
end

_fs(x::WorkbenchSpec) = x.fs_hz
_fs(x::FIRDesignSpec) = x.constraints.fs_hz

"""
    estimate_auto_f_res(spec_or_wb; config=AutoPlanConfig(), fs_hz=nothing) -> Float64

`f_res = clamp(min(delta_f) / bins_per_feature, lo, hi)` over the contract's features: `fc/Q` of EQ, REW,
allpass and Linkwitz-Transform sections, crossover transition widths, and the frequency step in which the
measured (coherence-valid) or correction curve moves by `slope_tolerance_db`. The lower bound is raised to
`2 fs / max_n_taps_cap` so a linear-phase design can never exceed the RAM-safe tap ceiling.
"""
function estimate_auto_f_res(x::Union{WorkbenchSpec, FIRDesignSpec}; config::AutoPlanConfig=AutoPlanConfig(), fs_hz::Union{Nothing, Real}=nothing)::Float64
    fs = fs_hz === nothing ? _fs(x) : Float64(fs_hz)
    lo = max(config.f_res_bounds_hz[1], 2.0 * fs / config.max_n_taps_cap)
    hi = max(config.f_res_bounds_hz[2], lo)
    df = filter(v -> isfinite(v) && v > 0.0, _features(x, config))
    return isempty(df) ? hi : clamp(minimum(df) / config.bins_per_feature, lo, hi)
end

function _with_rate(wb::WorkbenchSpec, fs::Float64, n::Int, n_fft::Int, method::Symbol)::WorkbenchSpec
    return WorkbenchSpec(
        wb.name; fs_hz=fs, n_taps=n, n_fft=n_fft, synthesis_method=method, window_kind=wb.window_kind,
        window_beta=wb.window_beta, window_atten_db=wb.window_atten_db, window_alpha=wb.window_alpha,
        window_nw=wb.window_nw, irls_iters=wb.irls_iters, irls_lp=wb.irls_lp, preamp_db=wb.preamp_db,
        measurement=wb.measurement, rew_filters=wb.rew_filters, rew_eq_algorithm=wb.rew_eq_algorithm,
        rew_eq_phase_mode=wb.rew_eq_phase_mode, eq_bands=wb.eq_bands, phase_bands=wb.phase_bands,
        arbitrary_phase=wb.arbitrary_phase, crossovers=wb.crossovers,
        linkwitz_transforms=wb.linkwitz_transforms, allpass_sections=wb.allpass_sections,
        phase_linearizers=wb.phase_linearizers, min_coherence=wb.min_coherence,
        coherence_transition=wb.coherence_transition, coherence_model=wb.coherence_model,
        coherence_n_averages=wb.coherence_n_averages, max_phase_std_deg=wb.max_phase_std_deg,
        max_induced_gd_ms=wb.max_induced_gd_ms, excess_phase_bulk_delay_ms=wb.excess_phase_bulk_delay_ms,
        excess_phase_alpha=wb.excess_phase_alpha, excess_phase_fdw_cycles=wb.excess_phase_fdw_cycles,
        band_low_hz=wb.band_low_hz, band_high_hz=min(wb.band_high_hz, default_band_high_hz(fs)), seed=wb.seed,
    )
end

"""
    compile_multirate_set(wb_or_spec, sample_rates_hz; auto_plan=AutoPlanConfig()) -> Vector{NamedTuple}

Compile one contract at every rate in `sample_rates_hz` (standard or arbitrary/SDR rates). `f_res_hz` is
fixed once (explicit or `estimate_auto_f_res` at the highest rate) and `plan_filter_dimensions` scales
`n_taps(fs)` and `n_fft(fs)` so resolution and linear-phase group delay are preserved; a plan that
escalates to minimum phase switches the synthesis to its minimum-phase method. Returns
`(fs_hz, plan, result)` per rate (`result` is a `WorkbenchResult` or a `SynthesisResult`).
"""
function compile_multirate_set(wb::WorkbenchSpec, sample_rates_hz::AbstractVector{<:Real}; auto_plan::AutoPlanConfig=AutoPlanConfig())
    isempty(sample_rates_hz) && throw(ArgumentError("sample_rates_hz cannot be empty"))
    f_res = auto_plan.f_res_hz === nothing ? estimate_auto_f_res(wb; config=auto_plan, fs_hz=maximum(sample_rates_hz)) : auto_plan.f_res_hz
    pm = wb.synthesis_method in (:minphase_kolmogorov, :minphase_dhct) ? :minimum : :linear
    return map(Float64.(sample_rates_hz)) do fs
        plan = plan_filter_dimensions(fs; f_res_hz=f_res, window_kind=wb.window_kind, window_beta=wb.window_beta,
            phase_mode=pm, max_group_delay_ms=auto_plan.max_group_delay_ms, config=auto_plan)
        method = (plan.phase_mode == :minimum && pm == :linear) ? :minphase_kolmogorov : wb.synthesis_method
        (fs_hz=fs, plan=plan, result=compile_parametric_workbench(_with_rate(wb, fs, plan.recommended_n_taps, plan.recommended_n_fft, method)))
    end
end

function compile_multirate_set(spec::FIRDesignSpec, sample_rates_hz::AbstractVector{<:Real}; auto_plan::AutoPlanConfig=AutoPlanConfig())
    isempty(sample_rates_hz) && throw(ArgumentError("sample_rates_hz cannot be empty"))
    f_res = auto_plan.f_res_hz === nothing ? estimate_auto_f_res(spec; config=auto_plan, fs_hz=maximum(sample_rates_hz)) : auto_plan.f_res_hz
    pm = PHASE_LINEAR in spec.phase_classes ? :linear : :minimum
    gd = something(auto_plan.max_group_delay_ms, spec.constraints.max_group_delay_ms)
    return map(Float64.(sample_rates_hz)) do fs
        plan = plan_filter_dimensions(fs; f_res_hz=f_res, window_kind=:kaiser, phase_mode=pm, max_group_delay_ms=gd,
            min_stopband_atten_db=spec.constraints.min_stopband_atten_db, config=auto_plan)
        c = spec.constraints
        n = max(plan.recommended_n_taps, 15)
        hc = HardConstraints(fs, min(c.n_min, n), n, c.max_group_delay_ms, c.max_preringing_db, c.max_band_error_db,
            c.min_stopband_atten_db, c.max_true_peak_dbtp, c.band_low_hz, min(c.band_high_hz, default_band_high_hz(fs)), c.quantization)
        s_fs = FIRDesignSpec(spec.name, spec.measured, spec.target, hc, spec.eq_policy, spec.phase_classes, spec.seed)
        validate_spec(s_fs)
        mins = filter(p -> p in (PHASE_MINIMUM_KOLMOGOROV, PHASE_MINIMUM_DHCT), spec.phase_classes)
        pc = plan.phase_mode == :linear ? PHASE_LINEAR : (isempty(mins) ? PHASE_MINIMUM_KOLMOGOROV : mins[1])
        (fs_hz=fs, plan=plan, result=synthesize_fir(s_fs, SpectralWorkspace(plan.recommended_n_fft), pc, n))
    end
end

"""
    SolverOrderBudget

3-band order budget for a synthesis solver:
- `auto_max`: upper order selected automatically without warning;
- `warn_above`: emit a performance/conditioning warning above this order (`typemax(Int)` = none);
- `explicit_max`: upper order permitted without `allow_large_order = true` (`typemax(Int)` = uncapped);
- `default_time_limit_s`: optional default wall-clock budget (e.g. `60.0` s for HiGHS MILP);
- `fallback_method`: recorded fallback when budget is exceeded.
"""
struct SolverOrderBudget
    auto_max::Int
    warn_above::Int
    explicit_max::Int
    default_time_limit_s::Union{Nothing, Float64}
    fallback_method::Union{Nothing, String}
    note::String
end

const SOLVER_ORDER_BUDGETS = Dict{String, SolverOrderBudget}(
    "adjoint_grad" => SolverOrderBudget(65_536, typemax(Int), typemax(Int), nothing, nothing,
        "O(N log N) FFTL adjoints scale cleanly up to 65536+ taps"),
    "remez" => SolverOrderBudget(8_193, 8_193, 16_385, nothing, nothing,
        "Auto BigFloat promotion on narrow transitions (<2e-3 rad) or stopband >140 dB"),
    "wls_qr" => SolverOrderBudget(2_049, 4_097, 8_193, nothing, nothing,
        "Householder QR (no normal equations)"),
    "convex_lp" => SolverOrderBudget(2_049, 2_049, 8_193, nothing, nothing,
        "Adaptive cosine-clustered transition grid for large N"),
    "convex_socp" => SolverOrderBudget(1_025, 1_025, 4_097, nothing, "adjoint_grad",
        "Adaptive grid; auto routes N > 1025 to complex adjoint_grad + pre-ringing penalty"),
    "milp" => SolverOrderBudget(81, 81, 255, 60.0, "convex_lp+csd_local_search",
        "HiGHS Type-I MILP (<= 61 taps interactive fast range, 81 hard auto ceiling / 41 free vars); falls back to convex_lp + csd_local_search on timeout"),
    "kyp_sdp" => SolverOrderBudget(129, 129, 320, nothing, "ContinuousBounds",
        "Explicitly supported up to 257 (warn >129); OOM guard >320 unless allow_large_order=true; ContinuousBounds certifies [0, pi] for all other solvers"),
)

struct SolverBudgetPlan
    resolved_method::String
    band::Symbol
    warnings::Vector{String}
    fallback_method::Union{Nothing, String}
    time_limit_s::Union{Nothing, Float64}
    continuous_cert_note::String
end

"""
    plan_solver_budget(workflow, requested_method, n_taps; rep_format="Q1.23", target_mode="single",
                       has_complex_or_low_delay=false, allow_large_order=false, time_limit_s=nothing) -> SolverBudgetPlan

3-band recalibrated solver selector and physical guard (`auto` / explicit with warning /
physical OOM guard unlocked by `allow_large_order=true`).
"""
function plan_solver_budget(
    workflow::AbstractString,
    requested_method::AbstractString,
    n_taps::Union{Nothing, Int};
    rep_format::AbstractString="Q1.23",
    target_mode::AbstractString="single",
    has_complex_or_low_delay::Bool=false,
    allow_large_order::Bool=false,
    time_limit_s::Union{Nothing, Real}=nothing,
)::SolverBudgetPlan
    wf = uppercase(String(workflow))
    sm = lowercase(String(requested_method))
    tm = lowercase(String(target_mode))
    rf = uppercase(String(rep_format))
    warnings = String[]
    cert_note = "ContinuousBounds.jl provides a posteriori [0, pi] certification for non-KYP solvers"

    if sm == "auto"
        chosen = if wf == "FIR_SYNTHESIS"
            if tm == "multipoint"
                "adjoint_grad"
            elseif rf == "CSD"
                (n_taps !== nothing && n_taps > 81) ? "csd_local_search" : "milp"
            elseif has_complex_or_low_delay
                (n_taps !== nothing && n_taps > 1_025) ? "adjoint_grad" : "convex_socp"
            elseif n_taps !== nothing && n_taps > 2_049
                "adjoint_grad"
            else
                "sobol_qmc"
            end
        elseif wf == "IIR_SYNTHESIS"
            "adjoint_grad"
        elseif wf == "FRACTIONAL_DELAY"
            "lp_minimax"
        elseif wf == "WARPED_FIR"
            "wls_qr"
        else
            "auto"
        end
        b = get(SOLVER_ORDER_BUDGETS, chosen, nothing)
        tl = time_limit_s === nothing ? (b === nothing ? nothing : b.default_time_limit_s) : Float64(time_limit_s)
        fb = b === nothing ? nothing : b.fallback_method
        if chosen == "adjoint_grad" && has_complex_or_low_delay && n_taps !== nothing && n_taps > 1_025
            push!(warnings, "auto routed n_taps=$n_taps (>1025) complex/low-delay FIR to adjoint_grad with pre-ringing penalty")
        elseif chosen == "csd_local_search" && rf == "CSD" && n_taps !== nothing && n_taps > 81
            push!(warnings, "auto routed CSD n_taps=$n_taps (>81) to convex_lp + csd_local_search")
        end
        return SolverBudgetPlan(chosen, :auto, warnings, fb, tl, cert_note)
    end

    b = get(SOLVER_ORDER_BUDGETS, sm, nothing)
    b === nothing && return SolverBudgetPlan(sm, :auto, warnings, nothing, time_limit_s === nothing ? nothing : Float64(time_limit_s), cert_note)
    tl = time_limit_s === nothing ? b.default_time_limit_s : Float64(time_limit_s)
    if n_taps === nothing
        return SolverBudgetPlan(sm, :auto, warnings, b.fallback_method, tl, cert_note)
    end
    if n_taps > b.explicit_max
        if allow_large_order
            push!(warnings, "solver '$sm' n_taps=$n_taps exceeds physical guard ($(b.explicit_max)), unlocked via allow_large_order=true")
            return SolverBudgetPlan(sm, :override, warnings, b.fallback_method, tl, cert_note)
        end
        throw(ArgumentError(
            "Solver '$sm' refuses n_taps=$n_taps (physical guard is $(b.explicit_max) taps; pass solver.allow_large_order=true to override, or use 'auto' / $(something(b.fallback_method, "adjoint_grad")))"
        ))
    end
    band = :auto
    if sm == "kyp_sdp" && n_taps > 257
        band = :guard_margin
        push!(warnings, "solver 'kyp_sdp' n_taps=$n_taps exceeds recommended explicit limit (257; OOM guard at 320); prefer ContinuousBounds.jl for large N")
    elseif n_taps > b.warn_above
        band = :explicit_warn
        push!(warnings, "solver '$sm' n_taps=$n_taps exceeds auto ceiling ($(b.warn_above)); running explicit budget ($(b.note))")
    end
    return SolverBudgetPlan(sm, band, warnings, b.fallback_method, tl, cert_note)
end

end # module AutoPlanner
