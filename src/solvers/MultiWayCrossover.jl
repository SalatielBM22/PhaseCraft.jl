# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
module MultiWayCrossover

using LinearAlgebra
using ..SpectralFFTL: SpectralWorkspace, next_pow2, eval_freq_response!, irfft!, unwrap_phase!, group_delay_samples!
using ..WindowCatalog: build_window
using ..Synthesis: minphase_response
using ..ParametricEQ: ParametricEQBand, eval_eq_bank_response
using ..ParametricPhaseEQ: ParametricPhaseBand, eval_phase_bank_response
using ..CrossoversAndPhase: CrossoverSpec, LinkwitzTransformSpec, eval_crossover_response, eval_linkwitz_transform
using ..FixedPoint: QFormatSpec, compute_l1_acc_bits, estimate_dsp_slices
using ..OracleBMOA: BMOAAuditSummary, run_bmoa_audit
using ..RealizationAnalysis: RealizationDataset, analyze_realization
using ..ManifestV0Exporter: ParhiScheduleSpec, ParhiFoldedEdge, SiliconResourceBudget, ManifestBankSpec,
    OracleProvenanceSpec, quantize_taps_to_int64, build_manifest_v0
using ..Contracts: IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_TXT_ASCII
using ..ExportGate: export_impulse_bundle, ImpulseExportReceipt

export CrossoverWaySpec,
    MultiWayCrossoverSpec,
    CompiledWay,
    AcousticSumAudit,
    MultiWayCrossoverResult,
    compile_multiway_crossover,
    multiway_to_manifest_v0,
    export_multiway_impulses

"""Per-driver specification inside a coordinated 2-, 3-, or 4-way crossover."""
struct CrossoverWaySpec
    name::String
    gain_db::Float64
    acoustic_delay_ms::Float64
    polarity_invert::Bool
    eq_bands::Vector{ParametricEQBand}
    phase_bands::Vector{ParametricPhaseBand}
    linkwitz_transforms::Vector{LinkwitzTransformSpec}

    function CrossoverWaySpec(
        name::AbstractString;
        gain_db::Real=0.0,
        acoustic_delay_ms::Real=0.0,
        polarity_invert::Bool=false,
        eq_bands::AbstractVector{ParametricEQBand}=ParametricEQBand[],
        phase_bands::AbstractVector{ParametricPhaseBand}=ParametricPhaseBand[],
        linkwitz_transforms::AbstractVector{LinkwitzTransformSpec}=LinkwitzTransformSpec[],
    )
        !isempty(strip(String(name))) || throw(ArgumentError("CrossoverWaySpec name cannot be empty"))
        g, d = Float64(gain_db), Float64(acoustic_delay_ms)
        (isfinite(g) && isfinite(d) && d >= 0.0) ||
            throw(ArgumentError("gain_db must be finite and acoustic_delay_ms finite >= 0"))
        return new(String(name), g, d, polarity_invert,
            Vector{ParametricEQBand}(eq_bands), Vector{ParametricPhaseBand}(phase_bands),
            Vector{LinkwitzTransformSpec}(linkwitz_transforms))
    end
end

"""Coordinated 2-, 3-, or 4-way loudspeaker crossover specification."""
struct MultiWayCrossoverSpec
    name::String
    fs_hz::Float64
    n_taps::Int
    n_fft::Int
    crossover_freqs_hz::Vector{Float64}
    family::Symbol
    order::Int
    phase_mode::Symbol
    ways::Vector{CrossoverWaySpec}
    synthesis_method::Symbol
    window_kind::Symbol
    window_beta::Float64
    window_alpha::Float64
    quantization::QFormatSpec
    band_low_hz::Float64
    band_high_hz::Float64
    hk_ratio::Float64
    hk_atten_db::Float64
    seed::UInt64

    function MultiWayCrossoverSpec(
        name::AbstractString;
        fs_hz::Real=48_000.0,
        n_taps::Int=1025,
        n_fft::Int=0,
        crossover_freqs_hz::AbstractVector{<:Real},
        family::Symbol=:linkwitz_riley,
        order::Int=4,
        phase_mode::Symbol=:linear,
        ways::AbstractVector{CrossoverWaySpec},
        synthesis_method::Symbol=:windowed,
        window_kind::Symbol=:tukey,
        window_beta::Real=6.5,
        window_alpha::Real=0.25,
        quantization::QFormatSpec=QFormatSpec(1, 23),
        band_low_hz::Real=20.0,
        band_high_hz::Union{Nothing, Real}=nothing,
        hk_ratio::Real=1.5,
        hk_atten_db::Real=-6.0,
        seed::UInt64=UInt64(20260401),
    )
        fs = Float64(fs_hz)
        (isfinite(fs) && fs > 0.0 && n_taps >= 7) || throw(ArgumentError("need finite fs_hz > 0 and n_taps >= 7"))
        K = length(ways)
        (2 <= K <= 4) || throw(ArgumentError("MultiWayCrossover supports 2, 3, or 4 ways, got $K"))
        fcs = Float64[Float64(v) for v in crossover_freqs_hz]
        length(fcs) == K - 1 || throw(ArgumentError("need $(K - 1) crossover_freqs_hz for $K ways"))
        all(isfinite, fcs) && all(>(0.0), fcs) && fcs[end] < 0.49 * fs && all(i -> fcs[i] < fcs[i + 1], 1:(length(fcs) - 1)) ||
            throw(ArgumentError("crossover_freqs_hz must be finite, strictly ascending, inside (0, 0.49*fs)"))
        synthesis_method in (:windowed,) || throw(ArgumentError("Unsupported multiway synthesis_method :$synthesis_method"))
        # Validate crossover family/order/phase_mode via CrossoverSpec
        CrossoverSpec(family, :low_pass, order, fcs[1]; phase_mode=phase_mode, hk_ratio=hk_ratio, hk_atten_db=hk_atten_db)
        blo = Float64(band_low_hz)
        bhi = band_high_hz === nothing ? min(20_000.0, 0.45 * fs) : min(Float64(band_high_hz), 0.49 * fs)
        (isfinite(blo) && isfinite(bhi) && 0.0 < blo < bhi) || throw(ArgumentError("invalid band [$blo, $bhi]"))
        m_fft = n_fft > 0 ? next_pow2(max(n_fft, 4 * n_taps)) : next_pow2(max(8 * n_taps, 4096))
        return new(String(name), fs, n_taps, m_fft, fcs, family, order, phase_mode,
            Vector{CrossoverWaySpec}(ways), synthesis_method, window_kind,
            Float64(window_beta), Float64(window_alpha), quantization, blo, bhi,
            Float64(hk_ratio), Float64(hk_atten_db), seed)
    end
end

"""Compiled and audited realization for a single driver way."""
struct CompiledWay
    spec::CrossoverWaySpec
    way_index::Int
    applied_delay_ms::Float64
    auto_polarity_sign::Int
    H_target::Vector{ComplexF64}
    taps_f64::Vector{Float64}
    taps_q::Vector{Float64}
    taps_int::Vector{Int64}
    analysis::RealizationDataset
    bmoa::BMOAAuditSummary
end

"""Acoustic summation audit computed strictly on the quantized taps of all ways."""
struct AcousticSumAudit
    freqs_hz::Vector{Float64}
    H_sum_q::Vector{ComplexF64}
    sum_mag_db::Vector{Float64}
    sum_phase_rad::Vector{Float64}
    sum_gd_ms::Vector{Float64}
    max_sum_ripple_db::Float64
    rms_sum_err_db::Float64
    max_sum_gd_spread_ms::Float64
    shared_delay_samples::Float64
    is_allpass_sum::Bool
    passband_null_detected::Bool
end

"""Complete multi-way crossover compilation result."""
struct MultiWayCrossoverResult
    spec::MultiWayCrossoverSpec
    ways::Vector{CompiledWay}
    sum_audit::AcousticSumAudit
    freqs_hz::Vector{Float64}
end

function _sanitize_bank_id(name::AbstractString, idx::Int)::String
    s = lowercase(replace(String(name), r"[^a-zA-Z0-9_]+" => "_"))
    s = strip(s, '_')
    (isempty(s) || !('a' <= s[1] <= 'z')) && (s = "way_$(idx)_" * s)
    return length(s) <= 32 ? s : s[1:32]
end

"""
    compile_multiway_crossover(spec::MultiWayCrossoverSpec) -> MultiWayCrossoverResult

Synthesize coordinated FIR filters for 2, 3, or 4 ways with exact all-pass tree compensation
(D'Appolito) for `:minimum` Linkwitz-Riley (Linkwitz, 1976; including automatic odd-`m` polarity inversion
for LR2/LR6/LR10), shared causal delay with fractional acoustic-delay alignment (none when every block is
`:minimum` and no way needs alignment: the crossovers are then bilinear filters starting at `n = 0`), per-way
`RealizationDataset` + `BigFloat(256)` BMOA audits, and quantized `AcousticSumAudit`.
"""
function compile_multiway_crossover(spec::MultiWayCrossoverSpec)::MultiWayCrossoverResult
    K = length(spec.ways)
    ws = SpectralWorkspace(spec.n_fft)
    freqs = Float64[(k - 1) * spec.fs_hz / spec.n_fft for k in 1:(ws.n_rfft)]
    nf = length(freqs)

    # All-minimum-phase trees with no alignment delay are causal from n = 0. Anything linear-phase, all-pass or
    # time-aligned keeps the shared (N-1)/2 delay.
    min_phase = spec.phase_mode == :minimum && allequal(w.acoustic_delay_ms for w in spec.ways) &&
        all(w -> !any(b -> b.enabled, w.phase_bands) && all(b -> !b.enabled || b.phase_mode == :minimum, w.eq_bands) &&
            all(lt -> lt.phase_mode == :minimum, w.linkwitz_transforms), spec.ways)
    causal(H) = min_phase ? minphase_response(H, ws) : H
    bilinear_fs_hz = min_phase ? spec.fs_hz : nothing

    # Evaluate LP / HP pair at each split frequency fc_k
    H_lp = Vector{Vector{ComplexF64}}(undef, K - 1)
    H_hp = Vector{Vector{ComplexF64}}(undef, K - 1)
    A_ap = Vector{Vector{ComplexF64}}(undef, K - 1)
    s_pol = ones(Int, K - 1)
    for j in 1:(K - 1)
        xo_lp = CrossoverSpec(spec.family, :low_pass, spec.order, spec.crossover_freqs_hz[j];
            phase_mode=spec.phase_mode, hk_ratio=spec.hk_ratio, hk_atten_db=spec.hk_atten_db)
        xo_hp = CrossoverSpec(spec.family, :high_pass, spec.order, spec.crossover_freqs_hz[j];
            phase_mode=spec.phase_mode, hk_ratio=spec.hk_ratio, hk_atten_db=spec.hk_atten_db)
        H_lp[j] = eval_crossover_response(xo_lp, freqs; bilinear_fs_hz=bilinear_fs_hz)
        H_hp[j] = eval_crossover_response(xo_hp, freqs; bilinear_fs_hz=bilinear_fs_hz)
        # For minimum-phase Linkwitz-Riley order 2m: odd m (LR2, LR6, LR10) requires s = -1 for exact all-pass sum
        if spec.phase_mode == :minimum && spec.family == :linkwitz_riley && isodd(spec.order >> 1)
            s_pol[j] = -1
        end
        A_ap[j] = H_lp[j] .+ Float64(s_pol[j]) .* H_hp[j]
    end

    # Exact D'Appolito telescoping all-pass tree (also exact unity sum for linear-phase families where A_j == 1)
    # A causal response is tapered by the right half of the window only
    win = min_phase ?
        build_window(spec.window_kind, 2 * spec.n_taps - 1; beta=spec.window_beta, alpha=spec.window_alpha)[spec.n_taps:end] :
        build_window(spec.window_kind, spec.n_taps; beta=spec.window_beta, alpha=spec.window_alpha)
    d_shared = min_phase ? 0.0 : 0.5 * (spec.n_taps - 1)
    max_d_ms = maximum(w.acoustic_delay_ms for w in spec.ways)
    compiled = Vector{CompiledWay}(undef, K)
    H_ways_q = Vector{Vector{ComplexF64}}(undef, K)

    for w_idx in 1:K
        wspec = spec.ways[w_idx]
        Hw = fill(one(ComplexF64), nf)
        auto_sign = 1
        for r in 1:(w_idx - 1)
            Hw .*= Float64(s_pol[r]) .* H_hp[r]
            auto_sign *= s_pol[r]
        end
        if w_idx < K
            Hw .*= H_lp[w_idx]
            for j in (w_idx + 1):(K - 1)
                Hw .*= A_ap[j]
            end
        end
        wspec.polarity_invert && (Hw .*= -1.0)
        wspec.gain_db != 0.0 && (Hw .*= 10.0^(wspec.gain_db / 20.0))
        !isempty(wspec.eq_bands) && (Hw .*= causal(eval_eq_bank_response(wspec.eq_bands, freqs, ws)))
        !isempty(wspec.phase_bands) && (Hw .*= eval_phase_bank_response(wspec.phase_bands, freqs))
        for lt in wspec.linkwitz_transforms
            Hw .*= causal(eval_linkwitz_transform(lt, freqs))
        end

        delta_d_ms = max_d_ms - wspec.acoustic_delay_ms
        total_delay_samp = d_shared + delta_d_ms * spec.fs_hz / 1000.0
        H_causal = ComplexF64[Hw[k] * cis(-2.0 * π * freqs[k] / spec.fs_hz * total_delay_samp) for k in 1:nf]
        H_causal[1] = ComplexF64(real(H_causal[1]), 0.0)
        H_causal[end] = ComplexF64(real(H_causal[end]), 0.0)
        h_full = irfft!(Vector{Float64}(undef, spec.n_fft), ws, H_causal)
        taps_f64 = Float64[h_full[i] * win[i] for i in 1:(spec.n_taps)]

        taps_int = quantize_taps_to_int64(taps_f64, spec.quantization)
        taps_q = Float64.(taps_int) ./ exp2(spec.quantization.frac_bits)
        H_ways_q[w_idx] = copy(eval_freq_response!(Vector{ComplexF64}(undef, nf), ws, taps_q))
        an = analyze_realization(taps_q, spec.fs_hz; name="$(spec.name)_$(wspec.name)",
            topology=taps_int == reverse(taps_int) ? "FIR_SYMMETRIC_FOLDED" : "FIR_TRANSPOSED",
            n_fft=spec.n_fft, band_low_hz=spec.band_low_hz, band_high_hz=spec.band_high_hz, max_root_order=128)
        bmoa = run_bmoa_audit(taps_q; n_samples=max(128, spec.n_taps + 128), bits=256)
        compiled[w_idx] = CompiledWay(wspec, w_idx, delta_d_ms, auto_sign, Hw, taps_f64, taps_q, taps_int, an, bmoa)
    end

    # Acoustic summation strictly on quantized taps (adding physical driver delay back at listening point)
    H_sum = zeros(ComplexF64, nf)
    all_zero_delay = all(w -> w.acoustic_delay_ms == 0.0, spec.ways)
    if all_zero_delay
        h_sum_q = zeros(Float64, spec.n_taps)
        for cw in compiled; h_sum_q .+= cw.taps_q; end
        eval_freq_response!(H_sum, ws, h_sum_q)
        gd_ms = group_delay_samples!(Vector{Float64}(undef, nf), ws, h_sum_q) .* (1000.0 / spec.fs_hz)
    else
        for w_idx in 1:K
            d_s = spec.ways[w_idx].acoustic_delay_ms / 1000.0
            @inbounds for k in 1:nf
                H_sum[k] += H_ways_q[w_idx][k] * cis(-2.0 * π * freqs[k] * d_s)
            end
        end
        ph_tmp = unwrap_phase!(Vector{Float64}(undef, nf), H_sum)
        df = spec.fs_hz / spec.n_fft
        gd_ms = zeros(Float64, nf)
        @inbounds for k in 2:(nf - 1)
            gd_ms[k] = -(ph_tmp[k + 1] - ph_tmp[k - 1]) / (4.0 * π * df) * 1000.0
        end
        gd_ms[1] = gd_ms[2]; gd_ms[end] = gd_ms[end - 1]
    end

    sum_mag_db = Float64[20.0 * log10(max(abs(H_sum[k]), 1e-12)) for k in 1:nf]
    sum_ph = unwrap_phase!(Vector{Float64}(undef, nf), H_sum)
    inb = findall(f -> spec.band_low_hz <= f <= spec.band_high_hz, freqs)
    max_rip = isempty(inb) ? 0.0 : maximum(abs.(sum_mag_db[inb]))
    rms_err = isempty(inb) ? 0.0 : sqrt(sum(abs2, sum_mag_db[inb]) / length(inb))
    gd_spread = isempty(inb) ? 0.0 : (maximum(gd_ms[inb]) - minimum(gd_ms[inb]))
    audit = AcousticSumAudit(
        freqs, H_sum, sum_mag_db, sum_ph, gd_ms, max_rip, rms_err, gd_spread,
        d_shared + max_d_ms * spec.fs_hz / 1000.0, max_rip < 0.5, !isempty(inb) && minimum(sum_mag_db[inb]) < -3.0,
    )
    return MultiWayCrossoverResult(spec, compiled, audit, freqs)
end

"""
    multiway_to_manifest_v0(res; manifest_id, project_scope="SHARED", ...) -> Dict{String, Any}

Emit a single verified `v0.1.0` manifest containing one named coefficient bank per crossover way.
"""
function multiway_to_manifest_v0(
    res::MultiWayCrossoverResult;
    manifest_id::AbstractString="$(res.spec.name)_v0",
    project_scope::AbstractString="SHARED",
    input_format::QFormatSpec=QFormatSpec(1, 23),
    output_format::QFormatSpec=QFormatSpec(1, 23),
    fabric_clock_hz::Int=98_304_000,
    silicon_families::Vector{String}=String["XC7A50T"],
)
    q_c = res.spec.quantization
    banks = ManifestBankSpec[
        ManifestBankSpec(_sanitize_bank_id(cw.spec.name, cw.way_index),
            cw.taps_int == reverse(cw.taps_int) ? "EVEN_SYMMETRIC" : "NONE", cw.taps_int)
        for cw in res.ways
    ]
    fold = all(b.symmetry == "EVEN_SYMMETRIC" for b in banks)
    max_l1 = maximum(sum(abs(BigInt(t)) for t in b.taps_int; init=BigInt(0)) for b in banks)
    acc_frac = input_format.frac_bits + q_c.frac_bits
    q_acc = QFormatSpec(max(6, compute_l1_acc_bits(input_format.total_bits, max_l1) - acc_frac + 1), acc_frac)
    n_mult = sum(count(!=(0), fold ? b.taps_int[1:cld(length(b.taps_int), 2)] : b.taps_int) for b in banks)
    budgets = [SiliconResourceBudget(f, estimate_dsp_slices(f, input_format.total_bits + (fold ? 1 : 0), q_c.total_bits, n_mult), 0)
        for f in silicon_families]
    parhi = ParhiScheduleSpec("UNFOLDED_PARALLEL", 1, 1, nothing, 2, fold, false, ParhiFoldedEdge[], budgets)
    ulps = maximum(max(cw.bmoa.worst_direct_ulps, cw.bmoa.worst_fma_ulps) for cw in res.ways)
    # Frozen v0.1.0 schema enum mapping (see spec/README.md); realized via windowed D'Appolito tree.
    prov = OracleProvenanceSpec(
        "JULIA_BIGFLOAT", "PhaseCraft 0.1.0", 256, "HOUSEHOLDER_QR_WLS", "ROUND_HALF_TO_EVEN",
        max(8, res.spec.n_fft ÷ res.spec.n_taps), Int(res.spec.seed),
        res.sum_audit.max_sum_ripple_db, 0.0, nothing, ulps, nothing,
    )
    fs_int = round(Int, res.spec.fs_hz)
    return build_manifest_v0(
        manifest_id=String(manifest_id), project_scope=String(project_scope), provenance=prov,
        topology=fold ? "FIR_SYMMETRIC_FOLDED" : "FIR_TRANSPOSED",
        input_sample_rate_hz=fs_int, output_sample_rate_hz=fs_int, fabric_clock_hz=fabric_clock_hz,
        input_format=input_format, coeff_format=q_c, accumulator_format=q_acc, output_format=output_format,
        rounding_mode="CONVERGENT_HALF_TO_EVEN", overflow_policy="SYMMETRIC_SATURATE",
        parhi_schedule=parhi, banks=banks,
    )
end

"""
    export_multiway_impulses(res, out_dir; stem=res.spec.name, formats=(IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_TXT_ASCII))

Export time-synchronized impulse-response files for every way (`<stem>_<way.name>.*`) gated through the verified multi-bank manifest.
"""
function export_multiway_impulses(
    res::MultiWayCrossoverResult,
    out_dir::AbstractString;
    stem::AbstractString=res.spec.name,
    formats=(IMPULSE_WAV_F32, IMPULSE_WAV_F64, IMPULSE_TXT_ASCII),
    manifest::Union{Nothing, AbstractDict}=nothing,
)::Vector{ImpulseExportReceipt}
    mkpath(out_dir)
    m = manifest === nothing ? multiway_to_manifest_v0(res) : manifest
    return ImpulseExportReceipt[
        export_impulse_bundle(m, out_dir, "$(stem)_$(cw.spec.name)"; bank_index=cw.way_index, formats=formats)
        for cw in res.ways
    ]
end

end # module MultiWayCrossover
