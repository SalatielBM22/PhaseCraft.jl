# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Memetic polish (deterministic Sobol QMC global search + local convex/IRLS refinement) of a Pareto winner.
# Included by OptimizationMOO: shares CandidateEval, _PrecomputedGrid and score_quantized_taps.

"""
    PolishResult

Outcome of `polish_pareto_winner`: `candidate` is the polished candidate when `accepted`, otherwise the
untouched input. `method` is `:linear_wls_irls`, `:minphase_convex_ow` or `:none`.
"""
struct PolishResult
    candidate::CandidateEval
    accepted::Bool
    method::Symbol
    reason::String
    erb_before_db::Float64
    erb_after_db::Float64                     # proposal's ERB error (NaN when no proposal was produced)
    schur_cohn_status::Union{Nothing, Symbol} # minimum-phase proposals only
end

const _POLISH_MODES = (:auto, :none, :linear_wls_irls, :minphase_convex_ow)

function _polish_method(cand::CandidateEval, mode::Symbol)::Symbol
    mode in _POLISH_MODES || throw(ArgumentError("mode must be one of $(_POLISH_MODES)"))
    natural = cand.phase_class == PHASE_LINEAR ? :linear_wls_irls :
        cand.phase_class in (PHASE_MINIMUM_KOLMOGOROV, PHASE_MINIMUM_DHCT) ? :minphase_convex_ow : :none
    mode in (:auto, :none) && return mode == :none ? :none : natural
    mode == natural || throw(ArgumentError("mode :$mode does not match the candidate phase class $(cand.phase_class)"))
    return mode
end

# shortcut: dense Householder QR (K = n_fft/2 + 1 rows) and the dense Clarabel LP grow as O(N^2) memory; larger winners
# are returned unpolished. Upgrade to a banded/NUFFT-based solver if contracts start polishing longer filters.
const _MAX_LINEAR_POLISH_TAPS = 2047
const _MAX_MINPHASE_POLISH_TAPS = 511

# Polish target on the full MOO grid (n_fft >= 4 n_max; ERB weight sits at low f, so never subsample): in band the metric's own curve `targ - meas`, level
# matched to the winner (the ERB metric ignores the mean offset); out of band the winner's own |H| (keeps its
# stopband/transition). Weights are relative (erb / D^2) so the linear fit approximates the dB error.
function _polish_target(cand::CandidateEval, pgrid::_PrecomputedGrid, buf::EvalWorkerBuffer)
    Hc = abs.(eval_freq_response!(buf.H_buf, buf.ws, cand.taps))
    band, w = pgrid.band_mask, pgrid.erb_weights
    off = sum(w[k] * (20log10(max(Hc[k], 1e-12)) + pgrid.meas_db[k] - pgrid.targ_db[k]) for k in eachindex(w) if band[k]) /
        sum(w[band])
    D = [band[k] ? 10.0^((pgrid.targ_db[k] - pgrid.meas_db[k] + off) / 20.0) : Hc[k] for k in eachindex(Hc)]
    return D, Hc, band, w ./ (sum(w[band]) / count(band)) # mean in-band weight = 1
end

# Headroom limit of the candidate path (synthesize_fir headroom, then gain trim): |H| <= headroom * trim
function _finish_taps(h::Vector{Float64}, spec::FIRDesignSpec, cand::CandidateEval, ws::SpectralWorkspace)::Vector{Float64}
    limit = 10.0^((-spec.eq_policy.headroom_db + min(cand.gain_trim_db, 0.0)) / 20.0)
    peak = maximum(abs, eval_freq_response!(ws.spec_buf, ws, h))
    return peak > limit ? h .* (limit / peak) : h
end

function _propose_linear(cand::CandidateEval, spec::FIRDesignSpec, pgrid::_PrecomputedGrid, buf::EvalWorkerBuffer, irls_iters::Int)
    D, Hc, band, w_in = _polish_target(cand, pgrid, buf)
    floor_mag = 1e-4 * maximum(Hc)
    w = [band[j] ? w_in[j] / D[j]^2 : 1.0 / max(D[j], floor_mag)^2 for j in eachindex(D)]
    h = synthesize_linear_wls_qr(pgrid.freqs, D, w, spec.constraints.fs_hz, cand.n_taps; irls_iters=irls_iters)
    return _finish_taps(h, spec, cand, buf.ws), nothing
end

# The ERB metric of compute_metrics_hot! evaluated on a power response (mean dB offset removed)
function _erb_of_power(R::Vector{Float64}, pgrid::_PrecomputedGrid)::Float64
    b, w = pgrid.band_mask, pgrid.erb_weights
    e = [10.0 * log10(max(R[k], 1e-24)) + pgrid.meas_db[k] - pgrid.targ_db[k] for k in eachindex(R)]
    off = sum(w[b] .* e[b]) / sum(w[b])
    return sqrt(sum(w[b] .* (e[b] .- off) .^ 2) / sum(w[b]))
end

_power_on_grid(r::Vector{Float64}, om::Vector{Float64}) =
    [r[1] + 2.0 * sum(r[l + 1] * cos(l * o) for l in 1:(length(r) - 1)) for o in om]

# Sequential convex (Gauss-Newton) descent of the dB error from the winner's own power response: each step is
# a Fejer-Riesz QP linearized at R0 inside a +-trust relative region, accepted only while the true metric falls
function _propose_minphase(cand::CandidateEval, spec::FIRDesignSpec, pgrid::_PrecomputedGrid, buf::EvalWorkerBuffer,
        time_limit_s::Float64; gn_steps::Int=4, trust::Float64=0.5)
    D, Hc, band, w_in = _polish_target(cand, pgrid, buf)
    P = D .^ 2
    p_floor = 1e-8 * maximum(P)
    om = 2π .* pgrid.freqs ./ spec.constraints.fs_hz
    w = [band[j] ? w_in[j] : 0.0 for j in eachindex(P)]
    upper = max.(Hc .^ 2, p_floor)
    R0 = copy(upper)
    best_err, best = _erb_of_power(R0, pgrid), nothing
    for _ in 1:gn_steps
        ac = design_convex_autocorr_magnitude(om, R0 .* (1.0 .- log.(R0 ./ P)), w, upper, cand.n_taps;
            scale_pow=R0, trust=trust, intersample_eps=1e-3 * p_floor, time_limit_s=time_limit_s)
        R = _power_on_grid(ac.r_lags, om)
        err = _erb_of_power(R, pgrid)
        err < best_err || break
        best_err, best, R0 = err, ac, max.(R, p_floor)
    end
    best === nothing && throw(ErrorException("no Gauss-Newton step decreased the ERB error"))
    fac = factor_minimum_phase_orchard_willson(best.p_full; certify_bits=256)
    return _finish_taps(fac.taps, spec, cand, buf.ws), fac.schur_cohn.status
end

function _polished_candidate(c::CandidateEval, taps::Vector{Float64}, taps_q::Vector{Float64}, sc)::CandidateEval
    f = copy(c.objectives)
    f[1], f[2] = sc.erb, sc.gd
    length(f) == 4 && (f[4] = sc.pre + 140.0)
    return CandidateEval(c.x, c.n_taps, c.phase_class, c.phase_alpha, c.kaiser_beta, c.beta_scale, c.hf_rolloff_db,
        c.gain_trim_db, taps, taps_q, f, sc.g, sc.feasible, sc.erb, sc.max_band, sc.gd, sc.pre, sc.tp, sc.stop,
        c.baseline_erb_rms_db, c.baseline_erb_rms_db - sc.erb)
end

"""
    polish_pareto_winner(cand, spec, pgrid; mode=:auto, buf=nothing, irls_iters=0, time_limit_s=30.0) -> PolishResult
    polish_pareto_winner(cand, spec; kwargs...) -> PolishResult

Local refinement of a MOO winner at its own `n_taps`, phase class, target shaping and gain trim:
- linear phase (`N <= 2047`): Householder-QR WLS (`synthesize_linear_wls_qr`; `irls_iters > 0` moves toward
  minimax, the default 0 matches the RMS ERB objective) with relative weights `erb / D^2`;
- minimum phase (Kolmogorov/DHCT, `N <= 511`): sequential convex Gauss-Newton on the dB error (Fejer-Riesz QPs with a trust region) (`Clarabel`, `time_limit_s`) +
  Olivier-Barnard/Orchard-Willson factorization + 256-bit Schur-Cohn certification.
Both fit the metric's own curve `targ - meas` in band and cap/keep the winner's response out of band.
The proposal is headroom-limited, gain-trimmed, quantized to `spec.constraints.quantization` and scored with
the MOO's own `score_quantized_taps`. It is accepted only if every hard constraint holds (`g_i <= 0`), the ERB
error strictly decreases and (minimum phase) Schur-Cohn certifies strict minimum phase; any failure or solver
timeout returns the input candidate unchanged, so the result is never worse.
"""
function polish_pareto_winner(
    cand::CandidateEval,
    spec::FIRDesignSpec,
    pgrid::_PrecomputedGrid;
    mode::Symbol=:auto,
    buf::Union{Nothing, EvalWorkerBuffer}=nothing,
    irls_iters::Int=0,
    time_limit_s::Float64=30.0,
)::PolishResult
    method = _polish_method(cand, mode)
    keep(reason, erb_after=NaN, sc=nothing) = PolishResult(cand, false, method, reason, cand.erb_rms_err_db, erb_after, sc)
    method == :none && return keep("no local polisher for phase class $(cand.phase_class)")
    cand.n_taps <= (method == :linear_wls_irls ? _MAX_LINEAR_POLISH_TAPS : _MAX_MINPHASE_POLISH_TAPS) ||
        return keep("n_taps = $(cand.n_taps) exceeds the dense $(method) polish ceiling")
    n_fft = 2 * (length(pgrid.freqs) - 1)
    b = buf === nothing ? EvalWorkerBuffer(n_fft, 4 * n_fft) : buf
    b.ws.n_fft == n_fft || throw(ArgumentError("buf.ws.n_fft must match the evaluation grid ($n_fft)"))
    taps, sc_status = try
        method == :linear_wls_irls ? _propose_linear(cand, spec, pgrid, b, irls_iters) :
            _propose_minphase(cand, spec, pgrid, b, time_limit_s)
    catch err
        return keep("polisher failed: " * first(sprint(showerror, err), 200))
    end
    (sc_status === nothing || sc_status == :strictly_minimum_phase) ||
        return keep("Schur-Cohn did not certify strict minimum phase ($sc_status)", NaN, sc_status)
    taps_q = quantize_taps(taps, spec.constraints.quantization)
    score = score_quantized_taps(taps_q, spec, b, pgrid)
    score.feasible || return keep("proposal violates a hard constraint (g = $(round.(score.g; digits=4)))", score.erb, sc_status)
    score.erb < cand.erb_rms_err_db || return keep("proposal does not improve the ERB error", score.erb, sc_status)
    return PolishResult(_polished_candidate(cand, taps, taps_q, score), true, method, "accepted",
        cand.erb_rms_err_db, score.erb, sc_status)
end

polish_pareto_winner(cand::CandidateEval, spec::FIRDesignSpec; kwargs...)::PolishResult =
    polish_pareto_winner(cand, spec, _build_eval_grid(spec, max(2048, next_pow2(4 * spec.constraints.n_max))); kwargs...)
