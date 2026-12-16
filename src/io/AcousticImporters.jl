# SPDX-License-Identifier: MPL-2.0
module AcousticImporters

using ..Spec: FrequencyResponse, load_fr_csv
using ..Contracts: NumericalValidity, NUM_VALID, NUM_FLOOR

export MeasurementRecord,
    ImportedFilterBand,
    REWFilterBank,
    active_filters,
    load_rew_measurement,
    load_opensoundmeter_measurement,
    load_frd_measurement,
    load_measurement_auto,
    coherence_to_operator_c_support,
    load_rew_filters

struct MeasurementRecord
    response::FrequencyResponse
    coherence::Union{Nothing, Vector{Float64}}
    source_format::Symbol
    phase_unit_original::Symbol
    metadata::Dict{String, String}
end

struct ImportedFilterBand
    index::Int
    enabled::Bool
    kind::Symbol
    fc_hz::Float64
    gain_db::Float64
    q::Float64
    slope_db_oct::Union{Nothing, Float64}
end

struct REWFilterBank
    preamp_db::Float64
    filters::Vector{ImportedFilterBand}
    source_notes::Vector{String}
end

active_filters(bank::REWFilterBank)::Vector{ImportedFilterBand} =
    ImportedFilterBand[f for f in bank.filters if f.enabled]

function _is_comment_line(s::AbstractString, prefixes::Tuple{Vararg{String}})::Bool
    for p in prefixes
        startswith(s, p) && return true
    end
    return false
end

function _parse_measurement_table(
    path::AbstractString;
    comment_prefixes::Tuple{Vararg{String}}=("*", "#", ";", "//"),
    min_cols::Int=2,
    max_cols::Int=4,
)::Tuple{Vector{Vector{Float64}}, Dict{String, String}}
    isfile(path) || throw(ArgumentError("Measurement file not found: $path"))
    rows = Vector{Vector{Float64}}()
    meta = Dict{String, String}()
    note_idx = 0

    for raw_line in eachline(path)
        s = strip(raw_line)
        isempty(s) && continue
        if _is_comment_line(s, comment_prefixes)
            cleaned = strip(lstrip(s, ['*', '#', ';', '/']))
            if !isempty(cleaned)
                m = match(r"^([^:]{1,48}):\s*(.+)$", cleaned)
                if m !== nothing
                    meta[strip(m.captures[1])] = strip(m.captures[2])
                else
                    note_idx += 1
                    meta["header_$(note_idx)"] = cleaned
                end
            end
            continue
        end
        toks = split(replace(s, ',' => ' ', '\t' => ' '))
        length(toks) < min_cols && continue
        ncols = min(length(toks), max_cols)
        parsed = Vector{Float64}(undef, ncols)
        ok = true
        for j in 1:ncols
            v = tryparse(Float64, toks[j])
            if v === nothing || !isfinite(v)
                ok = false
                break
            end
            parsed[j] = v
        end
        ok && push!(rows, parsed)
    end

    length(rows) >= 2 || throw(ArgumentError("Measurement file '$path' has fewer than 2 valid numeric rows"))
    sort!(rows; by=r -> r[1])

    # Deduplicate strictly non-increasing frequency samples (keep latest finite entry)
    dedup = Vector{Vector{Float64}}()
    for r in rows
        r[1] <= 0.0 && continue
        if !isempty(dedup) && r[1] <= dedup[end][1]
            dedup[end] = r
        else
            push!(dedup, r)
        end
    end
    length(dedup) >= 2 || throw(ArgumentError("Measurement file '$path' has fewer than 2 positive-frequency rows"))
    return dedup, meta
end

"""
    load_rew_measurement(path::AbstractString) -> MeasurementRecord

Parse a Room EQ Wizard (REW) text export (`*` comments, whitespace/tab/comma columns
`Freq(Hz) SPL(dB) [Phase(deg)]`), converting phase degrees to radians.
"""
function load_rew_measurement(path::AbstractString)::MeasurementRecord
    rows, meta = _parse_measurement_table(path; comment_prefixes=("*", "#"), min_cols=2, max_cols=3)
    freqs = Float64[r[1] for r in rows]
    mags = Float64[r[2] for r in rows]
    has_phase = all(r -> length(r) >= 3, rows)
    phases = has_phase ? Float64[r[3] * (π / 180.0) for r in rows] : nothing
    return MeasurementRecord(
        FrequencyResponse(freqs, mags, phases),
        nothing,
        :rew,
        has_phase ? :deg : :none,
        meta,
    )
end

"""
    load_opensoundmeter_measurement(path::AbstractString) -> MeasurementRecord

Parse a 4-column OpenSoundMeter (OSM) export (`Freq(Hz) Magnitude(dB) Phase(deg) Coherence`),
converting phase degrees to radians and validating coherence in `[0, 1]`.
"""
function load_opensoundmeter_measurement(path::AbstractString)::MeasurementRecord
    rows, meta = _parse_measurement_table(path; comment_prefixes=("#", "*", ";"), min_cols=4, max_cols=4)
    freqs = Float64[r[1] for r in rows]
    mags = Float64[r[2] for r in rows]
    phases = Float64[r[3] * (π / 180.0) for r in rows]
    cohs = Float64[r[4] for r in rows]
    for (i, c) in enumerate(cohs)
        0.0 <= c <= 1.0 || throw(ArgumentError("OpenSoundMeter coherence[$i]=$c outside [0, 1] in '$path'"))
    end
    return MeasurementRecord(
        FrequencyResponse(freqs, mags, phases),
        cohs,
        :opensoundmeter,
        :deg,
        meta,
    )
end

"""
    load_frd_measurement(path::AbstractString) -> MeasurementRecord

Parse a classic `.frd` acoustic response file (`Freq Mag [Phase(deg)]`), converting degrees to radians.
"""
function load_frd_measurement(path::AbstractString)::MeasurementRecord
    rows, meta = _parse_measurement_table(path; comment_prefixes=("*", "#", ";", "//"), min_cols=2, max_cols=3)
    freqs = Float64[r[1] for r in rows]
    mags = Float64[r[2] for r in rows]
    has_phase = all(r -> length(r) >= 3, rows)
    phases = has_phase ? Float64[r[3] * (π / 180.0) for r in rows] : nothing
    return MeasurementRecord(
        FrequencyResponse(freqs, mags, phases),
        nothing,
        :frd,
        has_phase ? :deg : :none,
        meta,
    )
end

"""
    load_measurement_auto(path::AbstractString) -> MeasurementRecord

Auto-detect acoustic measurement format (`:opensoundmeter`, `:rew`, `:frd`, or `:csv`).
"""
function load_measurement_auto(path::AbstractString)::MeasurementRecord
    isfile(path) || throw(ArgumentError("Measurement file not found: $path"))
    has_rew_marker = false
    sample_4col = Float64[]
    n_numeric_checked = 0
    all_4col = true

    for raw_line in eachline(path)
        s = strip(raw_line)
        isempty(s) && continue
        if startswith(s, "*") || occursin("REW", uppercase(s)) || occursin("ROOM EQ WIZARD", uppercase(s))
            has_rew_marker = true
            continue
        end
        _is_comment_line(s, ("#", ";", "//")) && continue
        toks = split(replace(s, ',' => ' ', '\t' => ' '))
        length(toks) < 2 && continue
        v1 = tryparse(Float64, toks[1])
        v2 = tryparse(Float64, toks[2])
        (v1 === nothing || v2 === nothing) && continue
        n_numeric_checked += 1
        if length(toks) >= 4
            v4 = tryparse(Float64, toks[4])
            if v4 !== nothing && isfinite(v4)
                push!(sample_4col, v4)
            else
                all_4col = false
            end
        else
            all_4col = false
        end
        n_numeric_checked >= 12 && break
    end

    if n_numeric_checked >= 2 && all_4col && !isempty(sample_4col) && all(c -> 0.0 <= c <= 1.0, sample_4col)
        return load_opensoundmeter_measurement(path)
    elseif has_rew_marker
        return load_rew_measurement(path)
    elseif endswith(lowercase(path), ".frd")
        return load_frd_measurement(path)
    else
        fr = load_fr_csv(path)
        return MeasurementRecord(fr, nothing, :csv, fr.phase_rad === nothing ? :none : :rad, Dict{String, String}())
    end
end

"""
    coherence_to_operator_c_support(meas, target_freqs_hz; min_coherence=0.80, transition_width=0.10)
        -> (support::Vector{Float64}, validity::Vector{NumericalValidity})

Bridge OpenSoundMeter coherence directly into `OperatorC` (`PhaseEvidenceItem`): interpolates
coherence over `target_freqs_hz`, applies a raised-cosine taper across
`[min_coherence - transition_width, min_coherence]`, and marks bins below the floor as `NUM_FLOOR`.
"""
function coherence_to_operator_c_support(
    meas::MeasurementRecord,
    target_freqs_hz::AbstractVector{Float64};
    min_coherence::Float64=0.80,
    transition_width::Float64=0.10,
)::Tuple{Vector{Float64}, Vector{NumericalValidity}}
    0.0 < min_coherence <= 1.0 || throw(ArgumentError("min_coherence must lie in (0, 1]"))
    0.0 < transition_width <= min_coherence ||
        throw(ArgumentError("transition_width must lie in (0, min_coherence]"))

    n = length(target_freqs_hz)
    if meas.coherence === nothing
        return ones(Float64, n), fill(NUM_VALID, n)
    end

    fx = meas.response.freqs_hz
    cx = meas.coherence
    c_lo = max(0.0, min_coherence - transition_width)
    supp = Vector{Float64}(undef, n)
    val = Vector{NumericalValidity}(undef, n)
    m = length(fx)

    @inbounds for i in 1:n
        f = target_freqs_hz[i]
        coh = if f <= fx[1]
            cx[1]
        elseif f >= fx[m]
            cx[m]
        else
            k = clamp(searchsortedlast(fx, f), 1, m - 1)
            t = (f - fx[k]) / max(fx[k + 1] - fx[k], 1e-30)
            cx[k] + t * (cx[k + 1] - cx[k])
        end
        coh = clamp(coh, 0.0, 1.0)
        if coh <= c_lo
            supp[i] = 0.0
            val[i] = NUM_FLOOR
        elseif coh >= min_coherence
            supp[i] = 1.0
            val[i] = NUM_VALID
        else
            u = (coh - c_lo) / (min_coherence - c_lo)
            supp[i] = 0.5 * (1.0 - cos(π * u))
            val[i] = NUM_VALID
        end
    end
    return supp, val
end

function _extract_rew_param(line::AbstractString, pat::Regex)::Union{Nothing, Float64}
    m = match(pat, line)
    m === nothing && return nothing
    return tryparse(Float64, m.captures[1])
end

"""
    load_rew_filters(path::AbstractString) -> REWFilterBank

Parse REW AutoEQ / Generic / EqualizerAPO filter export files (`Preamp:` + `Filter N: ON/OFF ...`),
supporting `PK`, `LS`/`LSC`/`LS 6dB`/`LS 12dB`, `HS`/`HSC`/`HS 6dB`/`HS 12dB`, `LP`/`LPQ`,
`HP`/`HPQ`, `NO`, `AP`, and `None`. Rejects malformed `ON` lines with descriptive `ArgumentError`.
"""
function load_rew_filters(path::AbstractString)::REWFilterBank
    isfile(path) || throw(ArgumentError("REW filter file not found: $path"))
    preamp_db = 0.0
    filters = ImportedFilterBand[]
    notes = String[]
    inv_sqrt2 = 1.0 / sqrt(2.0)

    for (lno, raw_line) in enumerate(eachline(path))
        s = strip(raw_line)
        isempty(s) && continue
        if startswith(s, "*") || startswith(s, "#")
            push!(notes, s)
            continue
        end

        mp = match(r"^Preamp\s*:\s*([+-]?\d+(?:\.\d+)?)\s*dB"i, s)
        if mp !== nothing
            preamp_db = parse(Float64, mp.captures[1])
            continue
        end

        mf = match(r"^Filter\s+(\d+)\s*:\s*(ON|OFF)\s+(.*)$"i, s)
        mf === nothing && continue

        idx = parse(Int, mf.captures[1])
        is_on = uppercase(mf.captures[2]) == "ON"
        rest = strip(mf.captures[3])

        if !is_on || uppercase(rest) == "NONE" || startswith(uppercase(rest), "NONE ")
            push!(filters, ImportedFilterBand(idx, false, :peaking, 1000.0, 0.0, inv_sqrt2, nothing))
            continue
        end

        # Match filter type token (including 2-token "LS 6dB", "LS 12dB", "HS 6dB", "HS 12dB")
        mt = match(r"^(LS\s+6dB|LS\s+12dB|HS\s+6dB|HS\s+12dB|LSC|HSC|LPQ|HPQ|PK|LS|HS|LP|HP|NO|AP)(?:\s|$)"i, rest)
        mt === nothing && throw(ArgumentError("Line $lno: unrecognized REW filter type in '$s'"))
        code = replace(uppercase(mt.captures[1]), r"\s+" => " ")

        fc = _extract_rew_param(rest, r"\bFc\s+([+-]?\d+(?:\.\d+)?)\s*Hz"i)
        gain = _extract_rew_param(rest, r"\bGain\s+([+-]?\d+(?:\.\d+)?)\s*dB"i)
        qv = _extract_rew_param(rest, r"\bQ\s+([+-]?\d+(?:\.\d+)?)"i)

        (fc === nothing || fc <= 0.0) &&
            throw(ArgumentError("Line $lno: missing or non-positive Fc in active REW filter '$s'"))

        kind, slope, need_gain, default_q = if code == "PK"
            (:peaking, nothing, true, inv_sqrt2)
        elseif code in ("LS", "LSC")
            (:low_shelf, nothing, true, inv_sqrt2)
        elseif code == "LS 6DB"
            (:low_shelf, 6.0, true, inv_sqrt2)
        elseif code == "LS 12DB"
            (:low_shelf, 12.0, true, inv_sqrt2)
        elseif code in ("HS", "HSC")
            (:high_shelf, nothing, true, inv_sqrt2)
        elseif code == "HS 6DB"
            (:high_shelf, 6.0, true, inv_sqrt2)
        elseif code == "HS 12DB"
            (:high_shelf, 12.0, true, inv_sqrt2)
        elseif code in ("LP", "LPQ")
            (:low_pass, nothing, false, inv_sqrt2)
        elseif code in ("HP", "HPQ")
            (:high_pass, nothing, false, inv_sqrt2)
        elseif code == "NO"
            (:notch, nothing, false, 10.0)
        else # "AP"
            (:allpass, nothing, false, inv_sqrt2)
        end

        need_gain && gain === nothing &&
            throw(ArgumentError("Line $lno: missing Gain in active REW $code filter '$s'"))
        q_final = qv === nothing ? default_q : qv
        q_final > 0.0 || throw(ArgumentError("Line $lno: non-positive Q=$q_final in '$s'"))

        push!(filters, ImportedFilterBand(
            idx, true, kind, fc, gain === nothing ? 0.0 : gain, q_final, slope
        ))
    end

    return REWFilterBank(preamp_db, filters, notes)
end

end # module AcousticImporters
