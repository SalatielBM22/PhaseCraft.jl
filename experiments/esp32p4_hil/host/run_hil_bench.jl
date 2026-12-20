#!/usr/bin/env julia
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Host UDP benchmark & bit-exact verifier for PhaseCraft.jl ESP32-P4 Phase 1 HIL.
#
# Usage:
#   Offline loopback self-test (no hardware required):
#     julia --project=. experiments/esp32p4_hil/host/run_hil_bench.jl --self-test
#   Hardware bench run against Waveshare ESP32-P4-ETH:
#     julia --project=. experiments/esp32p4_hil/host/run_hil_bench.jl \
#       --host 192.168.10.2 --port 48000 \
#       --bundle experiments/esp32p4_hil/generated/hil_reference_bundle.json \
#       --out experiments/esp32p4_hil/measurements/phase1_esp32p4_hil.json

using Dates
using JSON3
using Sockets
using Statistics

const REQ_MAGIC = UInt32(0x5043_4831) # "PCH1"
const RESP_MAGIC = UInt32(0x5043_4832) # "PCH2"
const REQ_HDR_LEN = 16
const RESP_HDR_LEN = 32
const BLOCK_LEN = 48
const FLAG_RESET_BEFORE = UInt8(1 << 0)
const FLAG_DITHER_ENABLE = UInt8(1 << 1)
const ESP32P4_CYCLES_PER_MS = 360_000 # 360 MHz RV32IMAFC, 48 samples = 1 ms @ 48 kHz

const MODE_BYPASS = UInt8(0)
const MODE_FIR_FIXED = UInt8(1)
const MODE_FIR_F32 = UInt8(2)
const MODE_FIR_DS32 = UInt8(3)
const MODE_FIR_SOFT_F64 = UInt8(4)
const MODE_PCM_SHAPER = UInt8(5)
const MODE_RESET = UInt8(0xFF)

const STATUS_OK = UInt8(0)
const STATUS_BAD_MAGIC = UInt8(1)
const STATUS_BAD_MODE = UInt8(2)
const STATUS_BAD_LEN = UInt8(3)

_req_sample_bytes(m::UInt8) = m in (MODE_BYPASS, MODE_FIR_FIXED, MODE_FIR_F32, MODE_FIR_DS32) ? 4 :
    (m in (MODE_FIR_SOFT_F64, MODE_PCM_SHAPER) ? 8 : 0)
_resp_sample_bytes(m::UInt8) = m in (MODE_BYPASS, MODE_FIR_FIXED, MODE_FIR_F32, MODE_PCM_SHAPER) ? 4 :
    (m in (MODE_FIR_DS32, MODE_FIR_SOFT_F64) ? 8 : 0)

function pack_request(seq::UInt32, mode::UInt8, flags::UInt8, payload::Vector{UInt8}, n_samples::UInt16; seed_lo::UInt32=UInt32(0))::Vector{UInt8}
    io = IOBuffer()
    write(io, htol(REQ_MAGIC))
    write(io, htol(seq))
    write(io, mode)
    write(io, flags)
    write(io, htol(n_samples))
    write(io, htol(seed_lo))
    write(io, payload)
    return take!(io)
end

function unpack_response(pkt::Vector{UInt8})
    length(pkt) >= RESP_HDR_LEN || error("Response packet too short: $(length(pkt)) bytes")
    io = IOBuffer(pkt)
    magic = ltoh(read(io, UInt32))
    magic == RESP_MAGIC || error("Bad response magic: 0x$(string(magic; base=16))")
    seq = ltoh(read(io, UInt32))
    mode = read(io, UInt8)
    status = read(io, UInt8)
    n_samples = ltoh(read(io, UInt16))
    _ = ltoh(read(io, UInt32))
    mcycle_delta = ltoh(read(io, UInt64))
    rx_frames = ltoh(read(io, UInt32))
    rx_errors = ltoh(read(io, UInt32))
    payload = pkt[(RESP_HDR_LEN + 1):end]
    return (seq=seq, mode=mode, status=status, n_samples=n_samples, mcycle_delta=mcycle_delta,
        rx_frames=rx_frames, rx_errors=rx_errors, payload=payload)
end

function _send_and_recv(sock::UDPSocket, addr::IPAddr, port::Int, pkt::Vector{UInt8}, expected_seq::UInt32; timeout_s::Float64=2.0)
    send(sock, addr, port, pkt)
    ch = Channel{Vector{UInt8}}(1)
    t = @async put!(ch, recv(sock))
    deadline = time() + timeout_s
    while !isready(ch) && time() < deadline
        sleep(0.002)
    end
    if !isready(ch)
        try Base.throwto(t, InterruptException()) catch end
        error("UDP timeout waiting for seq=$expected_seq from $addr:$port")
    end
    resp = unpack_response(take!(ch))
    resp.seq == expected_seq || error("Sequence mismatch: expected $expected_seq, got $(resp.seq)")
    return resp
end

function _encode_i32(xs::Vector{Int32})::Vector{UInt8}
    io = IOBuffer(); foreach(v -> write(io, htol(v)), xs); return take!(io)
end
function _decode_i32(bs::Vector{UInt8})::Vector{Int32}
    io = IOBuffer(bs); return Int32[ltoh(read(io, Int32)) for _ in 1:(length(bs) ÷ 4)]
end
function _encode_f32(xs::Vector{Float32})::Vector{UInt8}
    io = IOBuffer(); foreach(v -> write(io, htol(v)), xs); return take!(io)
end
function _decode_f32(bs::Vector{UInt8})::Vector{Float32}
    io = IOBuffer(bs); return Float32[ltoh(read(io, Float32)) for _ in 1:(length(bs) ÷ 4)]
end
function _encode_f64(xs::Vector{Float64})::Vector{UInt8}
    io = IOBuffer(); foreach(v -> write(io, htol(v)), xs); return take!(io)
end
function _decode_f64(bs::Vector{UInt8})::Vector{Float64}
    io = IOBuffer(bs); return Float64[ltoh(read(io, Float64)) for _ in 1:(length(bs) ÷ 8)]
end
function _decode_ds32_as_bf256(bs::Vector{UInt8})::Vector{BigFloat}
    io = IOBuffer(bs)
    n = length(bs) ÷ 8
    return setprecision(BigFloat, 256) do
        out = Vector{BigFloat}(undef, n)
        for i in 1:n
            hi = ltoh(read(io, Float32))
            lo = ltoh(read(io, Float32))
            out[i] = BigFloat(hi) + BigFloat(lo)
        end
        out
    end
end

function _err_metrics_vs_bf256(y_bf::Vector{BigFloat}, ref_strs::Vector{String})
    return setprecision(BigFloat, 256) do
        ref = BigFloat[parse(BigFloat, s) for s in ref_strs]
        err2 = BigFloat(0)
        ref2 = BigFloat(0)
        max_abs = BigFloat(0)
        for i in eachindex(ref)
            d = abs(y_bf[i] - ref[i])
            err2 += d * d
            ref2 += ref[i] * ref[i]
            d > max_abs && (max_abs = d)
        end
        rel_rms = ref2 > 0 ? Float64(sqrt(err2 / ref2)) : Float64(sqrt(err2))
        rel_db = 20.0 * log10(max(rel_rms, 1e-300))
        return (rel_rms=rel_rms, rel_rms_db=rel_db, max_abs=Float64(max_abs))
    end
end

function _cycle_stats(cs::Vector{UInt64})
    v = sort(Float64.(cs))
    isempty(v) && return Dict{String, Any}("n_blocks" => 0)
    mx = v[end]
    return Dict{String, Any}(
        "n_blocks" => length(v),
        "p50" => quantile(v, 0.50),
        "p95" => quantile(v, 0.95),
        "p99" => quantile(v, 0.99),
        "max" => mx,
        "budget_cycles_per_ms" => ESP32P4_CYCLES_PER_MS,
        "max_budget_utilization_pct" => 100.0 * mx / ESP32P4_CYCLES_PER_MS,
        "interpretation" => "empirical_latency_not_formal_wcet",
    )
end

function _run_bench(host::AbstractString, port::Int, bundle_path::AbstractString; out_path::Union{Nothing, AbstractString}=nothing)
    bundle = JSON3.read(read(bundle_path, String), Dict{String, Any})
    addr = getaddrinfo(host)
    sock = UDPSocket()
    seq = UInt32(1)
    shaper_seed = parse(UInt64, String(bundle["shaper_seed"]))
    seed_lo = UInt32(shaper_seed & 0xFFFF_FFFF)
    block_len = Int(bundle["block_len"])

    mode_results = Dict{String, Any}()
    try
        for (mname, mcode, dither_flag) in [
            ("BypassFixed", MODE_BYPASS, UInt8(0)),
            ("RustFirFixed", MODE_FIR_FIXED, UInt8(0)),
            ("RustFirF32", MODE_FIR_F32, UInt8(0)),
            ("RustFirDs32", MODE_FIR_DS32, UInt8(0)),
            ("RustFirSoftF64", MODE_FIR_SOFT_F64, UInt8(0)),
            ("PcmNoiseShaper_dither", MODE_PCM_SHAPER, FLAG_DITHER_ENABLE),
            ("PcmNoiseShaper_nodither", MODE_PCM_SHAPER, UInt8(0)),
        ]
            cycles = UInt64[]
            max_lsb_err = 0
            worst_rel_db = -Inf
            worst_max_abs = 0.0
            rx_err_delta = UInt32(0)
            first_rx_err = nothing
            last_rx_err = UInt32(0)
            stim_reports = Dict{String, Any}[]

            for st in bundle["stimuli"]
                sname = String(st["name"])
                x_i32 = Int32.(st["x_q23_i32"])
                x_f32 = reinterpret(Float32, UInt32.(st["x_f32_bits"]))
                x_f64 = reinterpret(Float64, parse.(UInt64, String.(st["x_f64_bits"])))
                x_sh = reinterpret(Float64, parse.(UInt64, String.(st["x_shaper_f64_bits"])))
                n_total = length(x_i32)

                y_i32 = Int32[]
                y_bf = BigFloat[]
                for off in 1:block_len:n_total
                    hi = min(off + block_len - 1, n_total)
                    nb = UInt16(hi - off + 1)
                    flags = dither_flag | (off == 1 ? FLAG_RESET_BEFORE : UInt8(0))
                    pay = if mcode in (MODE_BYPASS, MODE_FIR_FIXED)
                        _encode_i32(x_i32[off:hi])
                    elseif mcode in (MODE_FIR_F32, MODE_FIR_DS32)
                        _encode_f32(x_f32[off:hi])
                    elseif mcode == MODE_FIR_SOFT_F64
                        _encode_f64(x_f64[off:hi])
                    else
                        _encode_f64(x_sh[off:hi])
                    end
                    pkt = pack_request(seq, mcode, flags, pay, nb; seed_lo=seed_lo)
                    resp = _send_and_recv(sock, addr, port, pkt, seq)
                    seq += UInt32(1)
                    resp.status == STATUS_OK || error("Device returned status=$(resp.status) for $mname/$sname")
                    first_rx_err === nothing && (first_rx_err = resp.rx_errors)
                    last_rx_err = resp.rx_errors
                    push!(cycles, resp.mcycle_delta)

                    if mcode in (MODE_BYPASS, MODE_FIR_FIXED, MODE_PCM_SHAPER)
                        append!(y_i32, _decode_i32(resp.payload))
                    elseif mcode == MODE_FIR_F32
                        setprecision(BigFloat, 256) do
                            append!(y_bf, BigFloat.(Float64.(_decode_f32(resp.payload))))
                        end
                    elseif mcode == MODE_FIR_DS32
                        append!(y_bf, _decode_ds32_as_bf256(resp.payload))
                    else
                        setprecision(BigFloat, 256) do
                            append!(y_bf, BigFloat.(_decode_f64(resp.payload)))
                        end
                    end
                end

                if mcode == MODE_BYPASS
                    d = maximum(abs.(Int64.(y_i32) .- Int64.(x_i32)))
                    max_lsb_err = max(max_lsb_err, d)
                    push!(stim_reports, Dict("name" => sname, "max_abs_lsb" => d))
                elseif mcode == MODE_FIR_FIXED
                    ref = Int32.(st["y_ref_fixed_i32"])
                    d = maximum(abs.(Int64.(y_i32) .- Int64.(ref)))
                    max_lsb_err = max(max_lsb_err, d)
                    push!(stim_reports, Dict("name" => sname, "max_abs_lsb" => d))
                elseif mcode == MODE_PCM_SHAPER
                    ref = Int32.(st[dither_flag != 0 ? "y_ref_shaper_dither_i32" : "y_ref_shaper_nodither_i32"])
                    d = maximum(abs.(Int64.(y_i32) .- Int64.(ref)))
                    max_lsb_err = max(max_lsb_err, d)
                    push!(stim_reports, Dict("name" => sname, "max_abs_lsb" => d))
                else
                    ref_strs = String.(st[mcode == MODE_FIR_SOFT_F64 ? "y_ref_bf256_f64in_str" : "y_ref_bf256_f32in_str"])
                    em = _err_metrics_vs_bf256(y_bf, ref_strs)
                    worst_rel_db = max(worst_rel_db, em.rel_rms_db)
                    worst_max_abs = max(worst_max_abs, em.max_abs)
                    push!(stim_reports, Dict("name" => sname, "rel_rms_db" => em.rel_rms_db, "max_abs" => em.max_abs))
                end
            end

            rx_err_delta = first_rx_err === nothing ? UInt32(0) : (last_rx_err >= first_rx_err ? last_rx_err - first_rx_err : last_rx_err)
            entry = Dict{String, Any}(
                "mcycle" => _cycle_stats(cycles),
                "rx_error_frames_delta" => Int(rx_err_delta),
                "stimuli" => stim_reports,
            )
            if mcode in (MODE_BYPASS, MODE_FIR_FIXED, MODE_PCM_SHAPER)
                entry["max_abs_lsb"] = max_lsb_err
                entry["bit_exact_0lsb"] = (max_lsb_err == 0)
            else
                entry["worst_rel_rms_db_vs_bf256"] = worst_rel_db
                entry["worst_max_abs_vs_bf256"] = worst_max_abs
            end
            mode_results[mname] = entry
        end
    finally
        close(sock)
    end

    p50_ds = Float64(get(mode_results["RustFirDs32"]["mcycle"], "p50", 0.0))
    p50_sf = Float64(get(mode_results["RustFirSoftF64"]["mcycle"], "p50", 0.0))
    speedup = p50_ds > 0.0 ? p50_sf / p50_ds : nothing

    report = Dict{String, Any}(
        "schema" => "PhaseCraft.ESP32P4.HILReport.v1",
        "timestamp_utc" => string(Dates.now(Dates.UTC)),
        "host" => host,
        "port" => port,
        "manifest_id" => bundle["manifest_id"],
        "manifest_sha256" => bundle["manifest_sha256"],
        "taps_binary_sha256" => bundle["taps_binary_sha256"],
        "n_taps" => bundle["n_taps"],
        "shaper_order" => bundle["shaper_order"],
        "ds32_vs_soft_f64_p50_speedup" => speedup,
        "modes" => mode_results,
    )
    if out_path !== nothing
        mkpath(dirname(abspath(out_path)))
        open(io -> JSON3.pretty(io, report), out_path, "w")
    end
    return report
end

# Offline loopback simulator exercising exact PCH1/PCH2 framing and host verifier math
function _run_self_test(bundle_path::AbstractString, out_path::Union{Nothing, AbstractString})
    bundle = JSON3.read(read(bundle_path, String), Dict{String, Any})

    srv = UDPSocket()
    port = 0
    for cand in 48100:48200
        if bind(srv, ip"127.0.0.1", cand)
            port = cand
            break
        end
    end
    port > 0 || error("Could not bind loopback UDP self-test port in 48100:48200")

    # Pre-index reference outputs for loopback simulation
    ref_map = Dict{String, Any}(String(st["name"]) => st for st in bundle["stimuli"])
    stim_list = [String(st["name"]) for st in bundle["stimuli"]]

    function _write_resp(seq::UInt32, mode::UInt8, status::UInt8, n::UInt16, cyc::UInt64, pay::Vector{UInt8})
        io = IOBuffer()
        write(io, htol(RESP_MAGIC)); write(io, htol(seq)); write(io, mode); write(io, status)
        write(io, htol(n)); write(io, htol(UInt32(0))); write(io, htol(cyc))
        write(io, htol(UInt32(1))); write(io, htol(UInt32(0))); write(io, pay)
        return take!(io)
    end

    # Track per-mode sample cursor across blocks matching host execution order
    cursors = Dict{UInt8, Tuple{Int, Int}}() # mode -> (stim_idx, sample_offset)
    running = Ref(true)
    srv_task = @async begin
        while running[]
            sender, pkt = try
                recvfrom(srv)
            catch
                break
            end
            if length(pkt) < REQ_HDR_LEN
                send(srv, sender.host, sender.port, _write_resp(UInt32(0), UInt8(0), STATUS_BAD_LEN, UInt16(0), UInt64(0), UInt8[]))
                continue
            end
            io = IOBuffer(pkt)
            magic = ltoh(read(io, UInt32)); seq = ltoh(read(io, UInt32))
            mode = read(io, UInt8); flags = read(io, UInt8); n = ltoh(read(io, UInt16))
            _ = ltoh(read(io, UInt32))
            if magic != REQ_MAGIC
                send(srv, sender.host, sender.port, _write_resp(seq, mode, STATUS_BAD_MAGIC, UInt16(0), UInt64(0), UInt8[]))
                continue
            end
            exp_len = REQ_HDR_LEN + Int(n) * _req_sample_bytes(mode)
            if (mode == MODE_RESET && n != 0) || (mode != MODE_RESET && (n == 0 || n > BLOCK_LEN)) || length(pkt) != exp_len
                send(srv, sender.host, sender.port, _write_resp(seq, mode, STATUS_BAD_LEN, UInt16(0), UInt64(0), UInt8[]))
                continue
            end
            pay_in = pkt[(REQ_HDR_LEN + 1):end]
            reset = (flags & FLAG_RESET_BEFORE) != 0
            dither = (flags & FLAG_DITHER_ENABLE) != 0
            pay_out = UInt8[]
            cyc = UInt64(500)
            if mode == MODE_BYPASS
                pay_out = copy(pay_in); cyc = UInt64(96)
            elseif mode == MODE_RESET
                empty!(cursors); cyc = UInt64(0)
            else
                key = mode == MODE_PCM_SHAPER ? (dither ? UInt8(51) : UInt8(50)) : mode
                sidx, off = get(cursors, key, (0, 0))
                if reset
                    sidx += 1; off = 0
                end
                st = ref_map[stim_list[sidx]]
                rng = (off + 1):(off + Int(n))
                cursors[key] = (sidx, off + Int(n))
                if mode == MODE_FIR_FIXED
                    pay_out = _encode_i32(Int32.(st["y_ref_fixed_i32"])[rng]); cyc = UInt64(18_000)
                elseif mode == MODE_PCM_SHAPER
                    rk = dither ? "y_ref_shaper_dither_i32" : "y_ref_shaper_nodither_i32"
                    pay_out = _encode_i32(Int32.(st[rk])[rng]); cyc = UInt64(4_800)
                elseif mode == MODE_FIR_F32
                    pay_out = _encode_f32(Float32.(Float64.(st["y_ref_bf256_f32in_f64"])[rng])); cyc = UInt64(14_000)
                elseif mode == MODE_FIR_DS32
                    out = IOBuffer()
                    setprecision(BigFloat, 256) do
                        for s in String.(st["y_ref_bf256_f32in_str"])[rng]
                            bf = parse(BigFloat, s)
                            hi = Float32(bf); lo = Float32(bf - BigFloat(hi))
                            write(out, htol(hi)); write(out, htol(lo))
                        end
                    end
                    pay_out = take!(out); cyc = UInt64(95_000)
                elseif mode == MODE_FIR_SOFT_F64
                    pay_out = _encode_f64(Float64.(st["y_ref_bf256_f64in_f64"])[rng]); cyc = UInt64(240_000)
                end
            end
            send(srv, sender.host, sender.port, _write_resp(seq, mode, STATUS_OK, n, cyc, pay_out))
        end
    end

    # Negative framing test (BadMagic)
    probe = UDPSocket()
    bad_resp = _send_and_recv(probe, ip"127.0.0.1", Int(port), zeros(UInt8, REQ_HDR_LEN), UInt32(0))
    @assert bad_resp.status == STATUS_BAD_MAGIC "Expected BadMagic"
    close(probe)

    report = _run_bench("127.0.0.1", Int(port), bundle_path; out_path=out_path)
    report["self_test"] = true
    running[] = false
    close(srv)

    for m in ("BypassFixed", "RustFirFixed", "PcmNoiseShaper_dither", "PcmNoiseShaper_nodither")
        @assert report["modes"][m]["bit_exact_0lsb"] "Self-test failed 0-LSB on $m"
    end
    @assert report["modes"]["RustFirDs32"]["worst_rel_rms_db_vs_bf256"] < -240.0
    println("HIL host self-test PASS (loopback PCH1/PCH2, 0 LSB exact modes, DS32 ref=$(round(report["modes"]["RustFirDs32"]["worst_rel_rms_db_vs_bf256"]; digits=1)) dB vs BigFloat(256))")
    return report
end

function main(args::Vector{String})
    self_test = false
    host = "192.168.10.2"
    port = 48_000
    bundle = normpath(joinpath(@__DIR__, "..", "generated", "hil_reference_bundle.json"))
    out = nothing
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--self-test"
            self_test = true; i += 1
        elseif a == "--host" && i < length(args)
            host = args[i + 1]; i += 2
        elseif a == "--port" && i < length(args)
            port = parse(Int, args[i + 1]); i += 2
        elseif a == "--bundle" && i < length(args)
            bundle = args[i + 1]; i += 2
        elseif a == "--out" && i < length(args)
            out = args[i + 1]; i += 2
        else
            error("Unknown option: $a")
        end
    end
    if self_test
        _run_self_test(bundle, out)
    else
        rep = _run_bench(host, port, bundle; out_path=out)
        for (m, d) in sort(collect(rep["modes"]); by=first)
            if haskey(d, "bit_exact_0lsb")
                println(rpad(m, 26), " 0LSB=", d["bit_exact_0lsb"], " max_lsb=", d["max_abs_lsb"], " p50_cyc=", d["mcycle"]["p50"])
            else
                println(rpad(m, 26), " rms_db=", round(d["worst_rel_rms_db_vs_bf256"]; digits=2), " p50_cyc=", d["mcycle"]["p50"])
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(copy(ARGS))
end
