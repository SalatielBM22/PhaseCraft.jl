#!/usr/bin/env julia
# Offline Constraint-Based Scientific FIR Filter & Perceptual EQ Compiler CLI
# Usage:
#   julia --project=. bin/fir_compiler.jl --demo --out ./out_demo
#   julia --project=. bin/fir_compiler.jl --spec path/to/spec.toml --algorithm NSGA2 --pop 40 --evals 320 --out ./out

using ScientificFIRCompiler
using ScientificFIRCompiler.Spec
using ScientificFIRCompiler.MetrologyExport

function parse_cli_args(args::Vector{String})
    opts = Dict{String, String}(
        "mode" => "demo",
        "spec" => "",
        "algorithm" => "NSGA2",
        "pop" => "40",
        "evals" => "320",
        "objectives" => "3",
        "seed" => "20260401",
        "out" => "out_fir_compiler",
    )
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--demo"
            opts["mode"] = "demo"
            i += 1
        elseif a in ("--spec", "--algorithm", "--pop", "--evals", "--objectives", "--seed", "--out")
            i + 1 <= length(args) || error("Missing value after $a")
            key = replace(a, "--" => "")
            opts[key] = args[i + 1]
            if a == "--spec"
                opts["mode"] = "spec"
            end
            i += 2
        elseif a in ("-h", "--help")
            println("""
            ScientificFIRCompiler CLI (Julia 1.10+ | FFTL.jl + Metaheuristics.jl)
            Options:
              --demo                     Run built-in realistic synthetic transducer + Harman target demo
              --spec <path.toml|json>    Load FIRDesignSpec from TOML or JSON file
              --algorithm <name>         NSGA2 | SMS_EMOA | NSGA3 | CCMO | ECA | SHADE (default: NSGA2)
              --pop <int>                Population size (default: 40)
              --evals <int>              Max objective evaluations (default: 320)
              --objectives <3|4>         Number of objectives (default: 3)
              --seed <uint>              Deterministic PRNG seed (default: 20260401)
              --out <dir>                Output directory for WAV, JSON, CSV, IBGE tables, and ABNT plots
            """)
            exit(0)
        else
            error("Unknown CLI argument: $a (use --help)")
        end
    end
    return opts
end

function build_demo_spec(seed::UInt64)::FIRDesignSpec
    fr = synthetic_transducer_fr(48_000.0; n_points=512)
    targ = FrequencyResponse(copy(fr.freqs_hz), harman_target_db(fr.freqs_hz))
    c = HardConstraints(
        48_000.0,
        63,
        511,
        6.0,
        -18.0,
        2.5,
        12.0,
        -1.0,
        20.0,
        20_000.0,
        QUANT_Q1_23,
    )
    eq = EQPolicy(SMOOTH_ERB, 3.0, 15.0, 6.0, -12.0, 1e-3, 5e-2, -18.0, 1.5)
    return FIRDesignSpec(
        "headphone_harman_48k",
        fr,
        targ,
        c,
        eq,
        [PHASE_MINIMUM_DHCT, PHASE_MINIMUM_KOLMOGOROV, PHASE_APODIZING, PHASE_MIXED_KIRKEBY, PHASE_LINEAR],
        seed,
    )
end

function main()
    opts = parse_cli_args(ARGS)
    seed = parse(UInt64, opts["seed"])
    alg = Symbol(uppercase(opts["algorithm"]))
    pop = parse(Int, opts["pop"])
    evals = parse(Int, opts["evals"])
    n_obj = parse(Int, opts["objectives"])
    out_dir = opts["out"]

    spec = if opts["mode"] == "spec"
        p = opts["spec"]
        endswith(lowercase(p), ".json") ? load_spec_json(p) : load_spec_toml(p)
    else
        build_demo_spec(seed)
    end

    println("=== ScientificFIRCompiler (FFTL.jl + Metaheuristics.jl) ===")
    println("Spec: $(spec.name) | fs = $(fmt_ptbr(spec.constraints.fs_hz / 1000.0, 1)) kHz | Algoritmo = $alg | Seed = $seed")
    res = compile_fir_pipeline(
        spec,
        out_dir;
        algorithm=alg,
        pop_size=pop,
        f_calls_limit=evals,
        n_objectives=n_obj,
        seed=seed,
        run_bigfloat_oracle=true,
    )

    w = res.moo.winner
    println("Concluído em $(fmt_ptbr(res.moo.elapsed_s, 2)) s | BLAS threads = $(res.moo.blas_threads_in_worker) | FFTL threads = $(res.moo.fftl_threads_in_worker)")
    println("Vencedor MCDM ($(res.moo.mcdm.consensus_method)): $(w.phase_class), N = $(w.n_taps) taps")
    println("  Erro ERB: $(fmt_ptbr(w.baseline_erb_rms_db, 2)) dB -> $(fmt_ptbr(w.erb_rms_err_db, 2)) dB (melhoria de $(fmt_ptbr(w.erb_improvement_db, 2)) dB)")
    println("  Atraso de grupo máx.: $(fmt_ptbr(w.max_gd_ms, 2)) ms | Pré-ringing: $(fmt_ptbr(w.preringing_db, 1)) dB")
    println("  True Peak (4x ITU-R BS.1770-5): $(fmt_ptbr(w.true_peak_dbtp, 2)) dBTP | Stopband: $(fmt_ptbr(w.stopband_atten_db, 1)) dB")
    println("  Restrições rígidas satisfeitas: $(w.feasible ? "100% APROVADO" : "REPROVADO")")
    println("  Hypervolume: $(fmt_ptbr(res.moo.hypervolume, 2)) | Oráculo BigFloat 256-bit rel_err = $(res.bigfloat_rel_err)")
    println("Artefatos exportados em: $(abspath(out_dir))")
end

main()
