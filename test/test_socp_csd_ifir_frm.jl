# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
using Test
using PhaseCraft
using PhaseCraft.Spec: FrequencyResponse
using PhaseCraft.SpectralFFTL: kolmogorov_simpson_minphase_oracle, kolmogorov_trapezoidal_minphase_oracle
using PhaseCraft.PhaseEngine: certify_minphase_auto
using PhaseCraft.ParametricWorkbench: WorkbenchSpec, compile_parametric_workbench
using PhaseCraft.ParametricEQ: ParametricEQBand, BAND_PEAKING
using PhaseCraft.PlantValidation: PlantObservation, ValidationLimits, validate_plant_closed_loop
using PhaseCraft.ComplexSOCP
using PhaseCraft.CSDSearch
using PhaseCraft.IfirAndFrm
using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.SparseAndFWL: FWLMILPResult

@testset "Order-Guarded Minimum Phase, Trapezoid Oracle, SOCP, CSD, IFIR/FRM" begin
    @testset "certify_minphase_auto + PlantValidation at N = 8193 (WLS weights: test 10.6)" begin
        eqb(m) = [ParametricEQBand(BAND_PEAKING, 1000.0, -4.0, 2.0; phase_mode=m == :windowed ? :linear : :minimum)]
        wb(n, m) = WorkbenchSpec("order_guard_$(m)_$n"; fs_hz=192_000.0, n_taps=n, synthesis_method=m, eq_bands=eqb(m))
        small, mp, lin = (compile_parametric_workbench(wb(n, m)).taps_f64
            for (n, m) in ((255, :minphase_kolmogorov), (8193, :minphase_kolmogorov), (8193, :windowed)))
        @test certify_minphase_auto(small).status == :strictly_minimum_phase && certify_minphase_auto(small).bits == 256
        @test certify_minphase_auto(mp).status == :argument_principle_minphase && certify_minphase_auto(mp).bits == 0
        @test certify_minphase_auto(lin).bits == 256 # symmetric: the exact step-down stops at |k_M| = 1
        # a zero pair 1e-8 outside the circle passes the sampled test; at this order the exact step-down must decide
        outside = [1.0; -2.8900083504561347; 3.2910075354105213; -1.8950041932280675; 0.5000000099999999; zeros(1095)]
        @test certify_minphase_auto(outside).status == :non_minimum_phase
        @test certify_minphase_auto(small; max_exact_taps=100).status == :argument_principle_minphase # ceiling override
        res = compile_parametric_workbench(wb(8193, :minphase_kolmogorov))
        desired = FrequencyResponse(res.freqs_hz, [20 * log10(max(abs(h), 1e-12)) for h in res.H_target])
        obs = PlantObservation("flat", FrequencyResponse(res.freqs_hz, zeros(length(res.freqs_hz))))
        lim = ValidationLimits(require_minimum_phase=true)
        validate_plant_closed_loop(res.taps_f64[1:1025], [obs], desired, 192_000.0; limits=lim) # JIT warm-up
        t = @elapsed rep = validate_plant_closed_loop(res.taps_f64, [obs], desired, 192_000.0; limits=lim)
        @test t < 10.0 # the exact BigFloat step-down at N = 8193 was O(N^2) (minutes)
        @test rep.phase_audit.schur_cohn.status == :argument_principle_minphase
        @test !any(d -> d.code == "MINIMUM_PHASE_NOT_CERTIFIED", rep.diagnostics)
    end

    @testset "periodic trapezoid BigFloat(256) oracle vs closed-form phase of 1 - r z^-1" begin
        ws = collect(range(0.05, 3.1; length=33))
        err(r, M, nh) = setprecision(BigFloat, 256) do
            rb = BigFloat(r)
            exact = [atan(rb * sin(BigFloat(w)), 1 - rb * cos(BigFloat(w))) for w in ws]
            t = kolmogorov_trapezoidal_minphase_oracle(θ -> log(abs(1 - rb * cis(-θ))), ws; n_subdiv=M, n_harm=nh)
            return Float64(maximum(abs.(t .- exact))), exact
        end
        # The error floor is the cepstral truncation sum_{n > n_harm} r^n / n (+ aliasing ~ r^(2M - n_harm)), not the
        # quadrature: r = 0.6 cannot reach 1e-20 at M = 64 (floor ~1e-14), r = 0.3 can; r = 0.6 needs M = 128.
        e3, _ = err(3 // 10, 64, 56)
        e64, ex = err(3 // 5, 64, 56)
        e128, _ = err(3 // 5, 128, 112)
        @test e3 < 1e-20 && e128 < 1e-20
        @test e128 < e64^1.5 # exponential convergence in M
        rb = 0.6
        simpson = kolmogorov_simpson_minphase_oracle(θ -> log(abs(1 - rb * cis(-θ))), ws; n_subdiv=64, n_harm=31)
        @test e64 < 1e-5 * maximum(abs.(simpson .- Float64.(ex))) # same 64 panels: ~6 orders better (8.8e-15 vs 7e-9)
        @test_throws ArgumentError kolmogorov_trapezoidal_minphase_oracle(cos, ws; bits=128)
        @test_throws ArgumentError kolmogorov_trapezoidal_minphase_oracle(cos, ws; n_subdiv=16, n_harm=16)
    end

    @testset "ComplexSOCP: low-delay real FIR and asymmetric complex I/Q bandpass" begin
        N = 61
        ld = design_low_delay_fir_socp(N, (0.2π, 0.35π), 0.25 * (N - 1); sb_weight=10.0)
        @test ld.solver_status in ("OPTIMAL", "ALMOST_OPTIMAL") && ld.target_delay == 15.0
        @test ld.max_gd_err_samples < 0.05 && ld.stopband_atten_db > 45.0 # half the linear-phase delay (30)
        @test ld.realized_max_complex_err <= 1.05 * ld.delta && ld.max_phase_err_rad < 0.01
        @test_throws ArgumentError design_low_delay_fir_socp(N, (0.2π, 0.35π), 31.0)
        Nc = 63
        d = (Nc - 1) / 2
        des(w) = 0.2π <= w <= 0.5π ? cis(-w * d) : 0.0im
        wt(w) = 0.2π <= w <= 0.5π ? 1.0 : (0.1π < abs(w) < 0.2π || 0.5π < abs(w) < 0.6π ? 0.0 : 10.0)
        cx = design_complex_fir_socp(Nc, range(-π, π; length=20Nc + 1), des, wt)
        db(ws) = 20 .* log10.(abs.(complex_freq_response(cx.taps, ws)))
        image_rejection = minimum(db(range(0.2π, 0.5π; length=400))) - maximum(db(range(-0.5π, -0.2π; length=400)))
        @test image_rejection > 50.0 && cx.max_mirror_asymmetry_db > 50.0
        @test any(!iszero, imag.(cx.taps)) && cx.realized_max_complex_err <= 1.05 * cx.delta
    end

    @testset "CSDSearch: canonic signed digits, CSD local search and FWL dispatcher" begin
        for B in (4, 8, 12), v in vcat(-(1 << (B - 1)):(-(1 << (B - 1)) + 3), -3:3, ((1 << (B - 1)) - 4):((1 << (B - 1)) - 1))
            d = encode_csd(v, B)
            @test decode_csd(d) == v && all(d[i] * d[i + 1] == 0 for i in 1:(B - 1)) && all(in((-1, 0, 1)), d)
        end
        @test count(!=(0), encode_csd(0b0111_0111, 9)) == 3 # 119 = 128 - 8 - 1: 3 terms vs 6 binary ones
        @test count(!=(0), encode_csd(119, 9; max_spt=2)) == 2
        @test_throws ArgumentError encode_csd(128, 8)
        # F18 regression: max_spt=1 truncation of 2^(B-1)-1 must never overflow +2^(B-1)
        for B in (8, 16, 24)
            d_spt1 = encode_csd((Int64(1) << (B - 1)) - 1, B; max_spt=1)
            @test decode_csd(d_spt1) == (Int64(1) << (B - 2))
            @test count(!=(0), d_spt1) == 1
        end
        @test CSDSearch._csd_neighbor(Int64(1) << 22, 1, 1, 24) === nothing
        @test CSDSearch._csd_neighbor(Int64(1) << 21, 1, 1, 24) == Int64(1) << 22
        @test CSDSearch._csd_neighbor(Int64(1) << 21, -1, 1, 24) == Int64(1) << 20
        q = QFormatSpec(1, 11)
        r = design_fwl_auto(75, 0.2π, 0.3π, q) # default max_spt = 3 -> Clarabel prototype + CSD local search
        @test r isa CSDFWLResult && maximum(count(!=(0), d) for d in r.csd_digits) <= 3
        @test r.stopband_atten_db > r.direct_stopband_atten_db && r.gain_db_vs_direct > 0.0
        @test r.taps_int == reverse(r.taps_int) && all(decode_csd(d) == t for (d, t) in zip(r.csd_digits, r.taps_int))
        @test r.realized_pb_err < 0.01 && r.total_spt_terms == sum(count(!=(0), d) for d in r.csd_digits)
        t = @elapsed m = design_fwl_auto(15, 0.2π, 0.3π, q; max_spt=nothing, time_limit_sec=2.0)
        @test m isa FWLMILPResult && length(m.taps_int) == 15
        t = @elapsed r201 = design_fwl_auto(201, 0.2π, 0.3π, q)
        @test r201 isa CSDFWLResult && t < 30.0 && r201.stopband_atten_db > r201.direct_stopband_atten_db
    end

    @testset "IFIR and FRM: realized cascades meet specs with multiplier savings" begin
        dp, ds = 0.01, 1e-3 # 0.17 dB ripple, 60 dB
        ripple_db = 20 * log10((1 + dp) / (1 - dp))
        ifir = design_ifir(0.04π, 0.06π, dp, ds)
        @test ifir.realized_pb_ripple_db <= ripple_db && ifir.realized_sb_atten_db >= 60.0
        @test ifir.multiplier_savings_ratio >= 3.0 && ifir.equivalent_taps == ifir.L * (ifir.taps_model - 1) + ifir.taps_mask
        @test_throws ArgumentError design_ifir(0.04π, 0.06π, dp, ds; L=20)
        # Basic FRM saves at most sqrt(pi / (8 dw)) over one stage (2.5x at dw = 0.02 pi, reachable only at M = 5,
        # which has no valid edges here): 0.40-0.42 pi gets ~1.9x, a sharper 0.40-0.41 pi transition gets > 2.5x.
        for (wp, ws, min_save, M, case) in ((0.40π, 0.42π, 1.8, nothing, :A), (0.40π, 0.42π, 1.4, 4, :B), (0.40π, 0.41π, 2.5, nothing, :A))
            f = design_frm(wp, ws, dp, ds; M=M)
            @test f.case == case && f.taps_eq == reverse(f.taps_eq) # exact linear phase
            @test f.realized_pb_ripple_db <= ripple_db && f.realized_sb_atten_db >= 60.0
            @test f.multiplier_savings_ratio >= min_save
            @test length(f.mask_a_taps) == length(f.mask_c_taps) && isodd(f.taps_prototype)
        end
        @test_throws ArgumentError design_frm(0.40π, 0.42π, dp, ds; M=5)
    end
end
