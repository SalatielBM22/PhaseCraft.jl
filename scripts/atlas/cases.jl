# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# The filters of the validation atlas: every choice of spec/compiler-recipe.schema.json in at least one recipe that
# compiles. `run_schema_atlas.jl` reads the schema itself and fails if a choice added there is missing here.

const Opts = NamedTuple
as_dict(x) = x isa NamedTuple ? Dict{String, Any}(string(k) => as_dict(v) for (k, v) in pairs(x)) : x isa AbstractVector ? map(as_dict, x) : x

"""One filter. `group` names the page of the atlas; `name` must be unique."""
struct AtlasCase
    group::String
    name::String
    recipe::Dict{String, Any}
end

slug(x) = replace(lowercase(string(x)), r"[^a-z0-9.]+" => "_")

function add!(cases, group, workflow, name; spec::Opts, design::Opts=(;), quant::Opts=(;), exports::Opts=(;))
    push!(cases, AtlasCase(group, name, Dict{String, Any}("schemaVersion" => "0.3.0", "name" => name, "workflow" => workflow,
        "specification" => as_dict(merge((fs_hz=48000.0,), spec)), "design" => as_dict(design), "quantization" => as_dict(quant),
        "export" => as_dict(merge((targets=["manifest"], spdx_license="MPL-2.0"), exports)))))
end

peq(kind, algorithm, mode; fc=1000.0, gain=6.0, q=1.4) =
    (kind=kind, fc_hz=fc, gain_db=kind == "notch" ? -40.0 : gain, q=q, algorithm=algorithm, phase_mode=mode, enabled=true)
const KINDS = ("peaking", "low_shelf", "high_shelf", "notch", "tilt")
const ALGORITHMS = ("constant_q", "proportional_q", "constant_shape", "raised_cosine")
const POLICIES = ("linear", "minimum", "maximum", "natural", "mixed_tfs", "apodizing", "low_delay")
const LINEAR_PHASE_ONLY = ("brickwall", "hermite_c2", "horbach_keele")
const ALL_FAMILIES = ["XC7A50T", "LFE5U_25F", "LFE5U_45F", "GW5A_25", "CYCLONE_V"]
const EVERY_FIR_TARGET = ["manifest", "wav", "txt", "rust_no_std", "rust_ds32", "systemverilog", "amaranth", "coe", "mem", "latex"]
const FPGA = (targets=EVERY_FIR_TARGET, fabric_clock_hz=98304000, silicon_families=ALL_FAMILIES, rust_layout="dense",
    latex_style="abnt_ptbr", project_scope="SHARED")
const IO = (input_format="Q1.15", output_format="Q1.23")

phase_block(policy; kw...) = (policy=policy, kw...)

function phase_policy_cases!(c)
    group, wf = "Phase policies", "FIR_SYNTHESIS"
    for policy in POLICIES, n in (63, 127, 191), (wp, ws) in ((0.10, 0.20), (0.20, 0.30), (0.40, 0.50)), fmt in ("Q1.23", "FLOAT32", "DS32")
        delay = policy == "low_delay" ? (target_delay_samples=0.35 * (n - 1),) : (;)
        # Kaiser's rule says what this length can reach; the policies that trade attenuation for phase must keep half of it
        reach = min(2.285 * (n - 1) * (ws - wp) * π + 7.95, 105.0)
        limit = round((policy in POLICIES[1:4] ? 0.9 : 0.5) * reach; digits=1)
        add!(c, group, wf, "phase_$(policy)_n$(n)_wp$(wp)_$(slug(fmt))"; spec=(passband_edge=wp, stopband_edge=ws, min_stopband_atten_db=limit, phase=phase_block(policy), delay...),
            design=(n_taps=n,), quant=(coeff_format=fmt,))
    end
    for policy in POLICIES[1:4], n in (63, 127, 191), (wp, ws) in ((0.10, 0.20), (0.20, 0.30), (0.40, 0.50))
        add!(c, group, wf, "remez_$(policy)_n$(n)_wp$(wp)"; spec=(passband_edge=wp, stopband_edge=ws, min_stopband_atten_db=30.0,
            max_passband_ripple_db=1.0, phase=phase_block(policy)), design=(method="remez", n_taps=n), quant=(coeff_format="Q1.23",))
    end
    for family in ("butterworth", "linkwitz_riley", "bessel"), pass in ("low_pass", "high_pass", "band_pass"), order in (2, 4)
        high = pass == "band_pass" ? (fc_high_hz=6000.0,) : (;)
        add!(c, group, wf, "natural_$(family)_$(pass)_$(order)"; design=(n_taps=511,), quant=(coeff_format="Q1.23",),
            spec=(phase=phase_block("natural"; reference_iir_prototype=(family=family, pass_type=pass, order=order, fc_hz=1500.0, high...), blend_alpha=1.0),))
    end
    for (i, extra) in enumerate(((tfs_transition_hz=1500.0,), (tfs_transition_hz=[800.0, 2500.0], blend_alpha=0.5), (blend_alpha=0.0,)))
        add!(c, group, wf, "tfs_options_$i"; spec=(passband_edge=0.2, stopband_edge=0.3, phase=phase_block("mixed_tfs"; extra...)), design=(n_taps=255,), quant=(coeff_format="Q1.23",))
    end
    for r in (0.0, 0.5, 1.0)
        add!(c, group, wf, "apodizing_rolloff_$r"; spec=(passband_edge=0.4, stopband_edge=0.5, phase=phase_block("apodizing"; apodizing_rolloff=r)), design=(n_taps=127,), quant=(coeff_format="Q1.23",))
    end
    for policy in ("minimum", "maximum", "natural"), lift in (-60.0, -100.0)
        add!(c, group, wf, "lift_$(policy)_$(Int(-lift))db"; spec=(passband_edge=0.2, stopband_edge=0.3, phase=phase_block(policy; pd_lift_db=lift)), design=(n_taps=127,), quant=(coeff_format="Q1.23",))
    end
    for kind in KINDS, algorithm in ALGORITHMS, policy in ("linear", "minimum")
        add!(c, group, wf, "eq_$(policy)_$(kind)_$(algorithm)"; spec=(parametric_eq=[peq(kind, algorithm, policy; gain=-4.0)], preamp_db=-3.0, phase=phase_block(policy)),
            design=(n_taps=1023,), quant=(coeff_format="Q1.23",))
    end
    for policy in POLICIES, mode in ("NONE", "FRAC_OCTAVE", "ERB", "FDW")
        delay = policy == "low_delay" ? (target_delay_samples=150.0,) : (;)
        add!(c, group, wf, "measured_$(policy)_$(slug(mode))"; spec=(target="harman", band_low_hz=30.0, band_high_hz=16000.0, max_boost_db=6.0, max_cut_db=-12.0,
                align_band_hz=[500.0, 2000.0], measurement=(file="headphone.csv", phase_unit="deg"), phase=phase_block(policy), delay...),
            design=(n_taps=511, allow_large_order=true, eq_policy=(smoothing_mode=mode, smoothing_fraction=3.0, fdw_cycles=15.0, kirkeby_beta_inband=0.001, kirkeby_beta_outband=0.05,
                ref_level_dbfs=-18.0, headroom_db=1.5)), quant=(coeff_format="Q2.22",))
    end
    add!(c, group, wf, "eq_linear_every_target"; spec=(parametric_eq=[peq("peaking", "constant_q", "linear")], preamp_db=-6.0, phase=phase_block("linear")), design=(n_taps=1023, method="auto"),
        quant=(coeff_format="Q1.22", output_quantizer=(policy="tpdf_dither", target_bits=16, seed=7)), exports=FPGA)
end

function solver_cases!(c)
    group, wf = "Solvers", "FIR_SYNTHESIS"
    edges = ((0.10, 0.20), (0.20, 0.30), (0.40, 0.50))
    for n in (41, 61, 81), (wp, ws) in edges, (tag, irls) in (("ls", (;)), ("l4", (irls_iters=20, lp=4.0)), ("l10", (irls_iters=20, lp=10.0))), fmt in ("Q1.17", "Q1.23")
        add!(c, group, wf, "wls_$(tag)_n$(n)_wp$(wp)_$(slug(fmt))"; spec=(passband_edge=wp, stopband_edge=ws, min_stopband_atten_db=25.0, max_passband_ripple_db=1.0),
            design=(method="wls_qr", n_taps=n, pb_weight=1.0, sb_weight=4.0, irls...), quant=(coeff_format=fmt, IO...))
    end
    for n in (21, 33, 45), (wp, ws) in edges, fmt in ("Q1.17", "Q1.23")
        add!(c, group, wf, "autocorr_lp_n$(n)_wp$(wp)_$(slug(fmt))"; spec=(passband_edge=wp, stopband_edge=ws + 0.1, min_stopband_atten_db=30.0, max_passband_ripple_db=0.6),
            design=(method="convex_lp", n_taps=n, intersample_eps=1e-8), quant=(coeff_format=fmt, IO...))
    end
    for n in (15, 21), (wp, ws) in edges[2:3], fmt in ("Q1.17", "Q1.23")
        add!(c, group, wf, "autocorr_sdp_n$(n)_wp$(wp)_$(slug(fmt))"; spec=(passband_edge=wp, stopband_edge=ws + 0.15, min_stopband_atten_db=20.0, max_passband_ripple_db=0.6),
            design=(method="kyp_sdp", n_taps=n), quant=(coeff_format=fmt, IO...))
    end
    for n in (41, 61, 81), ratio in (0.3, 0.4, 0.5), (wp, ws) in edges[2:3], fmt in ("Q1.17", "Q1.23")
        add!(c, group, wf, "socp_n$(n)_delay$(ratio)_wp$(wp)_$(slug(fmt))"; spec=(passband_edge=wp, stopband_edge=ws, target_delay_samples=ratio * (n - 1), min_stopband_atten_db=20.0, max_passband_ripple_db=2.0),
            design=(method="convex_socp", n_taps=n, pb_weight=1.0, sb_weight=1.0), quant=(coeff_format=fmt, IO...))
    end
    for n in (15, 21), fmt in ("Q1.9", "Q1.11"), (wp, ws) in ((0.20, 0.40), (0.30, 0.50))
        add!(c, group, wf, "milp_n$(n)_wp$(wp)_$(slug(fmt))"; spec=(passband_edge=wp, stopband_edge=ws, min_stopband_atten_db=20.0, max_passband_ripple_db=1.5),
            design=(method="milp", n_taps=n, pb_weight=1.0, sb_weight=1.0, time_limit_s=5.0), quant=(coeff_format=fmt, IO...))
    end
    for n in (41, 61, 81), spt in (2, 3, 4), fmt in ("Q1.11", "Q1.15")
        add!(c, group, wf, "csd_n$(n)_spt$(spt)_$(slug(fmt))"; spec=(passband_edge=0.20, stopband_edge=0.30, min_stopband_atten_db=20.0, max_passband_ripple_db=1.5),
            design=(method="csd_local_search", n_taps=n, max_spt=spt, pb_weight=1.0, sb_weight=1.0), quant=(coeff_format=fmt, IO...))
    end
end

const SEARCH_LIMITS = (band_low_hz=20.0, band_high_hz=20000.0, max_erb_rms_error_db=6.0, min_stopband_atten_db=0.0, max_group_delay_ms=20.0,
    max_preringing_db=0.0, max_true_peak_dbtp=0.0, max_boost_db=8.0, max_cut_db=-14.0)
const EQ_POLICY = (smoothing_mode="ERB", smoothing_fraction=3.0, fdw_cycles=15.0, kirkeby_beta_inband=0.001, kirkeby_beta_outband=0.05, ref_level_dbfs=-18.0, headroom_db=1.5)
const CLASSES = ("LINEAR", "MINIMUM_KOLMOGOROV", "MINIMUM_DHCT", "MIXED_KIRKEBY", "APODIZING")

function search_cases!(c)
    group, wf = "Search", "FIR_SYNTHESIS"
    budget = (n_min=63, n_max=255, pop_size=16, f_calls_limit=48)
    for class in CLASSES, fmt in ("Q1.23", "Q1.31", "FLOAT32", "FLOAT64", "DS32")
        add!(c, group, wf, "search_$(slug(class))_$(slug(fmt))"; spec=(target="harman", SEARCH_LIMITS...), design=(method="sobol_qmc", phase_classes=[class], budget...), quant=(coeff_format=fmt,))
    end
    for (i, target) in enumerate(("flat", "harman", "diffuse_field")), class in CLASSES, method in ("sobol_qmc", "sobol_refine")
        add!(c, group, wf, "search_$(method)_$(target)_$(slug(class))"; spec=(target=target, SEARCH_LIMITS...), quant=(coeff_format="Q1.23", sparsity=(mode="none",)),
            design=(method=method, phase_classes=[class], n_objectives=isodd(i) ? 3 : 4, mcdm_weights=isodd(i) ? [0.4, 0.3, 0.3] : [0.3, 0.3, 0.2, 0.2],
                spectral_backend=("threads", "batched", "auto")[i], memetic_polish=i == 2, eq_policy=EQ_POLICY, budget...),
            exports=(targets=["manifest", "rust_no_std"], rust_layout="dense", fabric_clock_hz=98304000))
    end
    add!(c, group, wf, "search_measured"; spec=(target="harman", align_band_hz=[500.0, 2000.0], measurement=(file="headphone.csv", phase_unit="deg"), SEARCH_LIMITS...),
        design=(method="auto", phase_classes=collect(CLASSES), budget...), quant=(coeff_format="Q1.23", output_quantizer=(policy="round_half_to_even", target_bits=24)), exports=(targets=EVERY_FIR_TARGET,))
    for fmt in ("Q1.15", "Q1.17", "Q1.23"), zeros in (0.0, 0.2), (arch, layout) in (("PARALLEL", "sparse_unrolled"), ("TDM", "sparse_indexed"))
        add!(c, group, wf, "sparse_$(slug(fmt))_zeros$(zeros)_$(slug(arch))"; spec=(target="harman", SEARCH_LIMITS...), design=(method="sobol_qmc", n_min=15, n_max=64, pop_size=16, f_calls_limit=64, eq_policy=EQ_POLICY),
            quant=(coeff_format=fmt, sparsity=(mode="l1_reweighted", min_zeros=zeros)),
            exports=(targets=["manifest", "wav", "rust_no_std", "systemverilog"], rust_layout=layout, rtl_architecture=arch, module_name="sparse_fir", fabric_clock_hz=98304000))
    end
    add!(c, group, wf, "sparse_measured_threshold"; spec=(target="harman", align_band_hz=[500.0, 2000.0], measurement=(file="headphone.csv", phase_unit="deg"), SEARCH_LIMITS...),
        design=(method="sobol_refine", n_min=15, n_max=64, pop_size=16, f_calls_limit=64, mcdm_weights=[0.3, 0.3, 0.25, 0.15]), quant=(coeff_format="Q1.17", sparsity=(mode="l1_reweighted", threshold_db=-50.0)), exports=(rust_layout="auto", targets=["manifest", "rust_no_std"]))
end

function descent_cases!(c)
    group = "Gradient descent"
    limits = (band_low_hz=40.0, band_high_hz=16000.0, max_true_peak_dbtp=0.0, max_boost_db=6.0, max_cut_db=-6.0)
    for mode in ("minimum", "linear", "mixed"), positions in (1, 3, 5), fmt in ("Q1.23", "Q1.31")
        n = 1023
        add!(c, group, "FIR_SYNTHESIS", "room_$(mode)_p$(positions)_$(slug(fmt))"; spec=(target="FLAT", limits..., schroeder_hz=250.0, max_modal_boost_db=0.0, excursion_hpf_hz=60.0,
                max_group_delay_ms=30.0, max_preringing_db=mode == "minimum" ? -30.0 : 0.0, measurement=(synthetic_positions=positions, min_coherence=0.3)),
            design=(method="adjoint_grad", phase_mode=mode, n_taps=n, n_fft=4096, n_outer=2, iterations=60, spatial_variance_weight=0.5, allow_large_order=true,
                peak_anchor_index=mode == "minimum" ? 1 : 512), quant=(coeff_format=fmt,), exports=(targets=["manifest", "rust_no_std"], rust_layout="dense"))
    end
    add!(c, group, "FIR_SYNTHESIS", "room_measured_files"; spec=(target="harman", limits..., measurement=(files=["headphone.csv", "position2.csv"], weights=[1.0, 0.5])),
        design=(method="auto", n_taps=255, iterations=30, n_outer=2), quant=(coeff_format="Q1.23",))
    for par in ("pole_zero_polar", "cytomic_svf"), kind in KINDS, algorithm in ALGORITHMS
        add!(c, group, "IIR_SYNTHESIS", "iir_$(par)_$(kind)_$(algorithm)"; spec=(band_low_hz=30.0, band_high_hz=18000.0, max_erb_rms_error_db=2.0, preamp_db=-8.0, parametric_eq=[merge(peq(kind, algorithm, "minimum"; gain=5.0), kind == "notch" ? (gain_db=-20.0,) : (;))]),
            design=(method="adjoint_grad", parametrization=par, n_sections=4, iterations=300, n_starts=2, r_max=0.999), quant=(coeff_format="Q2.30",))
    end
    for requant in ("round_half_to_even", "truncate", "magnitude_truncation", "tpdf_dither"), overflow in ("symmetric_saturate", "twos_complement_saturate", "wrap_around"),
        feedback in ("none", "first_order", "second_order_exact", "second_order_integer")
        add!(c, group, "IIR_SYNTHESIS", "iir_$(requant)_$(first(split(overflow, '_')))_$(feedback)"; spec=(band_low_hz=30.0, band_high_hz=18000.0, preamp_db=-6.0, parametric_eq=[peq("peaking", "constant_q", "minimum"; fc=120.0)]),
            design=(method="auto", parametrization="pole_zero_polar", n_sections=2, minimum_phase=true, r_max=0.998, phase_weight=0.1, n_grid=256, iterations=200, n_starts=1),
            quant=(coeff_format="Q2.30", fixed_point_state_audit=(enabled=true, q_state="Q1.23", q_coeff="Q2.30", requant=requant, overflow=overflow, error_feedback=feedback)))
    end
    add!(c, group, "IIR_SYNTHESIS", "iir_rew_file"; spec=(rew_filters_file="filters.txt", band_low_hz=30.0, band_high_hz=18000.0), design=(n_sections=4, iterations=300), quant=(fixed_point_state_audit=true,),
        exports=(targets=["manifest", "wav", "txt", "rust_no_std", "latex"],))
    add!(c, group, "IIR_SYNTHESIS", "iir_measured"; spec=(target="harman", measurement=(file="headphone.csv",), max_boost_db=6.0, max_cut_db=-12.0, band_low_hz=40.0, band_high_hz=12000.0), design=(n_sections=8, iterations=300))
end

function multirate_cases!(c)
    group, wf = "Multirate", "MULTIRATE_FIR"
    for stages in 1:6, R in (4, 8, 16, 32), M in (1, 2)
        wp = M == 2 ? 0.20 : 0.30
        add!(c, group, wf, "cic_s$(stages)_r$(R)_m$(M)"; spec=(fs_hz=48000.0 * R, output_sample_rate_hz=48000, passband_edge=wp, stopband_edge=0.55, max_passband_ripple_db=0.5, min_stopband_atten_db=35.0,
                cic=(stages=stages, rate_change=R, diff_delay=M, input_bits=16)), design=(topology="cic_comp", n_taps=47, pb_weight=2.0, sb_weight=1.0), quant=(coeff_format="Q3.20", IO...))
    end
    for n in (15, 31, 47, 63), wp in (0.35, 0.40), fmt in ("Q1.17", "Q1.23")
        add!(c, group, wf, "halfband_n$(n)_wp$(wp)_$(slug(fmt))"; spec=(fs_hz=96000.0, output_sample_rate_hz=48000, passband_edge=wp, max_passband_ripple_db=0.6, min_stopband_atten_db=25.0),
            design=(topology="half_band", n_taps=n), quant=(coeff_format=fmt, IO...))
    end
    for (topo, wp, ws) in (("ifir", 0.04, 0.06), ("ifir", 0.05, 0.08), ("frm", 0.40, 0.42), ("frm", 0.30, 0.33), ("auto", 0.04, 0.06), ("auto", 0.40, 0.42)), (dp, ds) in ((0.01, 0.003), (0.02, 0.005)), fmt in ("Q1.17", "Q1.23")
        add!(c, group, wf, "$(topo)_wp$(wp)_ds$(ds)_$(slug(fmt))"; spec=(passband_edge=wp, stopband_edge=ws, min_stopband_atten_db=40.0, max_passband_ripple_db=0.6), design=(topology=topo, delta_p=dp, delta_s=ds), quant=(coeff_format=fmt, IO...))
    end
    add!(c, group, wf, "ifir_factor_4"; spec=(passband_edge=0.04, stopband_edge=0.08, min_stopband_atten_db=40.0), design=(topology="ifir", delta_p=0.01, delta_s=0.003, interpolation_factor=4), quant=(coeff_format="Q1.23",), exports=FPGA)
    for kind in ("kaiser", "albrecht"), taps in (96, 128), ratio in (0.2, 0.3)
        add!(c, group, wf, "sinc_$(kind)_$(taps)_$(ratio)"; spec=(fs_hz=44100.0, output_sample_rate_hz=48000), design=(topology="rational_sinc", window=(kind=kind,), taps_per_phase=taps, transition_ratio=ratio), quant=(coeff_format="Q1.23", IO...))
    end
    for (fin, fout, L, M) in ((48000, 96000, 2, 1), (96000, 48000, 1, 2), (48000, 32000, 2, 3), (32000, 48000, 3, 2), (48000, 44100, 147, 160)), atten in (60.0, 90.0)
        add!(c, group, wf, "sinc_$(fin)_$(fout)_$(Int(atten))db"; spec=(fs_hz=Float64(fin), output_sample_rate_hz=fout, interp_factor=L, decim_factor=M, min_stopband_atten_db=atten), design=(topology="rational_sinc", transition_ratio=0.2), quant=(coeff_format="Q1.23", IO...))
    end
    for dir in ("upsample", "downsample"), factor in (2, 4, 8, 16, 32), (fmt, atten) in (("Q1.23", 100.0), ("DS32", 160.0))
        add!(c, group, wf, "multistage_$(dir)_$(factor)x_$(slug(fmt))"; spec=(fs_hz=dir == "upsample" ? 48000.0 : 48000.0 * factor, direction=dir, rate_factor=factor, min_stopband_atten_db=atten), design=(topology="multistage",), quant=(coeff_format=fmt,))
    end
    for policy in ("round_half_to_even", "tpdf_dither", "psychoacoustic_noise_shaper"), bits in (16, 20, 24), dither in (true, false)
        add!(c, group, wf, "quantizer_$(policy)_$(bits)_$(dither)"; spec=(fs_hz=192000.0, direction="downsample", rate_factor=4, min_stopband_atten_db=100.0), design=(topology="multistage",),
            quant=(coeff_format="DS32", output_quantizer=(policy=policy, target_bits=bits, ntf_order=9, max_ntf_gain_db=14.0, dither=dither, seed=11)), exports=(targets=["manifest", "rust_no_std"],))
    end
end

function delay_cases!(c)
    group, wf = "Fractional delay", "FRACTIONAL_DELAY"
    for method in ("modified_farrow", "transposed_farrow"), n in (8, 10, 12), P in (3, 4, 5), alpha in (0.20, 0.30)
        add!(c, group, wf, "$(method)_n$(n)_p$(P)_wp$(alpha)"; spec=(fs_hz=method == "modified_farrow" ? 48000.0 : 96000.0, output_sample_rate_hz=method == "modified_farrow" ? 96000 : 44100, passband_edge=alpha, max_imaging_db=-40.0),
            design=(method=method, n_taps=n, farrow_degree=P, farrow_n_images=4), quant=(coeff_format="Q5.23", input_format="Q1.23", output_format="Q1.23"))
    end
    for P in 1:5, alpha in (0.10, 0.22)
        add!(c, group, wf, "lagrange_p$(P)_wp$(alpha)"; spec=(output_sample_rate_hz=44100, passband_edge=alpha), design=(method="lagrange_farrow", farrow_degree=P, farrow_n_images=4), quant=(coeff_format="Q5.23", input_format="Q1.23", output_format="Q1.23"))
    end
    for method in ("thiran_allpass", "wls_allpass"), N in 1:8, frac in (-0.4, 0.0, 0.4)
        add!(c, group, wf, "$(method)_n$(N)_$(frac)"; spec=(target_delay_samples=N + frac, passband_edge=0.6), design=(method=method, order=N))
    end
    for fs in (44100.0, 48000.0, 96000.0)
        add!(c, group, wf, "omoms5_$(Int(fs))"; spec=(fs_hz=fs,), design=(method="omoms5",), exports=(targets=["wav", "txt", "latex"],))
    end
end

function warped_cases!(c)
    group, wf = "Warped FIR", "WARPED_FIR"
    eq = [peq("peaking", "constant_q", "minimum"; fc=63.0, gain=-5.0, q=3.0), peq("high_shelf", "constant_q", "minimum"; fc=6000.0, gain=-2.0, q=0.7)]
    for lambda in (0.5, 0.766, 0.9, "bark"), n in (24, 48, 64), mode in ("minimum", "linear"), fmt in ("Q1.17", "Q1.23")
        add!(c, group, wf, "warped_l$(lambda)_n$(n)_$(mode)_$(slug(fmt))"; spec=(band_low_hz=30.0, band_high_hz=18000.0, parametric_eq=eq, preamp_db=-1.0), design=(lambda=lambda, n_taps=n, phase_mode=mode, n_grid=512, use_wls_qr=true), quant=(coeff_format=fmt, lambda_format="Q1.23"))
    end
    add!(c, group, wf, "warped_measured"; spec=(target="harman", measurement=(file="headphone.csv",), max_boost_db=6.0, max_cut_db=-12.0, band_low_hz=40.0, band_high_hz=16000.0, max_erb_rms_error_db=6.0), design=(n_taps=64, use_wls_qr=false),
        exports=(targets=["manifest", "wav", "txt", "rust_no_std", "latex"],))
end

function workbench_cases!(c)
    group, wf = "Acoustic workbench", "ACOUSTIC_WORKBENCH"
    band = (band_low_hz=20.0, band_high_hz=20000.0)
    for window in PhaseCraft.WindowCatalog.list_supported_windows(), mode in ("linear", "minimum")
        add!(c, group, wf, "window_$(window)_$(mode)"; spec=(band..., preamp_db=-6.0, parametric_eq=[peq("peaking", "raised_cosine", mode; fc=2000.0, gain=4.0)]),
            design=(method="windowed", n_taps=511, window=(kind=string(window), beta=8.0, atten_db=80.0, alpha=0.5, nw=3.0)))
    end
    for method in ("auto", "windowed", "iterative_wls_irls", "minphase_kolmogorov", "minphase_dhct"), n in (255, 511), fmt in ("Q2.22", "Q4.20")
        add!(c, group, wf, "method_$(method)_n$(n)_$(slug(fmt))"; spec=(band..., preamp_db=-6.0, parametric_eq=[peq("peaking", "raised_cosine", "minimum"; fc=2000.0, gain=4.0)]), design=(method=method, n_taps=n), quant=(coeff_format=fmt,))
    end
    for kind in KINDS, algorithm in ALGORITHMS, mode in ("linear", "minimum")
        add!(c, group, wf, "wbeq_$(kind)_$(algorithm)_$(mode)"; spec=(band..., preamp_db=-6.0, parametric_eq=[peq(kind, algorithm, mode; gain=5.0)]), design=(n_taps=1025,))
    end
    for family in ("butterworth", "linkwitz_riley", "bessel", "brickwall", "hermite_c2", "horbach_keele"), pass in ("low_pass", "high_pass", "band_pass"), order in (2, 4), mode in ("linear", "minimum")
        mode == "minimum" && family in LINEAR_PHASE_ONLY && continue
        extra = merge(pass == "band_pass" ? (fc_high_hz=5000.0,) : (;), family == "horbach_keele" ? (hk_ratio=1.5, hk_atten_db=-6.0) : (;))
        add!(c, group, wf, "xo_$(family)_$(pass)_$(order)_$(mode)"; spec=(band..., crossovers=[(family=family, pass_type=pass, order=order, fc_hz=1500.0, phase_mode=mode, extra...)]), design=(n_taps=1025,))
    end
    for order in (1, 2), q in (0.5, 0.707, 2.0), invert in (true, false)
        add!(c, group, wf, "allpass_o$(order)_q$(q)_$(invert)"; spec=(band..., allpass_sections=[(order=order, fc_hz=800.0, q=q, invert_phase=invert)]), design=(n_taps=1025,))
    end
    for mode in ("linear", "minimum"), clamp in (true, false)
        add!(c, group, wf, "linkwitz_$(mode)_$(clamp)"; spec=(band..., preamp_db=-15.0, linkwitz_transforms=[(f0_hz=80.0, q0=0.9, fp_hz=45.0, qp=0.7071, phase_mode=mode, max_boost_db=15.0, clamp_boost=clamp)]), design=(n_taps=2049,))
    end
    for kind in ("phase_bell", "phase_shelf", "group_delay_bell"), shape in ("raised_cosine", "gaussian"), q in (1.0, 2.0)
        amount = kind == "group_delay_bell" ? (delay_ms=1.0,) : (phase_deg=-60.0,)
        add!(c, group, wf, "$(kind)_$(shape)_q$(q)"; spec=(band..., preamp_db=-3.0, max_induced_gd_ms=5.0, parametric_phase=[(kind=kind, fc_hz=700.0, q=q, shape=shape, enabled=true, amount...)]), design=(n_taps=1025,))
    end
    names = ["low", "mid", "high", "air"]
    for family in ("linkwitz_riley", "butterworth", "bessel", "brickwall", "hermite_c2", "horbach_keele"), n_ways in 2:4, mode in ("linear", "minimum")
        mode == "minimum" && family in LINEAR_PHASE_ONLY && continue
        add!(c, group, wf, "ways$(n_ways)_$(family)_$(mode)"; spec=(band..., multiway_crossover=(crossover_freqs_hz=[400.0, 2500.0, 9000.0][1:(n_ways-1)], family=family, order=4, ways=[(name=names[i],) for i in 1:n_ways])),
            design=(n_taps=1025, phase_mode=mode))
    end
    add!(c, group, wf, "ways2_every_option"; spec=(band..., max_sum_ripple_db=20.0, multiway_crossover=(crossover_freqs_hz=[1500.0], family="linkwitz_riley", order=4, ways=[
            (name="woofer", gain_db=-2.0, acoustic_delay_ms=0.0, polarity_invert=false, parametric_eq=[peq("peaking", "constant_q", "linear"; fc=200.0, gain=-3.0)], linkwitz_transforms=[(f0_hz=80.0, q0=0.9, fp_hz=60.0, qp=0.7071)]),
            (name="tweeter", gain_db=-3.0, acoustic_delay_ms=0.1, polarity_invert=false, parametric_phase=[(kind="phase_bell", fc_hz=5000.0, phase_deg=20.0, q=2.0)])])),
        design=(method="windowed", n_taps=1025, n_fft=8192, phase_mode="linear", window=(kind="tukey", beta=6.5, alpha=0.25)), quant=(coeff_format="Q2.22",), exports=(targets=EVERY_FIR_TARGET, rust_layout="dense"))
    for (i, model) in enumerate(("raised_cosine", "bendat_piersol"))
        add!(c, group, wf, "measured_$(model)"; spec=(band..., preamp_db=-6.0, parametric_eq=[peq("peaking", "raised_cosine", "linear"; gain=3.0)], measurement=(file="headphone.csv", min_coherence=0.7, coherence_transition=0.1, coherence_model=model, coherence_n_averages=16,
            max_phase_std_deg=10.0, excess_phase_bulk_delay_ms=0.0, excess_phase_alpha=0.75, excess_phase_fdw_cycles=6.0)), design=(n_taps=1025,))
    end
    add!(c, group, wf, "measured_impulse_gated"; spec=(band..., preamp_db=-6.0, parametric_eq=[peq("peaking", "raised_cosine", "linear"; gain=3.0)], measurement=(file="impulse.wav", ir_channel=1, ir_gate_left_ms=1.0, ir_gate_right_ms=10.0)), design=(n_taps=1025,))
    add!(c, group, wf, "every_planner_option"; spec=(band..., preamp_db=-6.0, max_group_delay_ms=60.0, rew_filters_file="filters.txt", target_sample_rates_hz=[44100.0, 96000.0]),
        design=(method="windowed", auto_taps=true, auto_fft=true, f_res_hz=40.0, window=(kind="kaiser", beta=8.0)), exports=(targets=EVERY_FIR_TARGET, rust_layout="dense"))
end

"""For each design route, its first recipe with the export and quantization options that the other recipes leave out."""
function every_option_cases(cases)
    extra = Dict("fabric_clock_hz" => 98304000, "silicon_families" => ALL_FAMILIES, "latex_style" => "abnt_ptbr", "project_scope" => "OPENSTRATA")
    out = Dict{Symbol, AtlasCase}()
    for case in cases
        d = PhaseCraft.RecipeRunner.normalize_recipe(case.recipe)
        route = PhaseCraft.RecipeRunner._recipe_route(d["workflow"], d, d["design"]["resolved_method"])
        haskey(out, route) && continue
        reads = PhaseCraft.RecipeRunner.RECIPE_ROUTES[route]
        r = deepcopy(case.recipe)
        r["name"] = "options_$route"
        r["design"]["seed"] = 5
        "allow_large_order" in reads["design"] && (r["design"]["allow_large_order"] = true)
        r["quantization"]["output_quantizer"] = Dict{String, Any}("policy" => "tpdf_dither", "target_bits" => 16)
        foreach(k -> k in reads["export"] && (r["export"][k] = extra[k]), keys(extra))
        r["export"]["targets"] = union(r["export"]["targets"], route === :omoms5 ? ["latex"] : ["manifest", "wav", "txt", "latex"])
        out[route] = AtlasCase("Export options", r["name"], r)
    end
    return [out[k] for k in sort!(collect(keys(out)))]
end

function atlas_cases()
    c = AtlasCase[]
    for f! in (phase_policy_cases!, solver_cases!, search_cases!, descent_cases!, multirate_cases!, delay_cases!, warped_cases!, workbench_cases!)
        f!(c)
    end
    # One case per license, scope and rust layout, on a filter that compiles in milliseconds
    for license in ("MPL-2.0", "CERN-OHL-W-2.0", "GPL-3.0-or-later", "Apache-2.0"), scope in ("OPENSTRATA", "TESSERASYN", "SHARED"), layout in ("auto", "dense")
        add!(c, "Export options", "FIR_SYNTHESIS", "export_$(slug(license))_$(slug(scope))_$(layout)"; spec=(passband_edge=0.2, stopband_edge=0.4), design=(method="wls_qr", n_taps=31, seed=3), quant=(coeff_format="Q1.17", IO...),
            exports=merge(FPGA, (spdx_license=license, project_scope=scope, rust_layout=layout, latex_style=layout == "auto" ? "ieee_en" : "abnt_ptbr")))
    end
    append!(c, every_option_cases(c))
    add!(c, "Export options", "FIR_SYNTHESIS", "export_plots"; spec=(passband_edge=0.2, stopband_edge=0.4), design=(method="wls_qr", n_taps=31), quant=(coeff_format="Q1.17",), exports=(targets=["manifest", "plots"],))
    add!(c, "Search", "FIR_SYNTHESIS", "search_measured_radians"; spec=(target="harman", align_band_hz=[500.0, 2000.0], measurement=(file="headphone_rad.csv", phase_unit="rad"), SEARCH_LIMITS...),
        design=(method="sobol_qmc", phase_classes=["LINEAR"], n_min=63, n_max=255, f_calls_limit=48, pop_size=16), quant=(coeff_format="Q1.23",))
    # Sparse designs in the formats that the search above leaves out, with samples of their own in one of them. Here so that the filters keep their numbers
    for (fmt, more, exports) in (("Q1.31", (;), (targets=EVERY_FIR_TARGET, rtl_architecture="PARALLEL")), ("Q1.31", (input_format="Q1.16",), (targets=EVERY_FIR_TARGET, rtl_architecture="TDM")),
        ((f, (;), (targets=["manifest", "wav", "txt", "rust_no_std", "rust_ds32", "latex"],)) for f in ("FLOAT32", "FLOAT64", "DS32"))...)
        add!(c, "Search", "FIR_SYNTHESIS", "sparse_$(slug(fmt))$(isempty(more) ? "" : "_$(slug(more.input_format))_samples")"; spec=(target="harman", SEARCH_LIMITS...),
            design=(method="sobol_qmc", n_min=15, n_max=64, pop_size=16, f_calls_limit=64, eq_policy=EQ_POLICY), quant=(coeff_format=fmt, sparsity=(mode="l1_reweighted", min_zeros=0.2), more...), exports=exports)
    end
    allunique(x.name for x in c) || error("repeated names: ", [x.name for x in c if count(y -> y.name == x.name, c) > 1])
    return c
end
