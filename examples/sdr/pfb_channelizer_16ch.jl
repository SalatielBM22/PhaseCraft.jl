# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: Apache-2.0
# Programmatic example: 16-channel DFT-Polyphase Filter Bank (PFB) channelizer
# (Harris, Dick & Rice, 2003; Vaidyanathan, 1993)
# Run: julia --project=. examples/sdr/pfb_channelizer_16ch.jl [out_dir]

using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.ManifestV0Exporter: write_manifest_v0
using PhaseCraft.PulseShapingAndPFB: design_pfb_channelizer, pfb_to_manifest_v0

function main(out_dir::Union{Nothing, AbstractString}=nothing)
    res = design_pfb_channelizer(
        16, 8;
        passband_frac=0.80,
        stopband_atten_db=70.0,
        oversample_factor=1,
        coeff_format=QFormatSpec(1, 17),
    )
    println("PFB Channelizer (M=$(res.n_channels), K=$(res.taps_per_channel), Q1.17)")
    println("  Channel ripple: $(round(res.channel_ripple_db; digits=3)) dB")
    println("  Adjacent-channel rejection: $(round(res.adjacent_channel_rejection_db; digits=2)) dB")
    println("  End-to-end alias isolation: $(round(res.alias_isolation_db; digits=2)) dB")
    println("  Analysis sum ripple: $(round(res.analysis_sum_ripple_db; digits=3)) dB")

    if out_dir !== nothing
        mkpath(out_dir)
        m = pfb_to_manifest_v0(
            res;
            fs_hz=30_720_000.0,
            manifest_id="pfb_channelizer_16ch_v0",
            project_scope="SHARED",
            input_format=QFormatSpec(1, 15),
            output_format=QFormatSpec(1, 23),
            fabric_clock_hz=122_880_000,
            silicon_families=["XC7A50T", "LFE5U_45F"],
        )
        p = write_manifest_v0(joinpath(out_dir, "pfb_channelizer_16ch.manifest.json"), m)
        println("  Manifest written: $p")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? nothing : ARGS[1])
end
