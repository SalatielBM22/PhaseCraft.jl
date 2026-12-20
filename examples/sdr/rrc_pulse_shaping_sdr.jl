# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: Apache-2.0
# Programmatic example: Root-Raised Cosine (RRC) and Nyquist M-th band pulse shaping
# Run: julia --project=. examples/sdr/rrc_pulse_shaping_sdr.jl

using PhaseCraft.FixedPoint: QFormatSpec
using PhaseCraft.PulseShapingAndPFB: design_rrc_filter, design_nyquist_m_filter

function main()
    q_coeff = QFormatSpec(1, 23)
    rrc = design_rrc_filter(8, 0.25, 12; window_kind=:rectangular, coeff_format=q_coeff)
    mq = rrc.metrics_q
    println("RRC (sps=$(rrc.sps), alpha=$(rrc.rolloff), span=$(rrc.span_symbols), N=$(length(rrc.taps_int)), Q1.23)")
    println("  Peak ISI: $(round(mq.peak_isi_db; digits=2)) dB | RMS ISI: $(round(mq.rms_isi_db; digits=2)) dB")
    println("  Eye opening: $(round(mq.eye_opening_ratio; digits=4)) | Stopband: $(round(mq.stopband_atten_db; digits=2)) dB | ACLR: $(round(mq.aclr_db; digits=2)) dB")

    nyq = design_nyquist_m_filter(4, 0.25, 8; coeff_format=q_coeff)
    println("Nyquist-4 (N=$(length(nyq.taps_int)), Q1.23)")
    println("  Peak ISI (linear): $(nyq.metrics_q.peak_isi_linear) | Stopband: $(round(nyq.metrics_q.stopband_atten_db; digits=2)) dB")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
