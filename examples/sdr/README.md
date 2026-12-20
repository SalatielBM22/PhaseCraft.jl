<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Programmatic SDR Examples (`examples/sdr/`)

`PulseShapingAndPFB.jl` (`design_rrc_filter`, `design_nyquist_m_filter`, `design_pfb_channelizer`, `run_pfb_analysis`, and `pfb_to_manifest_v0`) remains a fully tested, exported Julia API inside `PhaseCraft.jl`. To keep the official declarative CLI catalog tightly focused on 13 deterministic workflows, the former `PULSE_SHAPING_RRC` and `PFB_CHANNELIZER` CLI recipes live here as standalone Julia scripts:

| Script | API Demonstrated | Run Command |
| :--- | :--- | :--- |
| [`rrc_pulse_shaping_sdr.jl`](rrc_pulse_shaping_sdr.jl) | Root-Raised Cosine (`sps = 8`, `α = 0.25`, `span = 12`, `Q1.23`) and exact zero-ISI Nyquist-4 pulse shaping | `julia --project=. examples/sdr/rrc_pulse_shaping_sdr.jl` |
| [`pfb_channelizer_16ch.jl`](pfb_channelizer_16ch.jl) | 16-channel DFT-polyphase filter bank channelizer (`K = 8`, `Q1.17`, optional `FIR_POLYPHASE` `v0.1.0` manifest output) | `julia --project=. examples/sdr/pfb_channelizer_16ch.jl` |

All mathematical invariants and post-quantization checks are exercised continuously in [`test/test_sdr_pfb_and_iir_limit_cycles.jl`](../../test/test_sdr_pfb_and_iir_limit_cycles.jl).
