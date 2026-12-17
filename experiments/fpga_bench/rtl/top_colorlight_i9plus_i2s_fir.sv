// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0
// Top-level HIL audio bench wrapper for Muse Lab Colorlight i9+ v6.1 (XC7A50T-FGG484).
// Front-end: PCM1808 (24-bit I2S ADC, slave) + PCM5102A (24-bit I2S DAC).
// Instantiates an UNMODIFIED PhaseCraft.jl `*_fir.sv` module via `audio_fir_bypass_core`.
//
// LED D2 (pin A18, active-low) status:
//   - Off / solid: MMCM unlocked or in reset
//   - Slow blink (~1 Hz):  FIR filter ACTIVE (Bypass = 0)
//   - Fast blink (~4 Hz):  BYPASS mode ACTIVE (Bypass = 1)
`timescale 1ns/1ps

module top_colorlight_i9plus_i2s_fir #(
    parameter int FIR_INPUT_W       = 24,
    parameter int FIR_OUTPUT_W      = 24,
    parameter bit STEREO_ENABLE     = 1'b0,
    parameter bit BYPASS_ACTIVE_LOW = 1'b0
) (
    input  logic clk_25m_i,     // 25 MHz oscillator (ball K4)
    input  logic rst_btn_n_i,   // External active-low reset button (pull-up in XDC)
    input  logic bypass_sw_i,   // Physical Bypass A/B switch (0 = Filter, 1 = Bypass)

    // Shared Philips I2S master clocks -> wire to both PCM1808 (SCKI/BCK/LRCK) and PCM5102A (SCK/BCK/LRCK)
    output logic i2s_mclk_o,
    output logic i2s_bclk_o,
    output logic i2s_lrclk_o,

    // Serial data lines
    input  logic adc_dout_i,    // From PCM1808 DOUT
    output logic dac_din_o,     // To PCM5102A DIN

    // Status indicators
    output logic led_d2_n_o,       // Onboard LED D2 (ball A18, active-low)
    output logic bypass_status_o   // High when Bypass A/B is active (optional bench LED / scope trigger)
);

    logic               clk_mclk;
    logic               rst_n;
    logic               mmcm_locked;
    logic               bypass_active;
    logic               clip_pulse;

    logic               rx_valid;
    logic signed [23:0] rx_left;
    logic signed [23:0] rx_right;
    logic               tx_valid;
    logic signed [23:0] tx_left;
    logic signed [23:0] tx_right;

    xc7_clk_rst_12m288 u_clk_rst (
        .clk_25m_i     (clk_25m_i),
        .ext_rst_n_i   (rst_btn_n_i),
        .clk_mclk_o    (clk_mclk),
        .mclk_pad_o    (i2s_mclk_o),
        .rst_n_o       (rst_n),
        .mmcm_locked_o (mmcm_locked)
    );

    i2s_philips_transceiver u_i2s (
        .clk_mclk    (clk_mclk),
        .rst_n       (rst_n),
        .i2s_bclk_o  (i2s_bclk_o),
        .i2s_lrclk_o (i2s_lrclk_o),
        .adc_dout_i  (adc_dout_i),
        .dac_din_o   (dac_din_o),
        .rx_valid_o  (rx_valid),
        .rx_left_o   (rx_left),
        .rx_right_o  (rx_right),
        .tx_valid_i  (tx_valid),
        .tx_left_i   (tx_left),
        .tx_right_i  (tx_right)
    );

    audio_fir_bypass_core #(
        .FIR_INPUT_W       (FIR_INPUT_W),
        .FIR_OUTPUT_W      (FIR_OUTPUT_W),
        .STEREO_ENABLE     (STEREO_ENABLE),
        .BYPASS_ACTIVE_LOW (BYPASS_ACTIVE_LOW),
        .DEBOUNCE_BITS     (18)
    ) u_dsp_core (
        .clk_mclk        (clk_mclk),
        .rst_n           (rst_n),
        .bypass_sw_i     (bypass_sw_i),
        .bypass_active_o (bypass_active),
        .rx_valid_i      (rx_valid),
        .rx_left_i       (rx_left),
        .rx_right_i      (rx_right),
        .tx_valid_o      (tx_valid),
        .tx_left_o       (tx_left),
        .tx_right_o      (tx_right),
        .clip_pulse_o    (clip_pulse)
    );

    // Heartbeat LED (~0.73 Hz filter active, ~2.93 Hz bypass active)
    logic [23:0] hb_cnt;
    always_ff @(posedge clk_mclk) begin
        if (!rst_n) begin
            hb_cnt <= 24'd0;
        end else begin
            hb_cnt <= hb_cnt + 24'd1;
        end
    end

    assign bypass_status_o = bypass_active;
    assign led_d2_n_o      = mmcm_locked ? ~(bypass_active ? hb_cnt[21] : hb_cnt[23]) : 1'b1;

endmodule
