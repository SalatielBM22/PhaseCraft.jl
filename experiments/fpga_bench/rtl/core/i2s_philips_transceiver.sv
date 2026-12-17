// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0
// Vendor-neutral IEEE 1800-2017 full-duplex Philips I2S master transceiver (24-bit, 48 kHz).
// Single synchronous clock domain: clk_mclk = 256 * fs (12.288 MHz @ 48 kHz).
//   BCLK  = MCLK / 4   = 64 * fs (3.072 MHz, 32 BCLK slots per channel)
//   LRCLK = MCLK / 256 = fs      (48.000 kHz, 0 = Left, 1 = Right)
// Exact Philips I2S framing: MSB begins 1 BCLK cycle after each LRCLK edge (slot 1..24).
// Compatible with PCM1808 ADC (slave, MD1=0, MD0=0, FMT=0) and PCM5102A DAC (FMT=0, SCK=MCLK).
`timescale 1ns/1ps

module i2s_philips_transceiver (
    input  logic               clk_mclk,
    input  logic               rst_n,

    // Physical I2S serial interface (driven/sampled synchronously from clk_mclk)
    output logic               i2s_bclk_o,
    output logic               i2s_lrclk_o,
    input  logic               adc_dout_i,
    output logic               dac_din_o,

    // Parallel 24-bit signed audio frame interface (Q1.23, 1-cycle pulse per stereo frame)
    output logic               rx_valid_o,
    output logic signed [23:0] rx_left_o,
    output logic signed [23:0] rx_right_o,

    input  logic               tx_valid_i,
    input  logic signed [23:0] tx_left_i,
    input  logic signed [23:0] tx_right_i
);

    // Master frame counter: div_cnt[7] = LRCLK, div_cnt[6:2] = slot (0..31), div_cnt[1] = BCLK
    logic [7:0] div_cnt;
    logic       lrclk_cur;
    logic [4:0] slot_cur;
    logic [1:0] sub_cur;

    // 2-FF input synchronizer on external ADC_DOUT to prevent metastability
    (* ASYNC_REG = "TRUE" *) logic adc_sync_0;
    (* ASYNC_REG = "TRUE" *) logic adc_sync_1;

    logic [23:0] rx_shift_l;
    logic [23:0] rx_shift_r;

    // Double-buffered TX holding registers (latched on tx_valid_i, loaded into shifter on frame start)
    logic signed [23:0] tx_hold_l;
    logic signed [23:0] tx_hold_r;
    logic [23:0]        tx_active_l;
    logic [23:0]        tx_active_r;

    assign lrclk_cur = div_cnt[7];
    assign slot_cur  = div_cnt[6:2];
    assign sub_cur   = div_cnt[1:0];

    always_ff @(posedge clk_mclk) begin
        if (!rst_n) begin
            div_cnt     <= 8'd0;
            i2s_bclk_o  <= 1'b0;
            i2s_lrclk_o <= 1'b0;
            dac_din_o   <= 1'b0;
            adc_sync_0  <= 1'b0;
            adc_sync_1  <= 1'b0;
            rx_shift_l  <= 24'd0;
            rx_shift_r  <= 24'd0;
            rx_valid_o  <= 1'b0;
            rx_left_o   <= 24'sd0;
            rx_right_o  <= 24'sd0;
            tx_hold_l   <= 24'sd0;
            tx_hold_r   <= 24'sd0;
            tx_active_l <= 24'd0;
            tx_active_r <= 24'd0;
        end else begin
            // Default single-cycle pulse
            rx_valid_o <= 1'b0;

            // Advance 256-cycle frame counter
            div_cnt <= div_cnt + 8'd1;

            // Synchronize external PCM1808 serial data
            adc_sync_0 <= adc_dout_i;
            adc_sync_1 <= adc_sync_0;

            // Capture processed audio whenever DSP pipeline pulses tx_valid_i
            if (tx_valid_i) begin
                tx_hold_l <= tx_left_i;
                tx_hold_r <= tx_right_i;
            end

            // Drive registered BCLK and LRCLK outputs (zero combinational glitches)
            // Note: next state of div_cnt determines outputs so LRCLK & DAC_DIN change on BCLK falling edge
            i2s_bclk_o  <= div_cnt[1];
            i2s_lrclk_o <= div_cnt[7];

            // -----------------------------------------------------------------
            // RX: Sample PCM1808 ADC_DOUT mid-high of BCLK (sub_cur == 2'b11)
            // Because of 2-FF sync + registered BCLK, slot 1..24 captures bits 23..0.
            // -----------------------------------------------------------------
            if (sub_cur == 2'b11) begin
                if (slot_cur >= 5'd1 && slot_cur <= 5'd24) begin
                    if (!lrclk_cur) begin
                        rx_shift_l <= {rx_shift_l[22:0], adc_sync_1};
                    end else begin
                        rx_shift_r <= {rx_shift_r[22:0], adc_sync_1};
                    end
                end
            end

            // Emit completed stereo sample at slot 25 of Right channel (27 MCLK cycles slack before next frame)
            if (lrclk_cur && (slot_cur == 5'd25) && (sub_cur == 2'b00)) begin
                rx_left_o  <= $signed(rx_shift_l);
                rx_right_o <= $signed(rx_shift_r);
                rx_valid_o <= 1'b1;
            end

            // -----------------------------------------------------------------
            // TX: Update PCM5102A DAC_DIN synchronously on exact BCLK falling edge
            // (sub_cur == 2'b00, where i2s_bclk_o transitions 1 -> 0).
            // Gives symmetric 2-MCLK (162.8 ns) setup & hold margin around BCLK rising edge.
            // Slot 0 = Philips 1-BCLK delay (0); Slots 1..24 = MSB..LSB.
            // -----------------------------------------------------------------
            if (sub_cur == 2'b00) begin
                if (slot_cur == 5'd0) begin
                    dac_din_o <= 1'b0;
                    if (!lrclk_cur) begin
                        tx_active_l <= tx_hold_l;
                        tx_active_r <= tx_hold_r;
                    end
                end else if (slot_cur <= 5'd24) begin
                    if (!lrclk_cur) begin
                        dac_din_o   <= tx_active_l[23];
                        tx_active_l <= {tx_active_l[22:0], 1'b0};
                    end else begin
                        dac_din_o   <= tx_active_r[23];
                        tx_active_r <= {tx_active_r[22:0], 1'b0};
                    end
                end else begin
                    dac_din_o <= 1'b0;
                end
            end
        end
    end

endmodule
