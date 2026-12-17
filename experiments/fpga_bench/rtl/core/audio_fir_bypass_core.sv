// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0
// Vendor-neutral audio DSP datapath wrapping an UNMODIFIED PhaseCraft.jl `*_fir.sv` module
// with a latency-matched physical Bypass A/B switch (0.000-sample relative bypass delay).
//
// Compile-time hook:
//   -DPHASECRAFT_FIR_MODULE=<module_name>  (default: phasecraft_fir)
//   FIR_INPUT_W / FIR_OUTPUT_W must match the generated *_fir.sv parameters (default: 24 for Q1.23).
`timescale 1ns/1ps

`ifndef PHASECRAFT_FIR_MODULE
`define PHASECRAFT_FIR_MODULE phasecraft_fir
`endif

module audio_fir_bypass_core #(
    parameter int FIR_INPUT_W    = 24,
    parameter int FIR_OUTPUT_W   = 24,
    parameter bit STEREO_ENABLE  = 1'b0, // 0: mono L filtered (R mirrors L or bypass); 1: dual FIR L+R
    parameter bit BYPASS_ACTIVE_LOW = 1'b0,
    parameter int DEBOUNCE_BITS  = 18    // ~21 ms debounce @ 12.288 MHz (set to 2 in fast sim)
) (
    input  logic               clk_mclk,
    input  logic               rst_n,

    // Asynchronous physical Bypass A/B toggle switch
    input  logic               bypass_sw_i,
    output logic               bypass_active_o,

    // Parallel 24-bit signed audio streams from/to i2s_philips_transceiver
    input  logic               rx_valid_i,
    input  logic signed [23:0] rx_left_i,
    input  logic signed [23:0] rx_right_i,

    output logic               tx_valid_o,
    output logic signed [23:0] tx_left_o,
    output logic signed [23:0] tx_right_o,

    // Diagnostic saturation / peak clip sticky pulse
    output logic               clip_pulse_o
);

    // -------------------------------------------------------------------------
    // 1. 2-FF CDC synchronizer + counter debounce for mechanical Bypass switch
    // -------------------------------------------------------------------------
    (* ASYNC_REG = "TRUE" *) logic sw_sync_0;
    (* ASYNC_REG = "TRUE" *) logic sw_sync_1;
    logic                     sw_raw;
    logic                     sw_stable;
    logic [DEBOUNCE_BITS-1:0] db_cnt;

    assign sw_raw = BYPASS_ACTIVE_LOW ? ~sw_sync_1 : sw_sync_1;
    assign bypass_active_o = sw_stable;

    always_ff @(posedge clk_mclk) begin
        if (!rst_n) begin
            sw_sync_0 <= BYPASS_ACTIVE_LOW ? 1'b1 : 1'b0;
            sw_sync_1 <= BYPASS_ACTIVE_LOW ? 1'b1 : 1'b0;
            sw_stable <= 1'b0;
            db_cnt    <= '0;
        end else begin
            sw_sync_0 <= bypass_sw_i;
            sw_sync_1 <= sw_sync_0;
            if (sw_raw == sw_stable) begin
                db_cnt <= '0;
            end else if (&db_cnt) begin
                sw_stable <= sw_raw;
                db_cnt    <= '0;
            end else begin
                db_cnt <= db_cnt + 1'b1;
            end
        end
    end

    // -------------------------------------------------------------------------
    // 2. MSB-aligned width adaptation between 24-bit I2S (Q1.23) and FIR_INPUT_W
    // -------------------------------------------------------------------------
    logic signed [FIR_INPUT_W-1:0] fir_in_l;
    logic signed [FIR_INPUT_W-1:0] fir_in_r;

    generate
        if (FIR_INPUT_W == 24) begin : gen_in24
            assign fir_in_l = rx_left_i;
            assign fir_in_r = rx_right_i;
        end else if (FIR_INPUT_W < 24) begin : gen_in_narrow
            // Convergent half-to-even rounding from 24-bit to FIR_INPUT_W
            localparam int DROP = 24 - FIR_INPUT_W;
            logic l_g, l_r, l_s, l_up;
            logic r_g, r_r, r_s, r_up;
            logic signed [FIR_INPUT_W:0] l_ext, r_ext;
            localparam logic signed [FIR_INPUT_W:0] IN_MAX = (1 << (FIR_INPUT_W - 1)) - 1;
            localparam logic signed [FIR_INPUT_W:0] IN_MIN = -(1 << (FIR_INPUT_W - 1));
            always_comb begin
                l_g  = rx_left_i[DROP];
                l_r  = rx_left_i[DROP-1];
                l_s  = (DROP >= 2) ? (|rx_left_i[DROP-2:0]) : 1'b0;
                l_up = l_r & (l_s | l_g);
                l_ext = $signed({rx_left_i[23], rx_left_i[23:DROP]}) + $signed({{(FIR_INPUT_W){1'b0}}, l_up});
                fir_in_l = (l_ext > IN_MAX) ? IN_MAX[FIR_INPUT_W-1:0] :
                           (l_ext < IN_MIN) ? IN_MIN[FIR_INPUT_W-1:0] : l_ext[FIR_INPUT_W-1:0];

                r_g  = rx_right_i[DROP];
                r_r  = rx_right_i[DROP-1];
                r_s  = (DROP >= 2) ? (|rx_right_i[DROP-2:0]) : 1'b0;
                r_up = r_r & (r_s | r_g);
                r_ext = $signed({rx_right_i[23], rx_right_i[23:DROP]}) + $signed({{(FIR_INPUT_W){1'b0}}, r_up});
                fir_in_r = (r_ext > IN_MAX) ? IN_MAX[FIR_INPUT_W-1:0] :
                           (r_ext < IN_MIN) ? IN_MIN[FIR_INPUT_W-1:0] : r_ext[FIR_INPUT_W-1:0];
            end
        end else begin : gen_in_wide
            assign fir_in_l = $signed({rx_left_i, {(FIR_INPUT_W - 24){1'b0}}});
            assign fir_in_r = $signed({rx_right_i, {(FIR_INPUT_W - 24){1'b0}}});
        end
    endgenerate

    // -------------------------------------------------------------------------
    // 3. Untouched PhaseCraft.jl *_fir.sv instantiation (Left + optional Right)
    // -------------------------------------------------------------------------
    logic                           fir_out_valid_l;
    logic signed [FIR_OUTPUT_W-1:0] fir_out_l;
    logic                           fir_out_valid_r;
    logic signed [FIR_OUTPUT_W-1:0] fir_out_r;

    `PHASECRAFT_FIR_MODULE u_fir_left (
        .clk        (clk_mclk),
        .rst_n      (rst_n),
        .in_valid   (rx_valid_i),
        .in_sample  (fir_in_l),
        .out_valid  (fir_out_valid_l),
        .out_sample (fir_out_l)
    );

    generate
        if (STEREO_ENABLE) begin : gen_fir_right
            `PHASECRAFT_FIR_MODULE u_fir_right (
                .clk        (clk_mclk),
                .rst_n      (rst_n),
                .in_valid   (rx_valid_i),
                .in_sample  (fir_in_r),
                .out_valid  (fir_out_valid_r),
                .out_sample (fir_out_r)
            );
        end else begin : gen_mono_right
            assign fir_out_valid_r = fir_out_valid_l;
            assign fir_out_r       = fir_out_l;
        end
    endgenerate

    // Expand/align FIR_OUTPUT_W back to 24-bit Q1.23 DAC format
    logic signed [23:0] fir_out_l_24;
    logic signed [23:0] fir_out_r_24;
    generate
        if (FIR_OUTPUT_W == 24) begin : gen_out24
            assign fir_out_l_24 = fir_out_l;
            assign fir_out_r_24 = fir_out_r;
        end else if (FIR_OUTPUT_W < 24) begin : gen_out_narrow
            assign fir_out_l_24 = $signed({fir_out_l, {(24 - FIR_OUTPUT_W){1'b0}}});
            assign fir_out_r_24 = $signed({fir_out_r, {(24 - FIR_OUTPUT_W){1'b0}}});
        end else begin : gen_out_wide
            assign fir_out_l_24 = fir_out_l[FIR_OUTPUT_W-1 -: 24];
            assign fir_out_r_24 = fir_out_r[FIR_OUTPUT_W-1 -: 24];
        end
    endgenerate

    // -------------------------------------------------------------------------
    // 4. Latency-matched Bypass A/B mux
    //    Latches raw rx_{left,right}_i on rx_valid_i and emits on fir_out_valid_l
    //    so Bypass and Active Filter have 0.000-sample relative wrapper delay!
    // -------------------------------------------------------------------------
    logic signed [23:0] byp_hold_l;
    logic signed [23:0] byp_hold_r;
    logic               bypass_frame;

    always_ff @(posedge clk_mclk) begin
        if (!rst_n) begin
            byp_hold_l   <= 24'sd0;
            byp_hold_r   <= 24'sd0;
            bypass_frame <= 1'b0;
            tx_valid_o   <= 1'b0;
            tx_left_o    <= 24'sd0;
            tx_right_o   <= 24'sd0;
            clip_pulse_o <= 1'b0;
        end else begin
            tx_valid_o   <= 1'b0;
            clip_pulse_o <= 1'b0;

            if (rx_valid_i) begin
                byp_hold_l   <= rx_left_i;
                byp_hold_r   <= rx_right_i;
                bypass_frame <= sw_stable;
            end

            if (fir_out_valid_l) begin
                tx_valid_o <= 1'b1;
                if (bypass_frame) begin
                    tx_left_o  <= byp_hold_l;
                    tx_right_o <= byp_hold_r;
                end else begin
                    tx_left_o  <= fir_out_l_24;
                    tx_right_o <= STEREO_ENABLE ? fir_out_r_24 : byp_hold_r;
                    if ((fir_out_l_24 == 24'sh7FFFFF) || (fir_out_l_24 == -24'sh7FFFFF) ||
                        (fir_out_l_24 == 24'sh800000)) begin
                        clip_pulse_o <= 1'b1;
                    end
                end
            end
        end
    end

endmodule
