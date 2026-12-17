// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0
// Self-checking IEEE 1800-2017 simulation testbench for i2s_philips_transceiver +
// audio_fir_bypass_core + UNMODIFIED PhaseCraft.jl *_fir.sv module.
// Proves exact 0-LSB Philips I2S 24-bit framing in both:
//   Phase 1 (Bypass = 1): dac_out == adc_in (0 LSB, exact 1-frame transceiver latency)
//   Phase 2 (Bypass = 0): dac_out == direct untouched *_fir.sv reference (0 LSB, 0 relative wrapper delay)
`timescale 1ns/1ps

`ifndef PHASECRAFT_FIR_MODULE
`define PHASECRAFT_FIR_MODULE phasecraft_fir
`endif
`ifndef TB_FIR_INPUT_W
`define TB_FIR_INPUT_W 24
`endif
`ifndef TB_FIR_OUTPUT_W
`define TB_FIR_OUTPUT_W 24
`endif

module tb_i2s_fir_bench;

    localparam int FIR_IN_W  = `TB_FIR_INPUT_W;
    localparam int FIR_OUT_W = `TB_FIR_OUTPUT_W;
    localparam int N_BYP_FRAMES = 16;
    localparam int N_FLT_FRAMES = 48;

    logic clk_mclk;
    logic rst_n;
    logic bypass_sw;
    logic bypass_active;
    logic i2s_bclk;
    logic i2s_lrclk;
    logic adc_dout;
    logic dac_din;
    logic rx_valid;
    logic signed [23:0] rx_left, rx_right;
    logic tx_valid;
    logic signed [23:0] tx_left, tx_right;
    logic clip_pulse;

    // 12.288 MHz clock (~81.38 ns period -> 40.69 ns half-period)
    initial clk_mclk = 1'b0;
    always #40.69 clk_mclk = ~clk_mclk;

    i2s_philips_transceiver u_i2s (
        .clk_mclk    (clk_mclk),
        .rst_n       (rst_n),
        .i2s_bclk_o  (i2s_bclk),
        .i2s_lrclk_o (i2s_lrclk),
        .adc_dout_i  (adc_dout),
        .dac_din_o   (dac_din),
        .rx_valid_o  (rx_valid),
        .rx_left_o   (rx_left),
        .rx_right_o  (rx_right),
        .tx_valid_i  (tx_valid),
        .tx_left_i   (tx_left),
        .tx_right_i  (tx_right)
    );

    audio_fir_bypass_core #(
        .FIR_INPUT_W       (FIR_IN_W),
        .FIR_OUTPUT_W      (FIR_OUT_W),
        .STEREO_ENABLE     (1'b0),
        .BYPASS_ACTIVE_LOW (1'b0),
        .DEBOUNCE_BITS     (2)
    ) u_core (
        .clk_mclk        (clk_mclk),
        .rst_n           (rst_n),
        .bypass_sw_i     (bypass_sw),
        .bypass_active_o (bypass_active),
        .rx_valid_i      (rx_valid),
        .rx_left_i       (rx_left),
        .rx_right_i      (rx_right),
        .tx_valid_o      (tx_valid),
        .tx_left_o       (tx_left),
        .tx_right_o      (tx_right),
        .clip_pulse_o    (clip_pulse)
    );

    // Parallel golden reference instance of the exact same untouched PhaseCraft FIR
    logic                        ref_in_valid;
    logic signed [FIR_IN_W-1:0]  ref_in_sample;
    logic                        ref_out_valid;
    logic signed [FIR_OUT_W-1:0] ref_out_sample;

    `PHASECRAFT_FIR_MODULE u_fir_ref (
        .clk        (clk_mclk),
        .rst_n      (rst_n),
        .in_valid   (ref_in_valid),
        .in_sample  (ref_in_sample),
        .out_valid  (ref_out_valid),
        .out_sample (ref_out_sample)
    );

    // -------------------------------------------------------------------------
    // Behavioral Philips I2S ADC model (PCM1808) & DAC monitor (PCM5102A)
    // -------------------------------------------------------------------------
    logic signed [23:0] adc_queue_l [0:127];
    logic signed [23:0] adc_queue_r [0:127];
    logic signed [23:0] dac_cap_l   [0:127];
    logic signed [23:0] dac_cap_r   [0:127];
    logic signed [23:0] ref_cap_l   [0:127];

    int adc_frame_idx;
    int dac_frame_idx;
    int ref_frame_idx;

    logic        prev_lrclk_tx;
    int          adc_bit_cnt;
    logic [23:0] adc_sr;

    // PCM1808 slave behavioral model (TI PCM1808 Fig. 23 Philips I2S):
    // Slot 0 falling edge (coinciding with LRCLK transition): drive 0 (1-BCLK Philips delay) and latch word.
    // Slots 1..24 falling edges: shift MSB (bit 23) .. LSB (bit 0) onto adc_dout.
    always @(negedge i2s_bclk or negedge rst_n) begin
        if (!rst_n) begin
            prev_lrclk_tx <= 1'b1; // force edge detection on first Left slot 0 (lrclk=0)
            adc_bit_cnt   <= 0;
            adc_sr        <= 24'd0;
            adc_dout      <= 1'b0;
            adc_frame_idx <= 0;
        end else begin
            if (i2s_lrclk != prev_lrclk_tx) begin
                prev_lrclk_tx <= i2s_lrclk;
                adc_bit_cnt   <= 0;
                adc_dout      <= 1'b0; // Philips 1-BCLK delay slot 0
                if (!i2s_lrclk) begin
                    adc_frame_idx <= adc_frame_idx + 1;
                    adc_sr        <= adc_queue_l[adc_frame_idx + 1];
                end else begin
                    adc_sr        <= adc_queue_r[adc_frame_idx];
                end
            end else begin
                if (adc_bit_cnt < 24) begin
                    adc_dout    <= adc_sr[23 - adc_bit_cnt];
                    adc_bit_cnt <= adc_bit_cnt + 1;
                end else begin
                    adc_dout <= 1'b0;
                end
            end
        end
    end

    // PCM5102A DAC behavioral monitor: samples DAC_DIN on BCLK rising edges (1-BCLK Philips delay)
    logic        prev_lrclk_rx;
    logic        dac_chan_latched;
    int          dac_bit_cnt;
    logic [23:0] dac_sr;

    always @(posedge i2s_bclk or negedge rst_n) begin
        if (!rst_n) begin
            prev_lrclk_rx    <= 1'b0;
            dac_chan_latched <= 1'b0;
            dac_bit_cnt      <= 0;
            dac_sr           <= 24'd0;
            dac_frame_idx    <= 0;
        end else begin
            if (i2s_lrclk != prev_lrclk_rx) begin
                // Slot 0 rising edge: Philips 1-BCLK delay bit (ignored)
                prev_lrclk_rx    <= i2s_lrclk;
                dac_chan_latched <= i2s_lrclk;
                dac_bit_cnt      <= 0;
                dac_sr           <= 24'd0;
            end else begin
                if (dac_bit_cnt < 24) begin
                    dac_sr <= {dac_sr[22:0], dac_din};
                    if (dac_bit_cnt == 23) begin
                        if (!dac_chan_latched) begin
                            dac_cap_l[dac_frame_idx] <= $signed({dac_sr[22:0], dac_din});
                        end else begin
                            dac_cap_r[dac_frame_idx] <= $signed({dac_sr[22:0], dac_din});
                            dac_frame_idx            <= dac_frame_idx + 1;
                        end
                    end
                end
                dac_bit_cnt <= dac_bit_cnt + 1;
            end
        end
    end

    // Mirror exact rx_valid -> u_fir_ref to capture golden 0-LSB FIR outputs
    always_comb begin
        ref_in_valid = rx_valid;
        if (FIR_IN_W == 24) begin
            ref_in_sample = rx_left;
        end else if (FIR_IN_W < 24) begin
            ref_in_sample = u_core.fir_in_l;
        end else begin
            ref_in_sample = $signed({rx_left, {(FIR_IN_W - 24){1'b0}}});
        end
    end

    always_ff @(posedge clk_mclk) begin
        if (!rst_n) begin
            ref_frame_idx <= 0;
        end else if (ref_out_valid) begin
            if (FIR_OUT_W == 24) begin
                ref_cap_l[ref_frame_idx] <= ref_out_sample;
            end else if (FIR_OUT_W < 24) begin
                ref_cap_l[ref_frame_idx] <= $signed({ref_out_sample, {(24 - FIR_OUT_W){1'b0}}});
            end else begin
                ref_cap_l[ref_frame_idx] <= ref_out_sample[FIR_OUT_W-1 -: 24];
            end
            ref_frame_idx <= ref_frame_idx + 1;
        end
    end

    int i;
    int err_byp, err_flt;

    initial begin
        // Populate deterministic test stimulus (full-scale +/- impulses, alternating, ramp, Q1.23 patterns)
        for (i = 0; i < 128; i++) begin
            adc_queue_l[i] = 24'sd0;
            adc_queue_r[i] = 24'sd0;
            dac_cap_l[i]   = 24'sd0;
            dac_cap_r[i]   = 24'sd0;
            ref_cap_l[i]   = 24'sd0;
        end
        // Bypass test frames (indices 1..N_BYP_FRAMES)
        adc_queue_l[2]  =  24'sh7FFFFF;  adc_queue_r[2]  = -24'sh7FFFFF;
        adc_queue_l[3]  =  24'sh123456;  adc_queue_r[3]  = -24'sh654321;
        adc_queue_l[4]  = -24'sh400000;  adc_queue_r[4]  =  24'sh2AAAAA;
        adc_queue_l[5]  =  24'sh000001;  adc_queue_r[5]  = -24'sh000001;
        for (i = 6; i < N_BYP_FRAMES; i++) begin
            adc_queue_l[i] = (i * 24'sd131071) ^ 24'sh0A5A5A;
            adc_queue_r[i] = -(i * 24'sd98303);
        end
        // Filter test frames (impulse + step + alternating Nyquist)
        adc_queue_l[N_BYP_FRAMES + 4] = 24'sh400000; // +0.5 FS impulse
        for (i = N_BYP_FRAMES + 20; i < N_BYP_FRAMES + N_FLT_FRAMES; i++) begin
            adc_queue_l[i] = (i[0] ? 24'sh200000 : -24'sh200000);
            adc_queue_r[i] = 24'sh111111 + i;
        end

        // Phase 1: Reset and run with Bypass = 1
        rst_n     = 1'b0;
        bypass_sw = 1'b1;
        repeat (20) @(posedge clk_mclk);
        rst_n = 1'b1;

        wait (dac_frame_idx >= N_BYP_FRAMES);
        // Switch cleanly to Filter Active (Bypass = 0)
        bypass_sw = 1'b0;
        wait (dac_frame_idx >= N_BYP_FRAMES + N_FLT_FRAMES);
        repeat (64) @(posedge clk_mclk);

        err_byp = 0;
        // Frame k sent by PCM1808 (adc_queue[k]) is received by RX at slot 25 of frame k,
        // processed in 3 MCLK cycles, and serialized to PCM5102A on frame k+1 (dac_cap[k]).
        // (dac_cap[0] is the initial reset-zero frame sent while adc_queue[1] is being received.)
        for (i = 2; i < N_BYP_FRAMES - 1; i++) begin
            if (dac_cap_l[i] !== adc_queue_l[i]) begin
                $display("FAIL BYPASS L[%0d]: got 0x%06x expected 0x%06x", i, dac_cap_l[i], adc_queue_l[i]);
                err_byp++;
            end
            if (dac_cap_r[i] !== adc_queue_r[i]) begin
                $display("FAIL BYPASS R[%0d]: got 0x%06x expected 0x%06x", i, dac_cap_r[i], adc_queue_r[i]);
                err_byp++;
            end
        end

        err_flt = 0;
        // After debounce settles (N_BYP_FRAMES + 3), verify 0-LSB match vs untouched PhaseCraft FIR
        for (i = N_BYP_FRAMES + 3; i < N_BYP_FRAMES + N_FLT_FRAMES - 1; i++) begin
            if (dac_cap_l[i] !== ref_cap_l[i - 1]) begin
                $display("FAIL FILTER L[%0d]: got 0x%06x expected 0x%06x", i, dac_cap_l[i], ref_cap_l[i - 1]);
                err_flt++;
            end
            // In mono mode (STEREO_ENABLE=0), Right channel stays bypassed (0 LSB)
            if (dac_cap_r[i] !== adc_queue_r[i]) begin
                $display("FAIL MONO-BYP R[%0d]: got 0x%06x expected 0x%06x", i, dac_cap_r[i], adc_queue_r[i]);
                err_flt++;
            end
        end

        if (err_byp == 0 && err_flt == 0) begin
            $display("PASS_I2S_FIR_BENCH: 0 LSB errors in Bypass (%0d frames) and Active FIR (%0d frames)!",
                     N_BYP_FRAMES - 4, N_FLT_FRAMES - 4);
            $finish;
        end else begin
            $display("FAIL_I2S_FIR_BENCH: err_byp=%0d err_flt=%0d", err_byp, err_flt);
            $fatal(1);
        end
    end

endmodule
