// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0
// AMD/Xilinx Artix-7 (XC7A50T-1FGG484) clock & reset adapter (UG472 / DS181).
// Synthesizes 12.288136 MHz (+11.03 ppm vs. 12.288000 MHz, fs = 48000.53 Hz) from the
// 25.000 MHz oscillator (pin K4 on Colorlight i9+ v6.1) using purely integer MMCME2_ADV
// dividers (zero fractional sigma-delta jitter; full Vivado & openXC7 compatibility):
//   F_PFD = 25.000 MHz / 1   = 25.000 MHz  (DS181 limit: [10, 450] MHz)
//   F_VCO = 25.000 MHz * 29  = 725.000 MHz (DS181 limit: [600, 1200] MHz)
//   F_OUT = 725.000 MHz / 59 = 12.288136 MHz
`timescale 1ns/1ps

module xc7_clk_rst_12m288 (
    input  logic clk_25m_i,
    input  logic ext_rst_n_i,
    output logic clk_mclk_o,
    output logic mclk_pad_o,
    output logic rst_n_o,
    output logic mmcm_locked_o
);

    logic clk_25m_ibuf;
    logic clkfb_out;
    logic clkfb_buf;
    logic clk_mclk_unbuf;
    logic mmcm_locked;

    IBUF u_ibuf_clk25 (
        .I (clk_25m_i),
        .O (clk_25m_ibuf)
    );

    MMCME2_ADV #(
        .BANDWIDTH            ("OPTIMIZED"),
        .CLKFBOUT_MULT_F      (29.000),
        .CLKFBOUT_PHASE       (0.000),
        .CLKIN1_PERIOD        (40.000), // 25.000 MHz
        .CLKOUT0_DIVIDE_F     (59.000), // 725 / 59 = 12.288136 MHz (+11.03 ppm)
        .CLKOUT0_DUTY_CYCLE   (0.500),
        .CLKOUT0_PHASE        (0.000),
        .DIVCLK_DIVIDE        (1),
        .REF_JITTER1          (0.010),
        .STARTUP_WAIT         ("FALSE")
    ) u_mmcm_audio (
        .CLKIN1       (clk_25m_ibuf),
        .CLKIN2       (1'b0),
        .CLKINSEL     (1'b1),
        .CLKFBIN      (clkfb_buf),
        .CLKFBOUT     (clkfb_out),
        .CLKFBOUTB    (),
        .CLKOUT0      (clk_mclk_unbuf),
        .CLKOUT0B     (),
        .CLKOUT1      (),
        .CLKOUT1B     (),
        .CLKOUT2      (),
        .CLKOUT2B     (),
        .CLKOUT3      (),
        .CLKOUT3B     (),
        .CLKOUT4      (),
        .CLKOUT5      (),
        .CLKOUT6      (),
        .LOCKED       (mmcm_locked),
        .PWRDWN       (1'b0),
        .RST          (1'b0),
        // Unused dynamic reconfiguration / phase shift ports tied safely
        .DADDR        (7'd0),
        .DCLK         (1'b0),
        .DEN          (1'b0),
        .DI           (16'd0),
        .DO           (),
        .DRDY         (),
        .DWE          (1'b0),
        .PSCLK        (1'b0),
        .PSEN         (1'b0),
        .PSINCDEC     (1'b0),
        .PSDONE       (),
        .CLKINSTOPPED (),
        .CLKFBSTOPPED ()
    );

    BUFG u_bufg_fb (
        .I (clkfb_out),
        .O (clkfb_buf)
    );

    BUFG u_bufg_mclk (
        .I (clk_mclk_unbuf),
        .O (clk_mclk_o)
    );

    // Clean dedicated ODDR clock forwarding for external PCM1808 SCKI & PCM5102A SCK (UG471)
    ODDR #(
        .DDR_CLK_EDGE ("SAME_EDGE"),
        .INIT         (1'b0),
        .SRTYPE       ("SYNC")
    ) u_oddr_mclk (
        .Q  (mclk_pad_o),
        .C  (clk_mclk_o),
        .CE (1'b1),
        .D1 (1'b1),
        .D2 (1'b0),
        .R  (1'b0),
        .S  (1'b0)
    );

    // Async-assert, sync-deassert 2-FF reset bridge synchronized to clk_mclk_o
    logic rst_async_n;
    (* ASYNC_REG = "TRUE" *) logic rst_sync_0;
    (* ASYNC_REG = "TRUE" *) logic rst_sync_1;

    assign rst_async_n   = mmcm_locked & ext_rst_n_i;
    assign mmcm_locked_o = mmcm_locked;
    assign rst_n_o       = rst_sync_1;

    always_ff @(posedge clk_mclk_o or negedge rst_async_n) begin
        if (!rst_async_n) begin
            rst_sync_0 <= 1'b0;
            rst_sync_1 <= 1'b0;
        end else begin
            rst_sync_0 <= 1'b1;
            rst_sync_1 <= rst_sync_0;
        end
    end

endmodule
