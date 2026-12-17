# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Physical & Timing Constraints for Muse Lab Colorlight i9+ v6.1 (XC7A50T-1FGG484)
# Sources verified against:
#   - wuxx/Colorlight-FPGA-Projects/colorlight_i9plus_v6.1.md (DDR2-SODIMM-200P table)
#   - litex-hub/litex-boards/litex_boards/platforms/colorlight_i9plus.py
#
# IMPORTANT: Cross-check the physical yellow header silkscreen on your Muse Lab Ext-Board
# against doc/i9plus-v6.1-extboard-pinout.png before connecting jumpers.
# Never apply > 3.3 V to any Artix-7 HR bank I/O pin (AMD DS181).

# -----------------------------------------------------------------------------
# Configuration Bank Voltage & SPI Flash (16 MB MX25L128, x1 default)
# -----------------------------------------------------------------------------
set_property CFGBVS VCCO [current_design]
set_property CONFIG_VOLTAGE 3.3 [current_design]
set_property BITSTREAM.CONFIG.SPI_BUSWIDTH 1 [current_design]
set_property BITSTREAM.GENERAL.COMPRESS TRUE [current_design]

# -----------------------------------------------------------------------------
# Primary 25.000 MHz Onboard Oscillator (ball K4, verified)
# -----------------------------------------------------------------------------
set_property -dict { PACKAGE_PIN K4  IOSTANDARD LVCMOS33 } [get_ports { clk_25m_i }]
create_clock -add -name clk_25m -period 40.000 -waveform {0.000 20.000} [get_ports { clk_25m_i }]

# -----------------------------------------------------------------------------
# Onboard Status LED D2 (ball A18, active-low, verified)
# -----------------------------------------------------------------------------
set_property -dict { PACKAGE_PIN A18 IOSTANDARD LVCMOS33 DRIVE 8 SLEW SLOW } [get_ports { led_d2_n_o }]

# -----------------------------------------------------------------------------
# Audio I2S & Bench Control GPIOs on DDR2-SODIMM-200P Top Pins 57..71
# (100% free of SDRAM, ETH0/ETH1, SPI Flash, UART R2/T4, and WS2812 T3)
# -----------------------------------------------------------------------------
# SODIMM Pin 57 -> Ball U2  : I2S MCLK (12.288136 MHz, wire to PCM1808 SCKI & PCM5102A SCK)
set_property -dict { PACKAGE_PIN U2  IOSTANDARD LVCMOS33 DRIVE 8 SLEW FAST } [get_ports { i2s_mclk_o }]

# SODIMM Pin 59 -> Ball U3  : I2S BCLK (3.072034 MHz, wire to PCM1808 BCK & PCM5102A BCK)
set_property -dict { PACKAGE_PIN U3  IOSTANDARD LVCMOS33 DRIVE 8 SLEW SLOW } [get_ports { i2s_bclk_o }]

# SODIMM Pin 61 -> Ball V2  : I2S LRCLK (48.00053 kHz, wire to PCM1808 LRCK & PCM5102A LRCK)
set_property -dict { PACKAGE_PIN V2  IOSTANDARD LVCMOS33 DRIVE 8 SLEW SLOW } [get_ports { i2s_lrclk_o }]

# SODIMM Pin 63 -> Ball V3  : PCM1808 DOUT -> FPGA ADC serial data input
set_property -dict { PACKAGE_PIN V3  IOSTANDARD LVCMOS33 } [get_ports { adc_dout_i }]

# SODIMM Pin 65 -> Ball W1  : FPGA DAC serial data output -> PCM5102A DIN
set_property -dict { PACKAGE_PIN W1  IOSTANDARD LVCMOS33 DRIVE 8 SLEW SLOW } [get_ports { dac_din_o }]

# SODIMM Pin 67 -> Ball Y1  : Physical Bypass A/B switch (PULLDOWN: open/0 = FIR active, 3.3V/1 = Bypass)
set_property -dict { PACKAGE_PIN Y1  IOSTANDARD LVCMOS33 PULLDOWN TRUE } [get_ports { bypass_sw_i }]

# SODIMM Pin 69 -> Ball AA1 : External active-low Reset button (PULLUP: open = run, GND = reset)
set_property -dict { PACKAGE_PIN AA1 IOSTANDARD LVCMOS33 PULLUP TRUE } [get_ports { rst_btn_n_i }]

# SODIMM Pin 71 -> Ball AB1 : Bypass status indicator / oscilloscope trigger output
set_property -dict { PACKAGE_PIN AB1 IOSTANDARD LVCMOS33 DRIVE 8 SLEW SLOW } [get_ports { bypass_status_o }]

# -----------------------------------------------------------------------------
# Scoped CDC / Asynchronous Control Constraints (UG903 — zero blanket false paths)
# -----------------------------------------------------------------------------
set_property ASYNC_REG TRUE [get_cells -hier -filter {NAME =~ *sync_0* || NAME =~ *sync_1*}]

# External human-operated switches and status LEDs are asynchronous to clk_mclk
set_false_path -from [get_ports { bypass_sw_i rst_btn_n_i }]
set_false_path -to   [get_ports { led_d2_n_o bypass_status_o }]

# I2S external data/clock timing (BCLK period = 325.5 ns; 162.8 ns half-cycle margin)
set_input_delay  -clock [get_clocks -of_objects [get_pins u_clk_rst/u_mmcm_audio/CLKOUT0]] -max 25.0 [get_ports { adc_dout_i }]
set_input_delay  -clock [get_clocks -of_objects [get_pins u_clk_rst/u_mmcm_audio/CLKOUT0]] -min  2.0 [get_ports { adc_dout_i }]
set_output_delay -clock [get_clocks -of_objects [get_pins u_clk_rst/u_mmcm_audio/CLKOUT0]] -max 20.0 [get_ports { i2s_bclk_o i2s_lrclk_o dac_din_o }]
set_output_delay -clock [get_clocks -of_objects [get_pins u_clk_rst/u_mmcm_audio/CLKOUT0]] -min -5.0 [get_ports { i2s_bclk_o i2s_lrclk_o dac_din_o }]
