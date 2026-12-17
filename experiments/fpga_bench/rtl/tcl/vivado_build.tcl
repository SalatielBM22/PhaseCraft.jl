# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# AMD Vivado non-project batch synthesis, P&R, STA, CDC audit, and bitstream generation
# for Muse Lab Colorlight i9+ v6.1 (XC7A50T-1FGG484) + PhaseCraft.jl untouched *_fir.sv.

set part        "xc7a50tfgg484-1"
set top_module  "top_colorlight_i9plus_i2s_fir"
set build_dir   [lindex $argv 0]
set fir_sv      [lindex $argv 1]
set fir_mod     [lindex $argv 2]
set fir_in_w    [lindex $argv 3]
set fir_out_w   [lindex $argv 4]
set stereo_en   [lindex $argv 5]
set pkg_sv      [lindex $argv 6]

file mkdir $build_dir
file mkdir "$build_dir/reports"

set script_dir [file dirname [file normalize [info script]]]
set rtl_dir    [file normalize "$script_dir/.."]

if {$pkg_sv ne "" && [file exists $pkg_sv]} {
    read_verilog -sv $pkg_sv
}
read_verilog -sv $fir_sv
read_verilog -sv "$rtl_dir/core/i2s_philips_transceiver.sv"
read_verilog -sv "$rtl_dir/core/audio_fir_bypass_core.sv"
read_verilog -sv "$rtl_dir/arch/xc7_clk_rst_12m288.sv"
read_verilog -sv "$rtl_dir/top_colorlight_i9plus_i2s_fir.sv"
read_xdc         "$rtl_dir/constraints/colorlight_i9plus_v6_1.xdc"

synth_design \
    -top $top_module \
    -part $part \
    -verilog_define "PHASECRAFT_FIR_MODULE=$fir_mod" \
    -generic "FIR_INPUT_W=$fir_in_w" \
    -generic "FIR_OUTPUT_W=$fir_out_w" \
    -generic "STEREO_ENABLE=$stereo_en"

report_utilization -file "$build_dir/reports/util_post_synth.rpt"

opt_design
place_design
phys_opt_design
route_design

report_utilization    -hierarchical -file "$build_dir/reports/util_post_route.rpt"
report_timing_summary -delay_type min_max -report_unconstrained -check_timing_verbose -max_paths 10 -file "$build_dir/reports/timing_summary.rpt"
report_cdc            -details -file "$build_dir/reports/cdc_report.rpt"
report_clock_networks -file "$build_dir/reports/clock_networks.rpt"
report_drc            -file "$build_dir/reports/drc_report.rpt"

# Fail closed if setup (WNS) or hold (WHS) timing is violated
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
set whs [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -hold]]
puts "PHASECRAFT_STA: WNS=${wns} ns | WHS=${whs} ns"
if {$wns < 0.0 || $whs < 0.0} {
    error "Timing closure FAILED (WNS=${wns} ns, WHS=${whs} ns)"
}

write_checkpoint -force "$build_dir/${top_module}.dcp"
write_bitstream  -force "$build_dir/${top_module}.bit"
write_cfgmem     -force -format bin -interface spix1 -size 16 \
    -loadbit "up 0x0 $build_dir/${top_module}.bit" \
    -file "$build_dir/${top_module}.bin"

puts "PHASECRAFT_VIVADO_OK: $build_dir/${top_module}.bit"
