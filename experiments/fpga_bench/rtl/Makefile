# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Build, simulation, lint, synthesis (Vivado & openXC7), and programming Makefile
# for Muse Lab Colorlight i9+ v6.1 (XC7A50T-1FGG484) + PCM1808 + PCM5102A.

TOP            := top_colorlight_i9plus_i2s_fir
PART           := xc7a50tfgg484-1
BUILD_DIR      := build

# Point FIR_SV (and optional PKG_SV) to the UNMODIFIED files emitted by PhaseCraft.jl:
# Example:
#   make vivado FIR_SV=../../../out/hb/half_band_decimator_fir.sv FIR_MODULE=half_band_decimator_fir FIR_INPUT_W=24 FIR_OUTPUT_W=24
FIR_SV         ?=
PKG_SV         ?=
FIR_MODULE     ?= phasecraft_fir
FIR_INPUT_W    ?= 24
FIR_OUTPUT_W   ?= 24
STEREO_ENABLE  ?= 0

CORE_SRCS      := core/i2s_philips_transceiver.sv core/audio_fir_bypass_core.sv
ARCH_SRCS      := arch/xc7_clk_rst_12m288.sv $(TOP).sv
XDC_FILE       := constraints/colorlight_i9plus_v6_1.xdc

# openXC7 chipdb path (override if installed elsewhere)
CHIPDB_BIN     ?= /opt/openxc7/chipdb/xc7a50tfgg484.bin
PRJXRAY_DB     ?= /opt/openxc7/prjxray-db/artix7
OPENFPGA_CABLE ?= ch347_jtag

.PHONY: help check-fir sim lint vivado openxc7 prog-sram prog-flash clean

help:
	@echo "PhaseCraft.jl Colorlight i9+ v6.1 (XC7A50T) Audio HIL Bench Targets:"
	@echo "  make sim       FIR_SV=<path_to_fir.sv> FIR_MODULE=<mod> [FIR_INPUT_W=24] [FIR_OUTPUT_W=24]"
	@echo "  make lint      FIR_SV=<path_to_fir.sv> FIR_MODULE=<mod>"
	@echo "  make vivado    FIR_SV=<path_to_fir.sv> FIR_MODULE=<mod> [PKG_SV=<pkg.sv>] [STEREO_ENABLE=0|1]"
	@echo "  make openxc7   FIR_SV=<path_to_fir.sv> FIR_MODULE=<mod> [CHIPDB_BIN=...]"
	@echo "  make prog-sram  (volatile SRAM via openFPGALoader -c $(OPENFPGA_CABLE))"
	@echo "  make prog-flash (persistent SPI Flash via openFPGALoader -c $(OPENFPGA_CABLE) -f)"
	@echo "  make clean"

check-fir:
	@if [ -z "$(FIR_SV)" ] || [ ! -f "$(FIR_SV)" ]; then \
		echo "ERROR: Pass FIR_SV=<path/to/phasecraft_generated_fir.sv> and FIR_MODULE=<module_name>" >&2; \
		exit 1; \
	fi

sim: check-fir
	@mkdir -p $(BUILD_DIR)
	python3 tb/prep_iverilog_fir.py "$(FIR_SV)" "$(BUILD_DIR)/sim_fir.sv"
	iverilog -g2012 -Wall \
		-DPHASECRAFT_FIR_MODULE=$(FIR_MODULE) \
		-DTB_FIR_INPUT_W=$(FIR_INPUT_W) \
		-DTB_FIR_OUTPUT_W=$(FIR_OUTPUT_W) \
		-o $(BUILD_DIR)/tb_i2s_fir.vvp \
		$(BUILD_DIR)/sim_fir.sv $(CORE_SRCS) tb/tb_i2s_fir_bench.sv
	vvp $(BUILD_DIR)/tb_i2s_fir.vvp

lint: check-fir
	verilator --lint-only -Wall \
		-DPHASECRAFT_FIR_MODULE=$(FIR_MODULE) \
		-GFIR_INPUT_W=$(FIR_INPUT_W) \
		-GFIR_OUTPUT_W=$(FIR_OUTPUT_W) \
		-GSTEREO_ENABLE=$(STEREO_ENABLE) \
		--top-module audio_fir_bypass_core \
		$(PKG_SV) $(FIR_SV) $(CORE_SRCS)

vivado: check-fir
	@mkdir -p $(BUILD_DIR)
	vivado -mode batch -nojournal -nolog -source tcl/vivado_build.tcl \
		-tclargs "$(BUILD_DIR)" "$(FIR_SV)" "$(FIR_MODULE)" "$(FIR_INPUT_W)" "$(FIR_OUTPUT_W)" "$(STEREO_ENABLE)" "$(PKG_SV)"

openxc7: check-fir
	@mkdir -p $(BUILD_DIR)
	yosys -p "read_verilog -sv -DPHASECRAFT_FIR_MODULE=$(FIR_MODULE) $(PKG_SV) $(FIR_SV) $(CORE_SRCS) $(ARCH_SRCS); \
		chparam -set FIR_INPUT_W $(FIR_INPUT_W) -set FIR_OUTPUT_W $(FIR_OUTPUT_W) -set STEREO_ENABLE $(STEREO_ENABLE) $(TOP); \
		synth_xilinx -flatten -family xc7 -top $(TOP) -json $(BUILD_DIR)/$(TOP).json" \
		| tee $(BUILD_DIR)/yosys_synth.log
	nextpnr-xilinx --chipdb $(CHIPDB_BIN) --xdc $(XDC_FILE) \
		--json $(BUILD_DIR)/$(TOP).json --fasm $(BUILD_DIR)/$(TOP).fasm \
		--report $(BUILD_DIR)/nextpnr_timing.json \
		| tee $(BUILD_DIR)/nextpnr_route.log
	@if command -v fpga-assembler >/dev/null 2>&1; then \
		fpga-assembler --part xc7a50tfgg484-1 --fasm $(BUILD_DIR)/$(TOP).fasm --bit $(BUILD_DIR)/$(TOP).bit; \
	else \
		fasm2frames --part xc7a50tfgg484-1 --db-root $(PRJXRAY_DB) $(BUILD_DIR)/$(TOP).fasm > $(BUILD_DIR)/$(TOP).frames && \
		xc7frames2bit --part_file $(PRJXRAY_DB)/xc7a50tfgg484-1/part.yaml --part_name xc7a50tfgg484-1 \
			--frm_file $(BUILD_DIR)/$(TOP).frames --output_file $(BUILD_DIR)/$(TOP).bit; \
	fi
	@echo "PHASECRAFT_OPENXC7_OK: $(BUILD_DIR)/$(TOP).bit"

prog-sram:
	openFPGALoader -c $(OPENFPGA_CABLE) $(BUILD_DIR)/$(TOP).bit

prog-flash:
	openFPGALoader -c $(OPENFPGA_CABLE) -f $(BUILD_DIR)/$(TOP).bit

clean:
	rm -rf $(BUILD_DIR)
