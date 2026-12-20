/*
 * SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
 * SPDX-License-Identifier: MPL-2.0
 *
 * ESP32-P4 HP SRAM layout matching babasha/esp-p4-eth hardware invariants:
 * - Upper 256 KB (0x4FF80000..0x4FFC0000) backs L2 cache and MUST NOT be used for DMA or stack.
 * - RAM_DMA (64 KB) holds EMAC descriptors and RX/TX rings in `.dma_bss` aligned to 128 B L2 lines.
 * - RAM (192 KB) ends strictly at 0x4FF80000 so top-of-stack never crosses into L2 backing SRAM.
 */
MEMORY
{
    RAM_DMA : ORIGIN = 0x4FF40000, LENGTH = 0x00010000
    RAM     : ORIGIN = 0x4FF50000, LENGTH = 0x00030000
}

REGION_ALIAS("REGION_TEXT", RAM);
REGION_ALIAS("REGION_RODATA", RAM);
REGION_ALIAS("REGION_DATA", RAM);
REGION_ALIAS("REGION_BSS", RAM);
REGION_ALIAS("REGION_HEAP", RAM);
REGION_ALIAS("REGION_STACK", RAM);

SECTIONS
{
    /* Loaded (non-NOLOAD) so StaticDmaResources starts cleanly zero-initialized on RAM boot. */
    .dma_bss : ALIGN(128)
    {
        KEEP(*(.dma_bss .dma_bss.*))
    } > RAM_DMA
}
