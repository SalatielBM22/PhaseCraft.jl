// SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
// SPDX-License-Identifier: MPL-2.0
#![no_std]
#![no_main]

//! Phase 1 bare-metal Rust `#![no_std]` Hardware-in-the-Loop (HIL) server for
//! `PhaseCraft.jl` on the Waveshare ESP32-P4-ETH (RV32IMAFC 360 MHz + IP101GRI RMII).
//!
//! Hardware invariants enforced (verified against `babasha/esp-p4-eth`):
//! - `DMA_RESOURCES` placed in `#[link_section = ".dma_bss"]` (`RAM_DMA < 0x4FF80000`,
//!   aligned to 128-byte L2 cache lines; `DMA_OP_MODE.RSF = 0` cut-through in driver).
//! - IRQ-driven SYSTIMER+CLIC (`p4-time-driver-irq`) + EMAC RX/TX wakers (`wfi` idle).
//! - Zero heap allocations after boot; DSP kernels execute unmodified generated crates.

mod dsp_engine;
mod mcycle;

use core::fmt::{self, Write};
use core::hint::spin_loop;
use core::ptr::{read_volatile, write_volatile};
use core::sync::atomic::Ordering;

use embassy_executor::{Executor, Spawner};
use embassy_net::udp::{PacketMetadata, UdpSocket};
use embassy_net::{
    Config, IpListenEndpoint, Ipv4Address, Ipv4Cidr, Runner as NetRunner, Stack, StackResources,
    StaticConfigV4,
};
use embassy_time::{Duration, Timer};
use esp_p4_eth::{
    diag::{RX_ERROR_FRAMES_TOTAL, RX_FRAMES, TX_FRAMES},
    ethernet_task, new_from_static_resources as emac_new, release_waveshare_phy_reset, systimer,
    time_driver_irq, Device, StaticDmaResources,
};
use panic_halt as _;
use phasecraft_hil_protocol::{HIL_UDP_PORT, MAX_PACKET_LEN};
use riscv_rt::entry;
use static_cell::{ConstStaticCell, StaticCell};

use crate::dsp_engine::HilDspEngine;
use crate::mcycle::read_mcycle;

const UART0_BASE: usize = 0x500C_A000;
const UART_FIFO_REG: *mut u32 = UART0_BASE as *mut u32;
const UART_STATUS_REG: *const u32 = (UART0_BASE + 0x1C) as *const u32;
const UART_TXFIFO_CNT_SHIFT: u32 = 16;
const UART_TXFIFO_CNT_MASK: u32 = 0xFF << UART_TXFIFO_CNT_SHIFT;
const UART_TXFIFO_CAPACITY: u32 = 128;

const MAC_ADDR: [u8; 6] = [0x02, 0x50, 0x43, 0x04, 0x80, 0x01];
const NET_SEED: u64 = 0x5043_4849_4C50_0001;

// Point-to-point / dedicated test subnet (override to match host NIC subnet if needed).
const SELF_IP: Ipv4Address = Ipv4Address::new(192, 168, 10, 2);
const SELF_PREFIX: u8 = 24;
const GATEWAY: Ipv4Address = Ipv4Address::new(192, 168, 10, 1);

const UDP_BUF_SIZE: usize = 4096;
const UDP_META_COUNT: usize = 8;

static EXECUTOR: StaticCell<Executor> = StaticCell::new();

#[link_section = ".dma_bss"]
static DMA_RESOURCES: ConstStaticCell<StaticDmaResources> =
    ConstStaticCell::new(StaticDmaResources::new());

static NET_RESOURCES: ConstStaticCell<StackResources<4>> =
    ConstStaticCell::new(StackResources::<4>::new());
static UDP_RX_BUF: ConstStaticCell<[u8; UDP_BUF_SIZE]> = ConstStaticCell::new([0; UDP_BUF_SIZE]);
static UDP_TX_BUF: ConstStaticCell<[u8; UDP_BUF_SIZE]> = ConstStaticCell::new([0; UDP_BUF_SIZE]);
static UDP_RX_META: ConstStaticCell<[PacketMetadata; UDP_META_COUNT]> =
    ConstStaticCell::new([PacketMetadata::EMPTY; UDP_META_COUNT]);
static UDP_TX_META: ConstStaticCell<[PacketMetadata; UDP_META_COUNT]> =
    ConstStaticCell::new([PacketMetadata::EMPTY; UDP_META_COUNT]);
static DSP_ENGINE: ConstStaticCell<HilDspEngine> = ConstStaticCell::new(HilDspEngine::new());

struct Uart0;

impl Uart0 {
    fn write_byte(&mut self, byte: u8) {
        while txfifo_count() >= UART_TXFIFO_CAPACITY {
            spin_loop();
        }
        unsafe {
            write_volatile(UART_FIFO_REG, byte as u32);
        }
    }
}

impl Write for Uart0 {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        for byte in s.bytes() {
            if byte == b'\n' {
                self.write_byte(b'\r');
            }
            self.write_byte(byte);
        }
        Ok(())
    }
}

fn txfifo_count() -> u32 {
    let status = unsafe { read_volatile(UART_STATUS_REG) };
    (status & UART_TXFIFO_CNT_MASK) >> UART_TXFIFO_CNT_SHIFT
}

#[embassy_executor::task]
async fn net_task(mut runner: NetRunner<'static, Device<'static>>) -> ! {
    runner.run().await
}

#[embassy_executor::task]
async fn dma_recovery_task() -> ! {
    loop {
        Timer::after(Duration::from_millis(50)).await;
        let dma_status = unsafe { read_volatile(0x5009_9014 as *const u32) };
        let rps = (dma_status >> 17) & 0b111;
        if rps == 0 || rps == 4 || (dma_status & (1 << 7)) != 0 {
            unsafe {
                write_volatile(0x5009_9014 as *mut u32, dma_status & 0x0001_E7FF);
                write_volatile(0x5009_9008 as *mut u32, 1); // RX_POLL_DEMAND
            }
        }
    }
}

async fn finish_emac_bringup(stack: Stack<'static>, uart: &mut Uart0) {
    let t0 = systimer::now_us();
    while !stack.is_link_up() {
        Timer::after(Duration::from_millis(100)).await;
    }
    let _ = writeln!(uart, "hil: link up after {} ms", (systimer::now_us() - t0) / 1000);

    unsafe {
        // Promiscuous + FUF + ACS-clear per babasha/esp-p4-eth bring-up sequence.
        write_volatile(0x5009_8004 as *mut u32, 0x8000_0011);
        let dma_op_mode = 0x5009_9018 as *mut u32;
        write_volatile(dma_op_mode, read_volatile(dma_op_mode) | (1 << 6));
        let mac_cfg = 0x5009_8000 as *mut u32;
        write_volatile(mac_cfg, read_volatile(mac_cfg) & !(1 << 25));
    }
}

#[embassy_executor::task]
async fn udp_hil_task(stack: Stack<'static>, engine: &'static mut HilDspEngine) -> ! {
    let mut uart = Uart0;
    finish_emac_bringup(stack, &mut uart).await;

    if let Some(cfg) = stack.config_v4() {
        let _ = writeln!(uart, "hil: stack live at {} (UDP :{})", cfg.address, HIL_UDP_PORT);
    }

    let mut socket = UdpSocket::new(
        stack,
        UDP_RX_META.take(),
        UDP_RX_BUF.take(),
        UDP_TX_META.take(),
        UDP_TX_BUF.take(),
    );
    if let Err(e) = socket.bind(IpListenEndpoint {
        addr: None,
        port: HIL_UDP_PORT,
    }) {
        let _ = writeln!(uart, "hil: UDP bind failed: {:?}", e);
        loop {
            Timer::after(Duration::from_secs(60)).await;
        }
    }
    let _ = writeln!(uart, "hil: PhaseCraft Phase 1 HIL ready on UDP :{}", HIL_UDP_PORT);

    let mut rx_pkt = [0u8; MAX_PACKET_LEN];
    let mut tx_pkt = [0u8; MAX_PACKET_LEN];
    loop {
        match socket.recv_from(&mut rx_pkt).await {
            Ok((n, meta)) => {
                let rx_f = RX_FRAMES.load(Ordering::Relaxed);
                let rx_e = RX_ERROR_FRAMES_TOTAL.load(Ordering::Relaxed);
                let out_len = engine.handle_packet(&rx_pkt[..n], &mut tx_pkt, rx_f, rx_e, read_mcycle);
                if let Err(e) = socket.send_to(&tx_pkt[..out_len], meta.endpoint).await {
                    let _ = writeln!(uart, "hil: send_to error: {:?}", e);
                }
            }
            Err(e) => {
                let _ = writeln!(uart, "hil: recv_from error: {:?}", e);
                Timer::after(Duration::from_millis(10)).await;
            }
        }
    }
}

#[embassy_executor::task]
async fn stat_task() -> ! {
    let mut uart = Uart0;
    let mut tick = 0u64;
    loop {
        Timer::after(Duration::from_secs(10)).await;
        tick += 1;
        let _ = writeln!(
            uart,
            "hil[t={}s]: rx={} tx={} err={}",
            tick * 10,
            RX_FRAMES.load(Ordering::Relaxed),
            TX_FRAMES.load(Ordering::Relaxed),
            RX_ERROR_FRAMES_TOTAL.load(Ordering::Relaxed),
        );
    }
}

#[entry]
fn main() -> ! {
    let mut uart = Uart0;
    let _ = writeln!(uart, "\n=== PhaseCraft.jl ESP32-P4 Phase 1 HIL (RV32IMAFC) ===");

    time_driver_irq::init();
    release_waveshare_phy_reset();
    for _ in 0..5_000_000 {
        spin_loop();
    }

    let executor = EXECUTOR.init(Executor::new());
    executor.run(init);
}

fn init(spawner: Spawner) {
    let dma_resources = DMA_RESOURCES.take();
    let (device, emac_runner, eth) = emac_new(MAC_ADDR, dma_resources);

    let config = Config::ipv4_static(StaticConfigV4 {
        address: Ipv4Cidr::new(SELF_IP, SELF_PREFIX),
        gateway: Some(GATEWAY),
        dns_servers: heapless::Vec::new(),
    });
    let (stack, net_runner) = embassy_net::new(device, config, NET_RESOURCES.take(), NET_SEED);

    spawner.spawn(ethernet_task(emac_runner, eth)).unwrap();
    spawner.spawn(net_task(net_runner)).unwrap();
    spawner.spawn(dma_recovery_task()).unwrap();
    spawner.spawn(udp_hil_task(stack, DSP_ENGINE.take())).unwrap();
    spawner.spawn(stat_task()).unwrap();
}
