# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Usage: simulate_amaranth.py FILE CLASS PORTS_JSON SAMPLES_JSON. Prints the ports at every valid output of the exported design.
import importlib.util, json, sys
from amaranth.sim import Simulator
path, cls, ports, xs = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), json.loads(sys.argv[4])
spec = importlib.util.spec_from_file_location("dut_mod", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
dut = getattr(mod, cls)()
rows = []
async def bench(ctx):
    for i in range(len(xs) + 6):
        ctx.set(dut.in_valid, 1 if i < len(xs) else 0)
        ctx.set(dut.in_sample, xs[i] if i < len(xs) else 0)
        await ctx.tick()
        if ctx.get(dut.out_valid):
            rows.append([ctx.get(getattr(dut, p)) for p in ports])
sim = Simulator(dut)
sim.add_clock(1e-8)
sim.add_testbench(bench)
sim.run()
print(json.dumps(rows))
