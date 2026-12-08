"""Export a trained increment surrogate (train_increment.py) to TorchScript for C++ / MOOSE.

MOOSE loads TorchScript with torch::jit::load (Moose::TorchScriptModule), whose forward takes ONE
tensor and returns one tensor, so the exported module packs everything into a single input:

    x   (1, 7, nx, ny) float64: channels Y1, Y2, Y3, T, dt, hx, hy
        (dt, hx, hy are read from cell [0, 0]; fill the planes with the same value)
    out (1, 4, nx, ny) float64: Y1, Y2, Y3, T at t + dt

Units nm, ns, K. nx or ny may be 1 (1D). The sub-stepping of surrogate.py (dt above the trained
range or the front Courant cap -> equal sub-steps; dt below dt_min -> scaled dt_min step) is
compiled into the module, so C++ only calls forward. Boundaries are zero flux.

For version-2 checkpoints the smallest step depends on the cell size: the synthetic large-cell
training (synth_dt_bounds in train_increment.py) never used steps below max(dt_min, 0.01 h / S_REF),
about 0.13 ns for 1 um cells. A smaller dt runs one step of that length, scaled by dt / floor.
Without this, a 5 ps MOOSE step on 1 um cells grows a burnt seed at ~13 nm/ns instead of ~60-70.
--no-dt-floor restores the global dt_min of surrogate.py.

The network step itself is traced (reaction_heat in fd_kinetics is numpy/torch generic and not
scriptable), and the sub-step logic around it is scripted. The script checks the exported
module against surrogate.py on random fields before saving.

    python ml/export_torchscript.py increment_surrogate_v2.pt --output increment_surrogate_v2_ts.pt
"""
import argparse
import math
from pathlib import Path

import torch

from surrogate import KineticsSurrogate
from train_increment import S_REF


class Packed(torch.nn.Module):
    """Single-tensor wrapper with the sub-stepping of KineticsSurrogate.predict."""

    def __init__(self, step, dt_min: float, dt_max: float, courant: float, synth_dt_max: float = 0.0):
        super().__init__()
        self.step = step
        self.dt_min, self.dt_max, self.courant, self.s_ref = dt_min, dt_max, courant, S_REF
        self.synth_dt_max = synth_dt_max  # > 0: large-cell steps were trained (version 2 synthetic data)

    def floor(self, h_min: float) -> float:
        """Smallest trained step for this cell size. Synthetic large-cell training draws dt from
        [max(dt_min, 0.01 h / S_REF), min(synth_dt_max, courant h / S_REF)] (synth_dt_bounds), so for
        1 um cells nothing below ~0.13 ns was seen; fine-FD cells use dt_min."""
        if self.synth_dt_max <= 0.0:
            return self.dt_min
        hi = min(self.synth_dt_max, self.courant * h_min / self.s_ref)
        return min(max(self.dt_min, 0.01 * h_min / self.s_ref), hi / 4)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        U = x[:, :4].to(torch.float32)
        dt = float(x[0, 4, 0, 0])
        hx = float(x[0, 5, 0, 0])
        hy = float(x[0, 6, 0, 0])
        nx, ny = x.shape[2], x.shape[3]
        if ny == 1:
            hy = hx
        h_min = max(hx, hy)
        if nx > 1 and ny > 1:
            h_min = min(hx, hy)
        elif nx > 1:
            h_min = hx
        elif ny > 1:
            h_min = hy
        dt_floor = self.floor(h_min)
        cond = torch.ones(3, dtype=torch.float32)
        if dt < dt_floor:
            # one trained step, scaled to dt (the average rate over dt_floor)
            cond[0], cond[1], cond[2] = dt_floor, hx, hy
            U_new = U + (dt / dt_floor) * (self.step(U, cond) - U)
        else:
            steps = max(1, math.ceil(dt / self.dt_max - 1e-9),
                        math.ceil(self.s_ref * dt / (self.courant * h_min) - 1e-9))
            cond[0], cond[1], cond[2] = dt / steps, hx, hy
            U_new = U
            for _ in range(steps):
                U_new = self.step(U_new, cond)
        return U_new.to(x.dtype)


class Step(torch.nn.Module):
    """One network step with (dt, hx, hy) as a tensor, so tracing keeps them as inputs."""

    def __init__(self, model):
        super().__init__()
        self.model = model

    def forward(self, U, cond):
        return self.model(U, cond[0:1], cond[1:2], cond[2:3])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--no-dt-floor", action="store_true",
                        help="use the global dt_min as the smallest step for every cell size (surrogate.py behaviour)")
    args = parser.parse_args()
    output = args.output or args.checkpoint.with_name(args.checkpoint.stem + "_ts.pt")

    sur = KineticsSurrogate(args.checkpoint)
    example = (torch.rand(1, 4, 24, 16), torch.tensor([sur.dt_min, 32.0, 32.0]))
    traced = torch.jit.trace(Step(sur.model), example, check_trace=False)
    synth = 0.0 if args.no_dt_floor or not sur.cfg.get("synth_h") else float(sur.cfg["synth_dt_max"])
    packed = Packed(traced, float(sur.dt_min), float(sur.dt_max), float(sur.courant), synth)
    module = torch.jit.script(packed)
    module.save(str(output))
    loaded = torch.jit.load(str(output))

    # check against the Python path: shapes, 1D, large and tiny dt
    gen = torch.Generator().manual_seed(0)
    worst = 0.0
    for nx, ny, h, dt in [(40, 30, 32.0, sur.dt_min * 3), (17, 1, 64.0, sur.dt_max * 5),
                          (64, 64, 500.0, sur.dt_min * 0.3), (25, 50, 16.0, sur.dt_max),
                          (30, 40, 1000.0, 0.005), (30, 40, 1000.0, 0.5)]:
        T = 300 + 2500 * torch.rand(nx, ny, generator=gen, dtype=torch.float64)
        Y1 = torch.rand(nx, ny, generator=gen, dtype=torch.float64)
        Y2 = (1 - Y1) * torch.rand(nx, ny, generator=gen, dtype=torch.float64)
        Y = torch.stack([Y1, Y2, 1 - Y1 - Y2])
        # reference: surrogate.py, with the same cell-size floor applied outside it
        floor = packed.floor(h)
        dt_call = max(dt, floor)
        if ny == 1:
            T_ref, Y_ref = sur.predict(T[:, 0], Y[:, :, 0], dt_call, h=h)
            T_ref, Y_ref = T_ref[:, None], Y_ref[..., None]
        else:
            T_ref, Y_ref = sur.predict(T, Y, dt_call, h=h)
        if dt < floor:
            T_ref = T + (dt / floor) * (T_ref - T)
            Y_ref = Y + (dt / floor) * (Y_ref - Y)
        x = torch.cat([Y, T[None], torch.full((3, nx, ny), 0.0, dtype=torch.float64)])[None]
        x[0, 4], x[0, 5], x[0, 6] = dt, h, h
        out = loaded(x)[0]
        err_T = (out[3] - T_ref).abs().max().item()
        err_Y = (out[:3] - Y_ref).abs().max().item()
        worst = max(worst, err_T / 1000, err_Y)
        print(f"  {nx:3d} x {ny:3d}, h {h:g} nm, dt {dt:.3g} ns (floor {floor:.3g}): "
              f"max |dT| {err_T:.2e} K, max |dY| {err_Y:.2e}")
    print(f"{output}: TorchScript, input (1, 7, nx, ny) float64 -> (1, 4, nx, ny); "
          f"dt_min {sur.dt_min:g} ns, dt_max {sur.dt_max:g} ns, h trained {sur.h_range[0]:g}-{sur.h_range[1]:g} nm")
    if worst > 1e-4:
        raise SystemExit("exported module differs from surrogate.py")


if __name__ == "__main__":
    main()
