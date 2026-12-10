"""Run the increment network and the FD kinetics from the same random hotspot field.

One list of hotspots (centre, radius, temperature, reacted or not; physical units) defines the
initial condition. From it the script builds
  - fine FD:   fd_kinetics (the port of kinetics2D.C: same residual, closure and SSP-RK3) on a
               fine grid of spacing --dx-fine; this is the reference,
  - for every coarse cell size h in --h:
      NN:        the increment surrogate (surrogate.py) on cells of h,
      coarse FD: the same FD model run directly on the grid of spacing h,
and compares them at the same output times, with the fine FD averaged onto each coarse grid.

Initial conditions are identical by construction:
  - with the fine run on (default), every coarse initial state is the block average of the
    fine initial state, so all runs start from exactly the same field;
  - with --no-fine-fd, each coarse grid is seeded directly from the hotspot list (cell area
    fractions, as in surrogate.py).
Hotspots are written to <output>_spots.csv; pass that file to --spots to rerun the exact same
field with other resolutions or steps. Without --spots they are drawn as in surrogate.py
(same --seed, --radius, --t-hot, --burnt-fraction give the same positions on the same domain).

Grid convention: FD node i holds the value of cell i, [i h, (i + 1) h), with spacing h in the
FD stencil, so the FD state and the network state are the same array on each grid.

Outputs (prefix --output):
  <output>.npz        times, hotspots, h, burnt fractions, errors and snapshots of T and Y3 for
                      every run (fine FD stored averaged onto each coarse grid), float32
  <output>_spots.csv  the hotspots: cx, cy, r (nm), T (K), burnt (0/1)
  <output>_burnt.csv  burnt fraction (mean Y3) vs time for every run
  <output>_burnt.png  burnt fraction vs time
  <output>_errors.png RMS T and Y3 error against the averaged fine FD vs time
  <output>_maps_T.png, <output>_maps_Y3.png   fields at the last output time (rows: h;
                      columns: fine FD averaged, NN, coarse FD)
  <output>_speed.png  deflagration speed vs time, and its mean vs h for NN and FD
  <output>_speed.csv  mean speed per h (NN, coarse FD), with the 1D reference

Deflagration speed: on every grid, s = (d burnt area / dt) / front length, where the front
length is the integral of |grad Y3| (exact for sharp fronts and unchanged by smearing), so it is
the same quantity at every h. The reference is the steady planar front into --t-cold computed
by the fine 1D FD (train_increment.traveling_front, --dx-fine and --dt-fd), the speed a
converged solver must give. The mean is taken over --speed-window (default: the last 3/4 of
the run, after ignition).

Large fields: FD on a 1 mm field at tens of nm is out of reach (1e9 nodes and ~1e6 RK3 steps
of 5e-4 ns, limited by the reaction rate, not the grid). Instead run a window of the same field:
  python compare_field.py --spots nn_comp.npz --window 400000 200000 --lx 50000 --ly 50000 \\
      --no-fine-fd --h 20 40 100 200 500 1000 --t-end 100 --dt-out 2 --dt 2 --t-cold 300 \\
      --model ../models/increment_surrogate_v2.pt --device cuda --output window
cuts [400, 450] x [200, 250] um out of the surrogate.py run saved as nn_comp.npz (its
hotspots are stored there), and runs NN and FD at each h on exactly those hotspots.

Cost: the fine FD dominates. It needs ~ 4 x 8 B x 8 arrays per fine node in memory and
t_end / dt_fd RK3 steps; the script prints both and stops above --max-gb. Fronts are about a
nm thick, so a fine run that resolves them (dx ~ 1 nm, dt ~ 5e-4 ns, as in training) is
practical for domains of a few um on a GPU, not for mm.

Example (GPU, 4 x 4 um, 40 hotspots, fine 1 nm vs 16, 64 and 256 nm cells, 5 ns):
  python compare_field.py --model ../models/increment_surrogate_v2.pt --lx 4096 --ly 4096 \\
      --hotspots 40 --radius 50 300 --t-hot 1500 2500 --burnt-fraction 0.3 \\
      --dx-fine 1 --h 16 64 256 --t-end 5 --dt-out 0.25 --device cuda --output cmp

Density (version-3 models): every run gets the relative density rho / --rho-ref. The fine and
coarse FD use it in conduction and heat storage (fd_kinetics, k = K (rho/RHO)^k_exp, k_exp from the
model), the network gets it as its density channel, and the fine fields are averaged onto the coarse
grids by mass (rho-weighted Y and T, plain mean of rho), as in train_increment.py. Burnt fractions
are mass-weighted. Without --microstructure the density is uniform (--rho, default 1).

Microstructures: --microstructure reads a folder written by microstructures.py / the matiatom
generator (density.csv in kg/m^3, temperature.csv in K, node values, read with microstructures.load
exactly as in training) and lays it on the domain from (0, 0) (--window X0 Y0 shifts it; the
structures are periodic). The domain defaults to the structure's size (--lx/--ly override; --micro-
cell-nm is the generator unit in nm). Its temperature.csv is the background (--micro-temperature
uniform uses --t-cold instead), and the --hotspots / --spots hotspots are added on top (--hotspots 0
for none). Every grid samples the same structure: the fine grid at its nodes, coarse grids without
a fine run by cell averages of sub-samples.
  python compare_field.py --model ../models/increment_surrogate_v3.pt \\
      --microstructure ../microstructures/ms_003 --hotspots 10 --radius 20 60 --t-hot 1500 2000 \\
      --dx-fine 0.5 --h 4 16 64 --t-end 3 --dt-out 0.1 --dt-fd 4e-4 --device cuda --output ms003

Whole-cell seeds (--seed-cells N): N cells of size --seed-cell-size (default the largest --h)
start fully reacted (Y3 = --seed-burnt) at --seed-t (3800 K), as a MOOSE run seeds single burnt
elements. They sit on that coarsest grid, so they are exact squares on every finer grid: the fine
FD and every coarse grid start from the same field (hotspots from --hotspots / --spots are still
added; use --hotspots 0 for seeds only). Positions are random (--seed) or given with --seed-at
"i,j" ... (cell indices of the seed grid); they are written to <output>_cells.csv.
  python compare_field.py --model ../models/increment_surrogate_v3.pt \\
      --microstructure ../microstructures_val_2um/ms_000 --hotspots 0 --seed-cells 3 \\
      --dx-fine 0.5 --h 25 50 100 200 --t-end 6 --dt-out 0.1 --dt-fd 4e-4 --device cuda --output cells

Same field again, network only, at other resolutions:
  python compare_field.py --model ../models/increment_surrogate_v2.pt --lx 4096 --ly 4096 \\
      --spots cmp_spots.csv --no-fine-fd --h 128 512 --t-end 5 --dt-out 0.25 --output cmp_nn
"""
import argparse
import csv
import math
import time
from functools import reduce

import numpy as np
import torch

import fd_kinetics as fd
import microstructures as micro
from surrogate import KineticsSurrogate, seed_hotspots


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_argument_group("domain and hotspots")
    g.add_argument("--lx", type=float, help="domain width, nm (rounded to whole coarse cells; "
                                           "default with --microstructure: the structure's width)")
    g.add_argument("--ly", type=float, help="domain height, nm")
    g.add_argument("--spots", help="hotspots to reuse instead of drawing new ones: a CSV (cx, cy, r, T, burnt) or "
                                   "the .npz of a surrogate.py / compare_field.py run")
    g.add_argument("--window", type=float, nargs=2, metavar=("X0", "Y0"),
                   help="with --spots / --microstructure: simulate [X0, X0 + lx] x [Y0, Y0 + ly] (nm) of that field; "
                        "hotspots are shifted and those touching the window kept")
    g.add_argument("--hotspots", type=int, default=20, help="number of random hotspots")
    g.add_argument("--radius", type=float, nargs="+", default=[100.0], help="hotspot radius, nm (value or min max)")
    g.add_argument("--t-hot", type=float, nargs="+", default=[1800.0], help="hotspot temperature, K (value or min max)")
    g.add_argument("--t-cold", type=float, default=300.0, help="background temperature, K")
    g.add_argument("--burnt-fraction", type=float, default=0.0, help="fraction of hotspots that start reacted")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--seed-cells", type=int, default=0,
                   help="whole cells of the seed grid that start fully reacted at --seed-t (MOOSE-style seeds)")
    g.add_argument("--seed-cell-size", type=float, help="seed cell size, nm (default: the largest --h)")
    g.add_argument("--seed-t", type=float, default=3800.0, help="temperature of the seed cells, K")
    g.add_argument("--seed-burnt", type=float, default=1.0, help="reacted fraction Y3 of the seed cells")
    g.add_argument("--seed-absolute", action="store_true",
                   help="seed cells get Y3 = --seed-burnt exactly (Y1 = Y2 = 0), not scaled by the reactive "
                        "fraction (MOOSE seeds with complete burn)")
    g.add_argument("--seed-at", nargs="+", metavar="I,J",
                   help="seed cells by index on the seed grid instead of random positions")
    g = p.add_argument_group("density and microstructures (version-3 models)")
    g.add_argument("--microstructure",
                   help="generator output folder (density.csv, temperature.csv), or a folder of them (--micro-index)")
    g.add_argument("--micro-index", type=int, default=0, help="which structure of a folder of them (sorted by name)")
    g.add_argument("--micro-cell-nm", type=float, default=1.0, help="nm per generator length unit (as in training)")
    g.add_argument("--micro-fraction", choices=["file", "one"], default="file",
                   help="initial reactive fraction: Y1 = fraction.csv (binder < 1, as MOOSE's fraction_csv; "
                        "burnt cells reach Y3 = fraction) or Y1 = 1 everywhere (as in training)")
    g.add_argument("--micro-temperature", choices=["file", "uniform"], default="file",
                   help="background temperature: the structure's temperature.csv, or --t-cold")
    g.add_argument("--rho", type=float, default=1.0, help="uniform relative density without --microstructure")
    g.add_argument("--rho-ref", type=float, default=1820.0, help="bulk RDX density, kg/m^3 (rho = density / rho_ref)")
    g.add_argument("--k-exp", type=float, help="conductivity exponent k = K (rho/RHO)^k_exp (default: the model's)")
    g = p.add_argument_group("resolutions and time")
    g.add_argument("--h", type=float, nargs="+", required=True,
                   help="coarse cell sizes, nm; each a whole multiple of --dx-fine")
    g.add_argument("--dx-fine", type=float, default=1.0, help="fine FD spacing, nm")
    g.add_argument("--t-end", type=float, required=True, help="simulated time, ns")
    g.add_argument("--dt-out", type=float, required=True, help="interval between compared snapshots, ns")
    g.add_argument("--dt", type=float, help="network step, ns (default --dt-out; longer steps are sub-stepped)")
    g.add_argument("--dt-fd", type=float, default=0.0005, help="fine FD RK3 step, ns (stable at dx = 1 nm)")
    g.add_argument("--dt-fd-coarse", type=float,
                   help="coarse FD RK3 step, ns (default --dt-fd; the reaction, not the grid, limits it)")
    g = p.add_argument_group("runs")
    g.add_argument("--model", default="increment_surrogate_v2.pt")
    g.add_argument("--no-fine-fd", action="store_true", help="skip the fine FD reference")
    g.add_argument("--no-coarse-fd", action="store_true", help="skip FD on the coarse grids")
    g.add_argument("--no-nn", action="store_true", help="skip the network")
    g.add_argument("--no-reference", action="store_true",
                   help="skip the fine 1D planar front that gives the reference deflagration speed")
    g.add_argument("--speed-window", type=float, nargs=2, metavar=("T0", "T1"),
                   help="time range (ns) over which front speeds are averaged (default: last 3/4 of the run)")
    g.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    g.add_argument("--max-gb", type=float, default=30.0, help="stop if a run's memory estimate is larger")
    g.add_argument("--output", default="compare")
    return p.parse_args()


# ---------------------------------------------------------------- set-up

def domain(args, ms=None):
    """Fine factors m = h / dx, and a domain that is a whole number of every coarse cell."""
    if args.lx is None or args.ly is None:
        if ms is None:
            raise SystemExit("--lx and --ly are required without --microstructure")
        size = structure_size(ms, args.micro_cell_nm)
        args.lx = size[0] if args.lx is None else args.lx
        args.ly = size[1] if args.ly is None else args.ly
    factors = []
    for h in args.h:
        m = h / args.dx_fine
        if abs(m - round(m)) > 1e-9 or round(m) < 1:
            raise SystemExit(f"--h {h:g} is not a whole multiple of --dx-fine {args.dx_fine:g}")
        factors.append(int(round(m)))
    block = reduce(math.lcm, factors) * args.dx_fine  # every coarse grid tiles this length
    Lx = max(1, round(args.lx / block)) * block
    Ly = max(1, round(args.ly / block)) * block
    return factors, Lx, Ly


def draw_spots(args, Lx, Ly):
    """Random hotspots exactly as surrogate.py draws them; or read them from --spots."""
    if args.spots:
        if args.spots.endswith(".npz"):
            with np.load(args.spots) as data:
                rows = data["hotspots"].tolist()
        else:
            with open(args.spots) as f:
                rows = [r for r in csv.reader(f) if r and not r[0].startswith("#") and r[0] != "cx"]
        spots = [(float(a), float(b), float(c), float(d), bool(int(float(e)))) for a, b, c, d, e in rows]
        if args.window:
            x0, y0 = args.window
            spots = [(cx - x0, cy - y0, r, t, b) for cx, cy, r, t, b in spots
                     if -r < cx - x0 < Lx + r and -r < cy - y0 < Ly + r]
        return spots
    if args.window and not args.microstructure:
        raise SystemExit("--window needs --spots or --microstructure (the field to cut the window from)")
    rng = np.random.default_rng(args.seed)
    spots = []
    for _ in range(args.hotspots):
        r = rng.uniform(*(args.radius * 2)[:2])
        spots.append((rng.uniform(0, Lx), rng.uniform(0, Ly), r, rng.uniform(*(args.t_hot * 2)[:2]),
                      rng.uniform() < args.burnt_fraction))
    return spots


def seed_cells(args, Lx, Ly):
    """Seed cells (i, j) on the grid of --seed-cell-size; returns (H, list of (i, j))."""
    if not args.seed_cells and not args.seed_at:
        return None, []
    H = args.seed_cell_size or max(args.h)
    for h in args.h:
        if abs(H / h - round(H / h)) > 1e-9:
            raise SystemExit(f"--seed-cell-size {H:g} must be a whole multiple of every --h (not of {h:g})")
    nx, ny = round(Lx / H), round(Ly / H)
    if abs(nx * H - Lx) > 1e-6 or abs(ny * H - Ly) > 1e-6:
        raise SystemExit(f"the domain {Lx:g} x {Ly:g} nm is not a whole number of seed cells of {H:g} nm")
    if args.seed_at:
        cells = [tuple(int(v) for v in c.split(",")) for c in args.seed_at]
        bad = [c for c in cells if not (0 <= c[0] < nx and 0 <= c[1] < ny)]
        if bad:
            raise SystemExit(f"--seed-at {bad} outside the {nx} x {ny} seed grid")
    else:
        if args.seed_cells > nx * ny:
            raise SystemExit(f"--seed-cells {args.seed_cells} > {nx * ny} cells of the seed grid")
        rng = np.random.default_rng(args.seed + 7919)
        flat = rng.choice(nx * ny, size=args.seed_cells, replace=False)
        cells = [(int(k // ny), int(k % ny)) for k in flat]
    return H, cells


def apply_seed_cells(U, h, H, cells, t_seed, burnt, frac, absolute=False):
    """Set the seed squares on a grid of cell h (H a multiple of h): T, and Y3 = burnt * f,
    Y1 = (1 - burnt) * f, with f the reactive fraction (Y1 + Y2 + Y3 = f, as in MOOSE)."""
    m = round(H / h)
    for i, j in cells:
        block = (slice(i * m, (i + 1) * m), slice(j * m, (j + 1) * m))
        f = 1.0 if absolute else frac[block]
        U[3][block] = t_seed
        U[2][block], U[1][block], U[0][block] = burnt * f, 0.0, (1.0 - burnt) * f
    return U


def write_spots(path, spots):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cx", "cy", "r", "T", "burnt"])
        for cx, cy, r, t, burnt in spots:
            w.writerow([f"{cx:.6g}", f"{cy:.6g}", f"{r:.6g}", f"{t:.6g}", int(burnt)])


def state(T, Y):
    """(Y1, Y2, Y3, T) as one (4, nx, ny) array."""
    return np.concatenate([Y, T[None]], 0)


def restrict(U, m):
    """Block average of (..., nx, ny) by m x m."""
    *lead, nx, ny = U.shape
    return U.reshape(*lead, nx // m, m, ny // m, m).mean(axis=(-3, -1))


def restrict_mass(U, rho, m):
    """Mass-weighted block average (train_increment.restrict_state): rho-weighted U, plain mean rho."""
    rc = restrict(rho, m)
    return restrict(U * rho, m) / rc, rc


def load_structure(args):
    """The --microstructure folder (or the --micro-index-th one under it), read as in training."""
    if not args.microstructure:
        return None
    folders = micro.find(args.microstructure)
    if not folders:
        raise SystemExit(f"no microstructure (folder with density.csv) in {args.microstructure}")
    if not 0 <= args.micro_index < len(folders):
        raise SystemExit(f"--micro-index {args.micro_index}: {args.microstructure} has {len(folders)} structures")
    return micro.load(folders[args.micro_index])


def structure_size(ms, cell_nm):
    """Periodic size of a structure, nm: its cells (nodes - 1) times the node spacing."""
    return ((len(ms["x"]) - 1) * (ms["x"][1] - ms["x"][0]) * cell_nm,
            (len(ms["y"]) - 1) * (ms["y"][1] - ms["y"][0]) * cell_nm)


def material_fields(args, ms, nx, ny, h):
    """Relative density and background temperature as cell averages on an nx x ny grid of cells h.

    With a microstructure: sub x sub samples per cell (sub = cell size / structure spacing, at least
    1, at most 16) of its node fields, periodic bilinear as microstructures.sample, offset by
    --window; T averaged by mass. Without: uniform --rho and --t-cold."""
    if ms is None:
        return np.full((nx, ny), args.rho), np.full((nx, ny), args.t_cold), np.ones((nx, ny))
    hs = min(ms["x"][1] - ms["x"][0], ms["y"][1] - ms["y"][0]) * args.micro_cell_nm
    sub = int(min(16, max(1, math.ceil(h / hs - 1e-9))))
    x0, y0 = args.window or (0.0, 0.0)
    offsets = (np.arange(sub) + 0.5) / sub
    u = (x0 + ((np.arange(nx)[:, None] + offsets[None, :]) * h).reshape(-1)) / ((ms["x"][1] - ms["x"][0]) * args.micro_cell_nm)
    v = (y0 + ((np.arange(ny)[:, None] + offsets[None, :]) * h).reshape(-1)) / ((ms["y"][1] - ms["y"][0]) * args.micro_cell_nm)
    shape = (len(ms["x"]) - 1, len(ms["y"]) - 1)
    rho = micro._periodic_bilinear(ms["density"][:shape[0], :shape[1]], u, v) / args.rho_ref
    rho_c = rho.reshape(nx, sub, ny, sub).mean(axis=(1, 3))
    if args.micro_temperature == "file":
        T = micro._periodic_bilinear(ms["temperature"][:shape[0], :shape[1]], u, v)
        T_c = (rho * T).reshape(nx, sub, ny, sub).mean(axis=(1, 3)) / rho_c
    else:
        T_c = np.full((nx, ny), args.t_cold)
    if args.micro_fraction == "file" and "fraction" in ms:
        f = np.clip(micro._periodic_bilinear(ms["fraction"][:shape[0], :shape[1]], u, v), 0.0, 1.0)
        f_c = (rho * f).reshape(nx, sub, ny, sub).mean(axis=(1, 3)) / rho_c  # mass fraction: mass-weighted
    else:
        f_c = np.ones((nx, ny))
    return rho_c, T_c, f_c


def fd_limit(h, rho, k_exp):
    """Conduction limit of the FD step on cells h with relative density rho (numpy)."""
    return fd.stable_dt(h, h, float(rho.min()), float(max(rho.min() ** k_exp, rho.max() ** k_exp)))


def fd_memory_gb(nx, ny):
    return nx * ny * 4 * 8 * 8 / 1e9  # (4 channels) x float64 x (state, RK3 stages, residual temporaries)


# ---------------------------------------------------------------- runs

def front_length(Y3, h):
    """Length of the burnt/unburnt interface, nm: integral of |grad Y3| (coarea formula).

    Holds for sharp and smeared fronts alike, so it measures the same thing on every grid."""
    gx, gy = np.gradient(Y3.astype(np.float64), h)
    return float(np.sqrt(gx * gx + gy * gy).sum() * h * h)


class Run:
    """Snapshots (on the coarse grid of index k, cell size h) of one solver."""

    def __init__(self, name, k, h, rho, frac=None):
        self.name, self.k, self.h, self.rho = name, k, h, rho
        self.frac = np.ones_like(rho) if frac is None else frac
        self.reactive_mass = float((rho * self.frac).sum())
        self.T, self.Y3, self.burnt, self.area, self.length = [], [], [], [], []

    def record(self, U):
        """U: (4, nx, ny) numpy on this run's coarse grid."""
        self.T.append(U[3].astype(np.float32))
        self.Y3.append(U[2].astype(np.float32))
        self.burnt.append(float((U[2] * self.rho).sum()) / self.reactive_mass)  # of the reactive mass
        b = U[2] / np.maximum(self.frac, 1e-6)  # reacted share of each cell's reactive fraction, 0-1
        self.area.append(float(b.sum()) * self.h * self.h)
        self.length.append(front_length(b, self.h))

    def speeds(self, times):
        """Deflagration speed between outputs, nm/ns = m/s: (dA/dt) / mean front length."""
        A, L, t = np.array(self.area), np.array(self.length), np.array(times)
        Lm = 0.5 * (L[1:] + L[:-1])
        with np.errstate(divide="ignore", invalid="ignore"):
            s = np.diff(A) / np.diff(t) / Lm
        s[Lm < 2 * self.h] = np.nan  # no front left (or none yet)
        return 0.5 * (t[1:] + t[:-1]), s


def reference_speed(t_cold, dx, dt, rho=1.0, k_exp=0.0):
    """Steady planar front into unreacted material at t_cold and relative density rho from the fine
    1D FD (train_increment.traveling_front)."""
    from types import SimpleNamespace
    from train_increment import traveling_front
    ns = SimpleNamespace(dx=dx, profile_length=800.0, dt_fine=dt, k_exp=k_exp)
    return traveling_front(t_cold, ns, rho)["speed"]


def fd_march(U, dt_out, dt_fd, h, check, rho=None, k_exp=0.0):
    U = fd.advance(U, dt_out, dt_fd, h, h, rho, k_exp)
    if not torch.isfinite(U).all():
        raise RuntimeError(f"{check}: FD became non-finite; lower the FD step")
    return U


def main():
    args = parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ms = load_structure(args)
    factors, Lx, Ly = domain(args, ms)
    dx = args.dx_fine
    nxf, nyf = round(Lx / dx), round(Ly / dx)
    n_out = max(1, round(args.t_end / args.dt_out))
    dt_out = args.t_end / n_out
    dt_nn = args.dt or dt_out
    nn_sub = max(1, math.ceil(dt_out / dt_nn - 1e-9))
    dt_fd_coarse = args.dt_fd_coarse or args.dt_fd
    device = torch.device(args.device)
    run_fine = not args.no_fine_fd
    model = None if args.no_nn else KineticsSurrogate(args.model, args.device)
    k_exp = args.k_exp if args.k_exp is not None else (model.cfg.get("k_exp", 0.0) if model is not None else 0.0)
    if ms is not None:
        sx, sy = structure_size(ms, args.micro_cell_nm)
        p = ms.get("params", {})
        print(f"microstructure {ms['name']}: {sx / 1000:g} x {sy / 1000:g} um"
              + (f", up {p['up']:g} km/s" if "up" in p else "")
              + f"; background T {'from temperature.csv' if args.micro_temperature == 'file' else f'{args.t_cold:g} K'}")

    print(f"domain {Lx / 1000:g} x {Ly / 1000:g} um; "
          + (f"fine {nxf} x {nyf} nodes of {dx:g} nm; " if run_fine else "")
          + f"coarse h {', '.join(f'{h:g}' for h in args.h)} nm; {n_out} outputs every {dt_out:g} ns to {args.t_end:g} ns")
    if run_fine:
        gb = fd_memory_gb(nxf, nyf)
        steps = math.ceil(args.t_end / args.dt_fd)
        print(f"fine FD: {nxf * nyf:.3g} nodes, ~{gb:.2f} GB, {steps} RK3 steps of {args.dt_fd:g} ns")
        if gb > args.max_gb:
            raise SystemExit(f"fine FD needs ~{gb:.1f} GB > --max-gb {args.max_gb:g}; use a smaller domain, "
                             f"a larger --dx-fine, or --no-fine-fd")

    spots = draw_spots(args, Lx, Ly)
    write_spots(f"{args.output}_spots.csv", spots)
    print(f"{len(spots)} hotspots ({sum(s[4] for s in spots)} reacted) -> {args.output}_spots.csv")
    H_seed, cells = seed_cells(args, Lx, Ly)
    if cells:
        with open(f"{args.output}_cells.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["i", "j", "x0_nm", "y0_nm", "size_nm", "T", "Y3"])
            for i, j in cells:
                w.writerow([i, j, f"{i * H_seed:g}", f"{j * H_seed:g}", f"{H_seed:g}", f"{args.seed_t:g}", f"{args.seed_burnt:g}"])
        print(f"{len(cells)} seed cells of {H_seed:g} nm at {args.seed_t:g} K, Y3 {args.seed_burnt:g}: "
              + " ".join(f"({i},{j})" for i, j in cells) + f" -> {args.output}_cells.csv")
    small = sum(s[2] < 0.5 * max(args.h) for s in spots)
    if small:
        print(f"note: {small} hotspots are smaller than half of the largest cell; on that grid they become a "
              f"partial-cell temperature rise")

    # initial states: block averages of the fine field, or seeded per grid without the fine run
    # density and background: sampled on the fine grid and averaged by mass, or per coarse grid
    if run_fine:
        rho_f, Tb, frac_f = material_fields(args, ms, nxf, nyf, dx)
        stable = fd_limit(dx, rho_f, k_exp)
        if args.dt_fd > stable:
            raise SystemExit(f"--dt-fd {args.dt_fd:g} ns is above the conduction limit {stable:.3g} ns at {dx:g} nm "
                             f"(rho min {rho_f.min():.2f})")
        Tf, Yf = seed_hotspots(nxf, nyf, dx, dx, spots, Tb, sub=1)
        U_fine0 = state(Tf, Yf * frac_f)
        if cells:
            apply_seed_cells(U_fine0, dx, H_seed, cells, args.seed_t, args.seed_burnt, frac_f, args.seed_absolute)
        coarse0, rho_c = zip(*[restrict_mass(U_fine0, rho_f, m) for m in factors])
        frac_c = [restrict_mass(frac_f[None], rho_f, m)[0][0] for m in factors]
    else:
        coarse0, rho_c, frac_c = [], [], []
        for h in args.h:
            n = (round(Lx / h), round(Ly / h))
            r, Tb, fr = material_fields(args, ms, *n, h)
            T, Y = seed_hotspots(*n, h, h, spots, Tb)
            U0 = state(T, Y * fr)
            if cells:
                apply_seed_cells(U0, h, H_seed, cells, args.seed_t, args.seed_burnt, fr, args.seed_absolute)
            coarse0.append(U0)
            rho_c.append(r)
            frac_c.append(fr)
    rho_all = rho_f if run_fine else rho_c[0]
    rho_mean = float(rho_all.mean())
    t_back = float(np.mean(Tb)) if run_fine or ms is not None else args.t_cold
    print(f"relative density {rho_all.min():.3f}-{rho_all.max():.3f} (mean {rho_mean:.3f}), k_exp {k_exp:g}"
          + (f"; background T {np.min(Tb):.0f}-{np.max(Tb):.0f} K" if ms is not None else "")
          + (f"; reactive fraction Y1(0) {np.min(frac_c[0]):.3f}-{np.max(frac_c[0]):.3f}" if ms is not None else ""))
    if model is not None:
        if model.version < 3 and rho_all.max() - rho_all.min() > 1e-9:
            print(f"warning: {args.model} (version {model.version}) has no density input; only the FD runs see rho")
        lo_r, hi_r = model.cfg.get("rho_range", (1.0, 1.0))
        if model.version >= 3 and (rho_all.min() < lo_r - 1e-6 or rho_all.max() > hi_r + 1e-6):
            print(f"note: density outside the trained {lo_r:g}-{hi_r:g}")

    runs = []
    fine_runs = [Run("fine FD", k, h, rho_c[k], frac_c[k]) for k, h in enumerate(args.h)] if run_fine else []
    nn_runs = [] if args.no_nn else [Run("NN", k, h, rho_c[k], frac_c[k]) for k, h in enumerate(args.h)]
    fdc_runs = [] if args.no_coarse_fd else [Run("coarse FD", k, h, rho_c[k], frac_c[k]) for k, h in enumerate(args.h)]
    s_ref = None
    if not args.no_reference:
        start = time.time()
        s_ref = reference_speed(t_back, args.dx_fine, args.dt_fd, rho_mean, k_exp)
        print(f"reference: fine 1D planar front ({args.dx_fine:g} nm) into {t_back:g} K at rho {rho_mean:.3f}: "
              f"{s_ref:.1f} m/s ({time.time() - start:.0f} s)", flush=True)
    runs = fine_runs + nn_runs + fdc_runs
    times = [k * dt_out for k in range(n_out + 1)]
    timing = {}

    # fine FD reference
    if run_fine:
        U = torch.tensor(U_fine0, dtype=torch.float64, device=device)
        rho_t = torch.tensor(rho_f, dtype=torch.float64, device=device)
        for run, m in zip(fine_runs, factors):
            run.record(restrict_mass(U_fine0, rho_f, m)[0])
        start = time.time()
        for s in range(1, n_out + 1):
            U = fd_march(U, dt_out, args.dt_fd, dx, "fine FD", rho_t, k_exp)
            Un = U.cpu().numpy()
            for run, m in zip(fine_runs, factors):
                run.record(restrict_mass(Un, rho_f, m)[0])
            print(f"fine FD   t = {times[s]:7.3f} ns  burnt {fine_runs[0].burnt[-1]:6.1%}  "
                  f"T max {Un[3].max():6.0f} K  {time.time() - start:7.1f} s", flush=True)
        timing["fine FD"] = time.time() - start
        del U, rho_t

    # network and coarse FD on every coarse grid
    if model is not None:
        lo, hi = model.h_range
        print(f"model {args.model}: trained h {lo:g}-{hi:g} nm, dt {model.dt_min:g}-{model.dt_max:g} ns; "
              f"network step {dt_out / nn_sub:g} ns ({nn_sub} per output)")
    for k, h in enumerate(args.h):
        U0 = coarse0[k]
        if model is not None:
            run = nn_runs[k]
            run.record(U0)
            T = torch.tensor(U0[3], dtype=torch.float32, device=model.device)
            Y = torch.tensor(U0[:3], dtype=torch.float32, device=model.device)
            r = torch.tensor(rho_c[k], dtype=torch.float32, device=model.device) if model.version >= 3 else None
            start = time.time()
            for s in range(1, n_out + 1):
                for _ in range(nn_sub):
                    T, Y = model.predict(T, Y, dt_out / nn_sub, h=(h, h), rho=r)
                run.record(np.concatenate([Y.cpu().numpy(), T.cpu().numpy()[None]], 0))
            timing[f"NN h={h:g}"] = time.time() - start
            print(f"NN        h = {h:6g} nm: burnt {run.burnt[-1]:6.1%} at {args.t_end:g} ns, "
                  f"{timing[f'NN h={h:g}']:.1f} s", flush=True)
        if not args.no_coarse_fd:
            run = fdc_runs[k]
            run.record(U0)
            U = torch.tensor(U0, dtype=torch.float64, device=device)
            rho_t = torch.tensor(rho_c[k], dtype=torch.float64, device=device)
            step = min(dt_fd_coarse, fd_limit(h, rho_c[k], k_exp))
            print(f"coarse FD h = {h:6g} nm: {U0[0].size:.3g} nodes, {math.ceil(args.t_end / step)} RK3 steps "
                  f"of {step:g} ns", flush=True)
            start = time.time()
            for s in range(1, n_out + 1):
                U = fd_march(U, dt_out, step, h, f"coarse FD h = {h:g} nm", rho_t, k_exp)
                run.record(U.cpu().numpy())
                if s == 1 or s % max(1, n_out // 10) == 0:
                    elapsed = time.time() - start
                    print(f"  t = {times[s]:7.3f} ns  burnt {run.burnt[-1]:6.1%}  {elapsed:7.1f} s, "
                          f"~{elapsed / s * (n_out - s):.0f} s left", flush=True)
            timing[f"coarse FD h={h:g}"] = time.time() - start
            print(f"coarse FD h = {h:6g} nm: burnt {run.burnt[-1]:6.1%} at {args.t_end:g} ns, "
                  f"{timing[f'coarse FD h={h:g}']:.1f} s", flush=True)

    # errors against the averaged fine FD
    errors = {}
    if run_fine:
        for run in nn_runs + fdc_runs:
            ref = fine_runs[run.k]
            eT = [float(np.sqrt(np.mean((a - b) ** 2))) for a, b in zip(run.T, ref.T)]
            eY = [float(np.sqrt(np.mean((a - b) ** 2))) for a, b in zip(run.Y3, ref.Y3)]
            errors[(run.name, run.k)] = (eT, eY)
            print(f"{run.name:9s} h = {args.h[run.k]:6g} nm vs fine FD at {args.t_end:g} ns: "
                  f"RMS T {eT[-1]:7.1f} K, RMS Y3 {eY[-1]:.3f}, burnt {run.burnt[-1]:6.1%} "
                  f"(fine {ref.burnt[-1]:6.1%})")

    # deflagration speed of every run, averaged over the speed window
    t0, t1 = args.speed_window or (0.25 * args.t_end, args.t_end)
    mean_speed = {}
    print(f"deflagration speed, mean over {t0:g}-{t1:g} ns (m/s)"
          + (f"; 1D fine reference {s_ref:.1f}" if s_ref else "") + ":")
    for run in fine_runs[:1] + nn_runs + fdc_runs:
        tm, s = run.speeds(times)
        use = (tm >= t0) & (tm <= t1) & np.isfinite(s)
        mean_speed[run] = float(np.mean(s[use])) if use.any() else float("nan")
        label = f"fine FD ({dx:g} nm)" if run.name == "fine FD" else f"{run.name} h = {args.h[run.k]:g} nm"
        print(f"  {label:24s} {mean_speed[run]:7.1f}"
              + (f"  ({mean_speed[run] / s_ref:5.1%} of reference)" if s_ref else ""))

    # ---------------------------------------------------------------- outputs
    def key(run):
        return f"{run.name.replace(' ', '_')}_h{args.h[run.k]:g}"

    data = dict(times=np.array(times), h=np.array(args.h), dx_fine=dx, extent=np.array([Lx, Ly]),
                hotspots=np.array(spots, dtype=float).reshape(-1, 5), t_cold=t_back, rho_mean=rho_mean, k_exp=k_exp,
                microstructure=ms["name"] if ms is not None else "",
                seed_cells=np.array(cells, dtype=int).reshape(-1, 2), seed_cell_size=H_seed or 0.0)
    for k, h in enumerate(args.h):
        data[f"rho_h{h:g}"] = np.asarray(rho_c[k], dtype=np.float32)
        data[f"frac_h{h:g}"] = np.asarray(frac_c[k], dtype=np.float32)
    for run in runs:
        data[f"T_{key(run)}"] = np.array(run.T)
        data[f"Y3_{key(run)}"] = np.array(run.Y3)
        data[f"burnt_{key(run)}"] = np.array(run.burnt)
        data[f"front_length_{key(run)}"] = np.array(run.length)
        data[f"speed_{key(run)}"] = run.speeds(times)[1]
    data["speed_times"] = 0.5 * (np.array(times[1:]) + np.array(times[:-1]))
    data["speed_window"] = np.array([t0, t1])
    if s_ref:
        data["reference_speed"] = s_ref
    for (name, k), (eT, eY) in errors.items():
        data[f"rmsT_{name.replace(' ', '_')}_h{args.h[k]:g}"] = np.array(eT)
        data[f"rmsY3_{name.replace(' ', '_')}_h{args.h[k]:g}"] = np.array(eY)
    np.savez_compressed(f"{args.output}.npz", **data)

    burnt_runs = fine_runs[:1] + nn_runs + fdc_runs  # the fine burnt fraction is the same on every grid
    with open(f"{args.output}_burnt.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_ns"] + [("fine FD" if r.name == "fine FD" else f"{r.name} h={args.h[r.k]:g}")
                                  for r in burnt_runs])
        for s, t in enumerate(times):
            w.writerow([f"{t:.6g}"] + [f"{r.burnt[s]:.6g}" for r in burnt_runs])

    colors = [f"C{k}" for k in range(len(args.h))]
    fig, ax = plt.subplots(figsize=(6, 4), constrained_layout=True)
    if run_fine:
        ax.plot(times, fine_runs[0].burnt, "k-", lw=2, label=f"fine FD ({dx:g} nm)")
    for run in nn_runs:
        ax.plot(times, run.burnt, "--", color=colors[run.k], label=f"NN {args.h[run.k]:g} nm")
    for run in fdc_runs:
        ax.plot(times, run.burnt, ":", color=colors[run.k], label=f"coarse FD {args.h[run.k]:g} nm")
    ax.set_xlabel("time (ns)")
    ax.set_ylabel("burnt fraction (Y3 / reactive mass)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.savefig(f"{args.output}_burnt.png", dpi=150)
    plt.close(fig)

    with open(f"{args.output}_speed.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["h_nm", "NN_m_per_s", "coarse_FD_m_per_s", "reference_1D_m_per_s", "fine_FD_2D_m_per_s"])
        for k, h in enumerate(args.h):
            nn = next((mean_speed[r] for r in nn_runs if r.k == k), float("nan"))
            fc = next((mean_speed[r] for r in fdc_runs if r.k == k), float("nan"))
            fine = mean_speed[fine_runs[0]] if fine_runs else float("nan")
            w.writerow([f"{h:g}", f"{nn:.6g}", f"{fc:.6g}", f"{s_ref:.6g}" if s_ref else "nan", f"{fine:.6g}"])

    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for run in fine_runs[:1] + nn_runs + fdc_runs:
        tm, s = run.speeds(times)
        if run.name == "fine FD":
            axes[0].plot(tm, s, "k-", lw=2, label=f"fine FD ({dx:g} nm)")
        else:
            axes[0].plot(tm, s, "--" if run.name == "NN" else ":", color=colors[run.k],
                         label=f"{run.name} {args.h[run.k]:g} nm")
    axes[0].axvspan(t0, t1, color="0.9", zorder=0)
    axes[0].set_xlabel("time (ns)")
    axes[0].set_ylabel("deflagration speed (m/s)")
    axes[0].legend(fontsize=7)
    hs = np.array(args.h)
    if nn_runs:
        axes[1].plot(hs, [mean_speed[r] for r in nn_runs], "o-", color="C0", label="NN")
    if fdc_runs:
        axes[1].plot(hs, [mean_speed[r] for r in fdc_runs], "s-", color="C3", label="FD")
    if fine_runs:
        axes[1].axhline(mean_speed[fine_runs[0]], color="k", ls="--", label=f"fine FD 2D ({dx:g} nm)")
    if s_ref:
        axes[1].axhline(s_ref, color="k", ls=":", label=f"1D front, {dx:g} nm")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("cell size h (nm)")
    axes[1].set_ylabel(f"mean speed {t0:g}-{t1:g} ns (m/s)")
    axes[1].set_ylim(bottom=0)
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.savefig(f"{args.output}_speed.png", dpi=150)
    plt.close(fig)

    if errors:
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
        for (name, k), (eT, eY) in errors.items():
            style = "--" if name == "NN" else ":"
            axes[0].plot(times, eT, style, color=colors[k], label=f"{name} {args.h[k]:g} nm")
            axes[1].plot(times, eY, style, color=colors[k], label=f"{name} {args.h[k]:g} nm")
        axes[0].set_ylabel("RMS T error (K)")
        axes[1].set_ylabel("RMS Y3 error")
        for ax in axes:
            ax.set_xlabel("time (ns)")
            ax.grid(alpha=0.3)
        axes[0].legend(fontsize=8)
        fig.savefig(f"{args.output}_errors.png", dpi=150)
        plt.close(fig)

    columns = [c for c in (fine_runs, nn_runs, fdc_runs) if c]
    titles = [c[0].name + (" (averaged)" if c[0].name == "fine FD" else "") for c in columns]
    extent = [0, Lx / 1000, 0, Ly / 1000]
    Tmax = max(r.T[-1].max() for r in runs)
    for field, cmap, lo, hi in (("T", "inferno", min(r.T[0].min() for r in runs), Tmax), ("Y3", "viridis", 0, 1)):
        rows, cols = len(args.h), len(columns)
        fig, axes = plt.subplots(rows, cols, figsize=(3.6 * cols + 1, rows * (3.2 * Ly / Lx + 0.6) + 0.5),
                                 squeeze=False, constrained_layout=True)
        for c, col in enumerate(columns):
            for run in col:
                im = axes[run.k, c].imshow(getattr(run, field)[-1].T, origin="lower", extent=extent, cmap=cmap,
                                           vmin=lo, vmax=hi, interpolation="nearest")
            axes[0, c].set_title(titles[c])
        for k, h in enumerate(args.h):
            axes[k, 0].set_ylabel(f"h = {h:g} nm\ny (um)")
        for ax in axes[-1]:
            ax.set_xlabel("x (um)")
        fig.colorbar(im, ax=axes, shrink=0.8, label=f"{field} at {args.t_end:g} ns")
        fig.savefig(f"{args.output}_maps_{field}.png", dpi=150)
        plt.close(fig)

    if rho_all.max() - rho_all.min() > 1e-9:
        fig, axes = plt.subplots(1, len(args.h), figsize=(3.6 * len(args.h) + 1, 3.2 * Ly / Lx + 0.9),
                                 squeeze=False, constrained_layout=True)
        for k, h in enumerate(args.h):
            im = axes[0, k].imshow(np.asarray(rho_c[k]).T, origin="lower", extent=extent, cmap="cividis",
                                   vmin=rho_all.min(), vmax=rho_all.max(), interpolation="nearest")
            axes[0, k].set_title(f"h = {h:g} nm")
            axes[0, k].set_xlabel("x (um)")
        axes[0, 0].set_ylabel("y (um)")
        fig.colorbar(im, ax=axes, shrink=0.8, label="relative density rho / rho_ref")
        fig.savefig(f"{args.output}_density.png", dpi=150)
        plt.close(fig)

    print("time: " + ", ".join(f"{k} {v:.1f} s" for k, v in timing.items()))
    print(f"saved {args.output}.npz, {args.output}_spots.csv, {args.output}_burnt.csv/.png, "
          f"{args.output}_speed.csv/.png"
          f"{', ' + args.output + '_errors.png' if errors else ''}, {args.output}_maps_T.png, {args.output}_maps_Y3.png")


if __name__ == "__main__":
    main()
