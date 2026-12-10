"""v5: v2 with an explicit density input, fine-tuned from v2's weights.

The model is train_increment.Stepper at architecture version 3 with v2's size (width 48, depth 6):
  - inputs: v2's (Y1, Y2, Y3, T) plus log(rho / RHO), one value per cell, constant in time,
  - conduction: alpha = k / (rho cv) is put into the update, not learned. The prior face conductance
    is alpha_ref dt / (h^2 rho_f) (k fixed, --k-exp 0) and the update is written for the energy rho T,
    so a cell's temperature changes by its energy change / rho (energy conserved across density jumps,
    monotone as in v2). At rho = 1 this is exactly v2's update,
  - reaction and heat release per unit mass, as in v2 (no density in them).
The weights start as v2's (--init); the density channel's input weights start at zero, so before
training v5 gives v2's output exactly (checked at start-up on random fields at rho = 1).

Training data:
  A. v2's fine FD runs as they are (--v2-data, the cached increment_data.pt; uniform rho = 1),
     replayed so v5 keeps v2's behaviour in pure RDX,
  A'. new fine FD runs on two-phase fields (--runs): a straight interface at a random angle splits the
     window into RDX (rho = 1) and binder (rho from --binder-rho, uniform), with one hotspot on the
     RDX side and one on the binder side. Everything else is v2's: n, dx, dt, length, hotspot radius
     and temperature, burnt fraction, background --t-cold. Y1 = 1 everywhere (density only),
  B. v2's synthetic large-cell fronts, now from 1D fronts at --profile-rhos (rho = 1 plus binder
     densities, at v2's 1 nm spacing), in two kinds:
       uniform    one density in the whole window (as v2, any of the densities),
       interface  RDX and binder on the two sides of a straight interface, each burning with its own
                  1D front; arrival times from the burnt region are first-arrival times with the
                  two speeds (direct, refracted across the interface, and the head wave along it),
                  and each point gets its phase's profile at u = S_phase (t_arrival - t).
     Fine FD can reach only h <= 128 nm (n = 512 at 1 nm); B is what teaches density at um cells.
Batches: --synth-fraction synthetic (of those --interface-fraction two-phase), the rest FD (of those
--new-fraction from the new runs).

Example:
  python -u train_v5.py --init ../models/increment_surrogate_v2.pt \\
      --v2-data /scratch/gilbreth/gonz1075/reactive-solver/increment_data.pt \\
      --data /scratch/gilbreth/gonz1075/v5/two_phase_runs.pt --runs 32 \\
      --gen-device cuda --device cuda --out ../models/increment_surrogate_v5.pt

The checkpoint is a version-3 model (surrogate.py, compare_field.py, speed_check.py and
export_torchscript.py load it as is; MOOSE: 8-channel input, surrogate_density: reference).
Units nm, ns, K.
"""
import argparse
import math
import os
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F

import fd_kinetics as fd
import train_increment as ti

RELEASE = "v5"
ARCH_VERSION = 3  # train_increment.Stepper version: v2 + density channel + 1/rho conduction


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--init", type=Path, required=True, help="v2 checkpoint to start from (also gives v2's settings)")
    p.add_argument("--v2-data", type=Path, required=True, help="v2's cached FD runs (increment_data.pt)")
    p.add_argument("--data", type=Path, required=True, help="cache of the new two-phase runs (made if missing)")
    p.add_argument("--out", type=Path, required=True)
    g = p.add_argument_group("new two-phase FD runs (everything else as in v2)")
    g.add_argument("--runs", type=int, default=32, help="training runs")
    g.add_argument("--holdout", type=int, default=2, help="extra runs kept for evaluation")
    g.add_argument("--binder-rho", type=float, nargs=2, default=[0.75, 0.90],
                   help="binder relative density range (unshocked table values / 1820)")
    g.add_argument("--interface-offset", type=float, default=60.0, help="interface within +- this of the center, nm")
    g.add_argument("--spot-gap", type=float, nargs=2, default=[5.0, 150.0],
                   help="distance from a hotspot's edge to the interface, nm")
    g = p.add_argument_group("synthetic large-cell fronts")
    g.add_argument("--profile-rhos", type=float, nargs="+",
                   help="1D front densities (default: 1 and 3 across --binder-rho)")
    g.add_argument("--profile-dx", type=float, help="1D front spacing, nm (default: v2's, its --dx = 1 nm)")
    g.add_argument("--interface-fraction", type=float, default=0.5, help="share of synthetic batches with an interface")
    g.add_argument("--interface-samples", type=int, default=1024, help="points along the interface for the arrival times")
    g = p.add_argument_group("training")
    g.add_argument("--synth-fraction", type=float, help="share of synthetic batches (default: v2's, 0.5)")
    g.add_argument("--new-fraction", type=float, default=0.5, help="share of FD batches from the new runs")
    g.add_argument("--epochs", type=int, default=2000)
    g.add_argument("--lr", type=float, default=1e-4)
    g.add_argument("--batch", type=int, help="default: v2's (16)")
    g.add_argument("--seed", type=int, default=5)
    g.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    g.add_argument("--gen-device", default="cuda" if torch.cuda.is_available() else "cpu")
    g.add_argument("--profile-workers", type=int, default=0)
    g.add_argument("--skip-eval", action="store_true", help="no held-out evaluation at the end")
    a = p.parse_args()
    if a.profile_rhos is None:
        a.profile_rhos = [1.0] + list(np.linspace(*a.binder_rho, 3))
    if 1.0 not in a.profile_rhos:
        a.profile_rhos = [1.0] + a.profile_rhos
    return a


def settings(cli):
    """v2's training settings with the v5 options on top (a namespace train_increment's helpers accept)."""
    v2 = torch.load(cli.init, map_location="cpu", weights_only=False)
    a = dict(v2["args"])
    a.setdefault("k_exp", 0.0)
    a.setdefault("burnt_level", [1.0, 1.0])  # v2: burnt hotspots fully reacted
    a.setdefault("profile_workers", 0)
    a["profile_dx"] = cli.profile_dx or a.get("profile_dx") or a["dx"]  # v2's fronts: at its --dx (1 nm)
    for k in ("runs", "holdout", "binder_rho", "interface_offset", "spot_gap", "profile_rhos",
              "interface_fraction", "interface_samples", "new_fraction", "epochs", "lr", "seed", "device",
              "gen_device", "profile_workers", "out", "data", "v2_data", "init", "skip_eval"):
        a[k] = getattr(cli, k)
    if cli.synth_fraction is not None:
        a["synth_fraction"] = cli.synth_fraction
    if cli.batch is not None:
        a["batch"] = cli.batch
    a["rho_range"] = [min(cli.profile_rhos), max(cli.profile_rhos)]
    a["loss_csv"] = None
    return argparse.Namespace(**a), v2


# ---------------------------------------------------------------- model

def build_model(args, v2, device):
    """Version-3 Stepper of v2's size with v2's weights; the density input starts at zero weight."""
    model = ti.Stepper(args.width, args.depth, args.dt_ref, args.h_ref, version=ARCH_VERSION, k_exp=0.0)
    state = dict(v2["model"])
    w = state["convs.0.weight"]  # v2: inputs (Y1, Y2, Y3, T, 5 conditioning); v5: (Y1, Y2, Y3, T, log rho, 5)
    state["convs.0.weight"] = torch.cat([w[:, :4], torch.zeros_like(w[:, :1]), w[:, 4:]], dim=1)
    model.load_state_dict(state)
    return model.to(device)


@torch.no_grad()
def check_warm_start(model, v2_state, args, device):
    ref = ti.Stepper(args.width, args.depth, args.dt_ref, args.h_ref, version=2).to(device)
    ref.load_state_dict(v2_state)
    gen = torch.Generator().manual_seed(0)
    worst = 0.0
    for h, dt in ((4.0, 0.005), (64.0, 0.1), (1000.0, 2.0)):
        Y1 = torch.rand(2, 40, 40, generator=gen)
        Y2 = (1 - Y1) * torch.rand(2, 40, 40, generator=gen)
        U = torch.stack([Y1, Y2, 1 - Y1 - Y2, 300 + 3000 * torch.rand(2, 40, 40, generator=gen)], 1).to(device)
        a, b = model(U, dt, h, h, None), ref(U, dt, h, h)
        worst = max(worst, (a - b)[:, :3].abs().max().item(), (a - b)[:, 3].abs().max().item() / 1000)
    print(f"warm start: v5 at rho = 1 vs v2, largest difference {worst:.1e} (Y, T/1000 K)", flush=True)
    if worst > 1e-4:
        raise SystemExit("v5 does not reproduce v2 at rho = 1; check the weight mapping")


# ---------------------------------------------------------------- A': two-phase FD runs

def node_coordinates(n, dx):
    c = np.arange(n) * dx - 0.5 * (n - 1) * dx
    return c[:, None], c[None, :]


def two_phase_run(args, rng, shapes):
    """RDX / binder halves split by a straight interface, one hotspot on each side; coarse snapshots."""
    n, dx = args.n, args.dx
    X, Y = node_coordinates(n, dx)
    theta = rng.uniform(0, 2 * np.pi)
    normal = (math.cos(theta), math.sin(theta))
    offset = rng.uniform(-args.interface_offset, args.interface_offset)
    side = normal[0] * X + normal[1] * Y - offset  # > 0: binder
    rho_b = rng.uniform(*args.binder_rho)
    rho = np.where(side > 0, rho_b, 1.0)
    t_cold = rng.uniform(*args.t_cold)
    U = np.zeros((4, n, n))
    U[0], U[3] = 1.0, t_cold
    L = 0.5 * n * dx
    spots = []
    for sign, phase in ((-1, "RDX"), (1, "binder")):
        r = ti.log_uniform(rng, *args.radius)
        for _ in range(200):  # a gap, then a position at that distance from the interface
            gap = rng.uniform(*args.spot_gap)
            t_along = rng.uniform(-0.6 * L, 0.6 * L)
            dist = sign * (r + gap)
            c = np.array([normal[0] * (offset + dist) - normal[1] * t_along,
                          normal[1] * (offset + dist) + normal[0] * t_along])
            d = normal[0] * c[0] + normal[1] * c[1] - offset
            if np.all(np.abs(c) + r < L - 10) and all(math.hypot(*(c - s["c"])) > r + s["r"] + 10 for s in spots):
                break
        else:
            raise RuntimeError("could not place a hotspot; lower --spot-gap")
        burnt = rng.uniform() < args.burnt_fraction
        t_hot = rng.uniform(*args.t_hot)
        hot = (X - c[0]) ** 2 + (Y - c[1]) ** 2 <= r * r
        U[3][hot] = t_hot
        if burnt:
            U[0][hot], U[2][hot] = 0.0, 1.0
        spots.append({"phase": phase, "c": c, "r": r, "gap": float(sign * d - r), "t_hot": t_hot, "burnt": burnt})
    dev = args.gen_device
    Ut = torch.tensor(U, dtype=torch.float64, device=dev)
    rt = torch.tensor(rho, dtype=torch.float64, device=dev)
    dt_fine = min(args.dt_fine, fd.stable_dt(dx, dx, float(rho.min()), 1.0))
    rho_c = {s: ti.restrict_state(Ut, rt, *s)[1].float().cpu() for s in shapes}
    coarse = {s: [ti.restrict_state(Ut, rt, *s)[0].float().cpu()] for s in shapes}
    for k in range(1, ti.snaps(args.t_end, args.dt_snap) + 1):
        Ut = fd.advance(Ut, args.dt_snap, dt_fine, dx, dx, rt, 0.0)
        if not torch.isfinite(Ut).all():
            raise RuntimeError(f"two-phase FD run became non-finite at t = {k * args.dt_snap} ns")
        for s in shapes:
            coarse[s].append(ti.restrict_state(Ut, rt, *s)[0].float().cpu())
    # fields evaluate() and fd_batch() read (the RDX spot stands in for the run's hotspot)
    return {"coarse": {s: torch.stack(v) for s, v in coarse.items()}, "rho": rho_c, "rho_kind": "two-phase",
            "rho_range": (float(rho.min()), float(rho.max())), "radius": spots[0]["r"], "t_hot": spots[0]["t_hot"],
            "t_cold": t_cold, "t_cold_range": (t_cold, t_cold), "micro": None, "burnt": spots[0]["burnt"],
            "burnt_level": 1.0, "planar": False, "two_phase": {"theta": theta, "offset": offset, "rho_binder": rho_b,
                                                                "spots": [{**s, "c": s["c"].tolist()} for s in spots]}}


def load_or_generate_new(args, shapes):
    if args.data.exists():
        data = torch.load(args.data, weights_only=False)
        missing = [s for s in shapes if s not in data["train"][0]["coarse"]]
        if missing or abs(data["dx"] - args.dx) > 1e-12 or abs(data["dt_snap"] - args.dt_snap) > 1e-12:
            raise SystemExit(f"{args.data} does not match v2's grid or box shapes; use a new --data file")
        print(f"loaded {len(data['train'])} + {len(data['test'])} two-phase runs from {args.data}", flush=True)
        return data
    rng = np.random.default_rng(args.seed)
    runs = []
    total = args.runs + args.holdout
    for k in range(total):
        start = time.time()
        r = two_phase_run(args, rng, shapes)
        runs.append(r)
        tp = r["two_phase"]
        spots = "; ".join(f"{s['phase']} r {s['r']:.0f} nm, gap {s['gap']:.0f} nm, {s['t_hot']:.0f} K"
                          f"{' burnt' if s['burnt'] else ''}" for s in tp["spots"])
        print(f"two-phase run {k + 1}/{total}: binder rho {tp['rho_binder']:.2f}, T_cold {r['t_cold']:.0f} K, "
              f"interface {math.degrees(tp['theta']):.0f} deg; {spots}; {time.time() - start:.0f} s", flush=True)
    data = {"train": runs[:args.runs], "test": runs[args.runs:], "dt_snap": args.dt_snap, "dx": args.dx, "k_exp": 0.0}
    args.data.parent.mkdir(parents=True, exist_ok=True)
    torch.save(data, args.data)
    return data


# ---------------------------------------------------------------- B: synthetic fronts

def make_profiles(args):
    """v2's 1D fronts (T_cold across --t-cold) at each of --profile-rhos."""
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    jobs = [(float(t), float(r), argparse.Namespace(**vars(args)))
            for t in np.linspace(*args.t_cold, args.profiles) for r in args.profile_rhos]
    workers = min(len(jobs), args.profile_workers or len(jobs), os.cpu_count() or 1)
    print(f"{len(jobs)} 1D fronts at {args.profile_dx:g} nm on {workers} processes", flush=True)
    out = []
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        for p, sec in ex.map(ti._front_job, jobs):
            out.append(p)
            print(f"1D front on {p['t_cold']:.0f} K, rho {p['rho']:.3f}: {p['speed']:.1f} m/s, "
                  f"burnt T {p['T_burnt']:.0f} K ({sec:.0f} s)", flush=True)
    return out


def arrival_times(geom, X, Y, s, nrm, p0, Q, chunk=8192):
    """First-arrival time (ns; negative behind the initial front) at the points (X, Y), with speed s[0]
    on the RDX side (n . x < p0) and s[1] on the binder side of the straight interface n . x = p0.
    geom: sources ('disc', center, r0, phase), each disc inside one phase, or ('line', normal, c).
    Paths: direct in a point's own phase, or to the interface (samples Q), along it at the faster
    speed, and off it in the point's phase; exact for a straight interface (refraction, head wave)."""
    dev = X.device
    s = (float(s[0]), float(s[1]))
    s0 = torch.tensor(s[0], device=dev, dtype=X.dtype)
    s1 = torch.tensor(s[1], device=dev, dtype=X.dtype)
    P = torch.stack([X.reshape(-1), Y.reshape(-1)], 1)
    side = lambda x, y: nrm[0] * x + nrm[1] * y - p0 > 0  # noqa: E731
    b = side(P[:, 0], P[:, 1])
    sp = torch.where(b, s1, s0)
    inf = torch.tensor(float("inf"), device=dev, dtype=X.dtype)
    tau = torch.full((len(P),), float("inf"), device=dev, dtype=X.dtype)
    tq = torch.full((len(Q),), float("inf"), device=dev, dtype=X.dtype)
    for src in geom:
        if src[0] == "disc":
            _, c, r0, phase = src
            dist = torch.sqrt((P[:, 0] - c[0]) ** 2 + (P[:, 1] - c[1]) ** 2) - r0
            tau = torch.minimum(tau, torch.where(b == bool(phase), dist / sp, inf))
            tq = torch.minimum(tq, (torch.sqrt((Q[:, 0] - c[0]) ** 2 + (Q[:, 1] - c[1]) ** 2) - r0) / s[phase])
        else:
            _, ln, c0 = src
            d = ln[0] * P[:, 0] + ln[1] * P[:, 1] - c0
            foot_b = side(P[:, 0] - d * ln[0], P[:, 1] - d * ln[1])
            tau = torch.minimum(tau, torch.where((foot_b == b) | (d < 0), d / sp, inf))
            dq = ln[0] * Q[:, 0] + ln[1] * Q[:, 1] - c0
            fq = side(Q[:, 0] - dq * ln[0], Q[:, 1] - dq * ln[1])
            tq = torch.minimum(tq, dq / torch.where(fq, s1, s0))
    tq = tq.clamp(min=0)  # burnt interface points start the paths at t = 0
    tq = (tq[None, :] + torch.cdist(Q, Q) / max(s)).min(1).values  # along the interface at the faster speed
    via = []
    for Pc, sc in zip(P.split(chunk), sp.split(chunk)):
        via.append((tq[None, :] + torch.cdist(Pc, Q) / sc[:, None]).min(1).values)
    return torch.minimum(tau, torch.cat(via)).view(X.shape)


def interface_batch(args, rng, profiles, K, device):
    """Synthetic windows with an RDX / binder interface: initial state, rho and K (dt, target) steps."""
    temps = sorted({p.t_cold for p in profiles})
    t_cold = temps[rng.integers(len(temps))]
    binders = [p for p in profiles if p.t_cold == t_cold and p.rho < 0.999]
    pb = binders[rng.integers(len(binders))]
    pa = next(p for p in profiles if p.t_cold == t_cold and abs(p.rho - 1.0) < 1e-6)
    hx = ti.log_uniform(rng, *args.synth_h)
    hy = float(np.clip(hx * ti.log_uniform(rng, 1 / args.max_aspect, args.max_aspect), *args.synth_h))
    m, B, sub = args.depth, args.batch, args.synth_sub
    N = args.synth_cells + 2 * m
    Dx, Dy = N * hx, N * hy
    xs = (torch.arange(N * sub, device=device, dtype=torch.float32) + 0.5) * (hx / sub)
    ys = (torch.arange(N * sub, device=device, dtype=torch.float32) + 0.5) * (hy / sub)
    X, Y = torch.meshgrid(xs, ys, indexing="ij")
    a = 0.5 * max(hx, hy) / sub
    lo, hi = ti.synth_dt_bounds(args, min(hx, hy))
    dts = ti.log_uniform(rng, lo, hi, (K, B))
    times = np.concatenate([np.zeros((1, B)), np.cumsum(dts, axis=0)])
    frames = [[] for _ in range(K + 1)]
    rhos = []
    for bi in range(B):
        th = rng.uniform(0, 2 * np.pi)
        nrm = (math.cos(th), math.sin(th))
        p0 = nrm[0] * Dx / 2 + nrm[1] * Dy / 2 + rng.uniform(-0.25, 0.25) * min(Dx, Dy)
        inside_b = nrm[0] * X + nrm[1] * Y - p0 > 0
        # interface samples: the line across the window, extended past it
        tvec = (-nrm[1], nrm[0])
        span = 1.5 * math.hypot(Dx, Dy)
        t = torch.linspace(-span / 2, span / 2, args.interface_samples, device=device)
        center_on = torch.tensor([nrm[0] * p0, nrm[1] * p0], device=device, dtype=torch.float32)
        Q = center_on[None] + t[:, None] * torch.tensor(tvec, device=device, dtype=torch.float32)[None]
        geom = []
        kind = rng.choice(["discs", "line", "discs+line"])
        if "discs" in kind:
            for _ in range(rng.integers(1, 4)):
                r0 = rng.uniform(0.5 * min(hx, hy), 0.3 * min(Dx, Dy))
                if rng.uniform() < 0.7:  # near the interface: the front reaches it within a few steps
                    sgn = rng.choice([-1.0, 1.0])
                    along = rng.uniform(0.2, 0.8)
                    on = np.array([nrm[0] * p0, nrm[1] * p0]) + (along - 0.5) * min(Dx, Dy) * np.array(tvec)
                    c = on + sgn * (r0 + rng.uniform(0, 4) * min(hx, hy)) * np.array(nrm)
                    geom.append(("disc", c, r0, int(sgn > 0)))
                    continue
                for _ in range(1000):
                    c = rng.uniform([0, 0], [Dx, Dy])
                    dist = nrm[0] * c[0] + nrm[1] * c[1] - p0
                    if abs(dist) > r0:  # each disc inside one phase
                        geom.append(("disc", c, r0, int(dist > 0)))
                        break
        if "line" in kind or not geom:
            ph = rng.uniform(0, 2 * np.pi)
            ln = (math.cos(ph), math.sin(ph))
            geom.append(("line", ln, ln[0] * Dx / 2 + ln[1] * Dy / 2 + rng.uniform(-0.3, 0.3) * min(Dx, Dy)))
        tau = arrival_times(geom, X, Y, (pa.speed, pb.speed), nrm, p0, Q).reshape(-1)
        bmask = inside_b.reshape(-1)
        rho_f = torch.where(inside_b, torch.tensor(float(pb.rho), device=device), torch.tensor(float(pa.rho), device=device))
        for k in range(K + 1):
            tk = float(times[k, bi])
            u_a = pa.speed * (tau - tk)
            u_b = pb.speed * (tau - tk)
            fine = torch.where(bmask[None], pb(u_b, a), pa(u_a, a)).view(1, 4, N * sub, N * sub)
            r = rho_f.view(1, 1, N * sub, N * sub)
            frames[k].append((F.avg_pool2d(fine * r, sub) / F.avg_pool2d(r, sub))[0])
        rhos.append(F.avg_pool2d(rho_f.view(1, 1, N * sub, N * sub), sub)[0])
    frames = [torch.stack(f) for f in frames]
    steps = [(torch.tensor(dts[k], dtype=torch.float32, device=device), frames[k + 1],
              torch.ones(B, device=device)) for k in range(K)]
    return {"U0": frames[0], "rho": torch.stack(rhos), "hx": float(hx), "hy": float(hy), "steps": steps,
            "dt_lo": lo, "dt_hi": hi, "crop": m}


# ---------------------------------------------------------------- training

def train(args, model, v2_runs, new_runs, shapes, profiles):
    device = torch.device(args.device)
    m_min = ti.snaps(args.dt_range[0], args.dt_snap)
    usable = [s for s in shapes if ti.max_multiple(args, s) >= m_min]
    opt = torch.optim.Adam(model.parameters(), lr=args.lr)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, args.epochs)
    rng = np.random.default_rng(args.seed + 1)
    synth = [ti.Profile(p, device) for p in profiles]
    loss_csv = args.out.with_name(args.out.stem + "_loss.csv")
    history = []

    def write_history():
        with open(loss_csv, "w") as f:
            f.write("epoch,source,rollout,hx_nm,hy_nm,rho_min,rho_max,lr,rollout_loss,consistency_loss,loss\n")
            for row in history:
                f.write(",".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in row) + "\n")

    for epoch in range(1, args.epochs + 1):
        K = min(args.rollout, 1 + (args.rollout - 1) * 2 * (epoch - 1) // max(1, args.epochs))
        if rng.uniform() < args.synth_fraction:
            if rng.uniform() < args.interface_fraction:
                source, batch = "interface", interface_batch(args, rng, synth, K, device)
            else:
                source, batch = "synthetic", ti.synth_batch(args, rng, synth, K, device)
        elif rng.uniform() < args.new_fraction:
            source, batch = "FD two-phase", ti.fd_batch(args, rng, new_runs, usable, K, device)
        else:
            source, batch = "FD v2", ti.fd_batch(args, rng, v2_runs, usable, K, device)
        hx, hy, crop, rho = batch["hx"], batch["hy"], batch["crop"], batch["rho"]
        U0 = batch["U0"]
        U, loss = U0, 0.0
        for dts, target, active in batch["steps"]:
            U = model(U, dts, hx, hy, rho)
            loss = loss + ti.field_loss(U, target, active, crop)
        loss = loss / K
        rollout_loss, consistency_loss = loss.item(), float("nan")
        lo, hi = batch["dt_lo"], batch["dt_hi"]
        if args.consistency > 0 and 2 * lo <= hi:
            B = len(U0)
            d1 = ti.log_uniform(rng, lo, hi / 2, B)
            d2 = np.array([ti.log_uniform(rng, lo, hi - x) for x in d1])
            d1, d2 = (torch.tensor(x, dtype=torch.float32, device=device) for x in (d1, d2))
            consistency = ti.field_loss(model(model(U0, d1, hx, hy, rho), d2, hx, hy, rho),
                                        model(U0, d1 + d2, hx, hy, rho), crop=crop)
            consistency_loss = consistency.item()
            loss = loss + args.consistency * consistency
        history.append((epoch, source, K, float(hx), float(hy), rho.min().item(), rho.max().item(),
                        float(opt.param_groups[0]["lr"]), rollout_loss, consistency_loss, loss.item()))
        opt.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        sched.step()
        if epoch % max(1, args.epochs // 20) == 0 or epoch == 1:
            print(f"epoch {epoch:5d}  rollout {K:2d}  {source:13s} h {hx:7.1f} x {hy:7.1f} nm  "
                  f"rho {rho.min().item():.2f}-{rho.max().item():.2f}  loss {loss.item():.3e}", flush=True)
            write_history()
    write_history()
    print(f"loss history: {loss_csv}")
    return model


def main():
    cli = parse_args()
    args, v2 = settings(cli)
    torch.manual_seed(args.seed)
    device = torch.device(args.device)
    shapes = ti.box_shapes(args.factors, args.max_aspect, args.n)
    print(f"v5 from {args.init}: v2's grid {args.n}^2 at {args.dx:g} nm, box shapes {shapes}; binder rho "
          f"{args.binder_rho[0]:.2f}-{args.binder_rho[1]:.2f}; 1D fronts at rho {[round(r, 3) for r in args.profile_rhos]}",
          flush=True)
    model = build_model(args, v2, device)
    check_warm_start(model, v2["model"], args, device)
    print(f"model: version {ARCH_VERSION} Stepper, {args.depth} x {args.width}, "
          f"{sum(p.numel() for p in model.parameters()):,} parameters", flush=True)

    new = load_or_generate_new(args, shapes)
    print(f"loading v2's runs from {args.v2_data} ...", flush=True)
    old = torch.load(args.v2_data, weights_only=False)
    if abs(old["dx"] - args.dx) > 1e-12 or abs(old["dt_snap"] - args.dt_snap) > 1e-12:
        raise SystemExit(f"{args.v2_data} is not v2's data (dx {old['dx']}, dt_snap {old['dt_snap']})")
    print(f"{len(old['train'])} + {len(old['test'])} v2 runs (rho = 1)", flush=True)
    profiles = make_profiles(args) if args.synth_fraction > 0 else []

    model = train(args, model, old["train"], new["train"], shapes, profiles)
    trained = [s for s in shapes if ti.max_multiple(args, s) >= ti.snaps(args.dt_range[0], args.dt_snap)]
    h_range = [min(min(s) for s in trained) * args.dx, max(args.synth_h[1], max(max(s) for s in trained) * args.dx)]
    saved = {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()}
    torch.save({"model": model.state_dict(),
                "args": {**saved, "model_kind": ti.MODEL_KIND, "model_version": ARCH_VERSION, "release": RELEASE,
                         "h_range": h_range, "dt_max": max(args.dt_range[1], args.synth_dt_max),
                         "front_speeds": {(p["t_cold"], p["rho"]): p["speed"] for p in profiles}}}, args.out)
    print(f"saved {args.out}")
    if not args.skip_eval:
        print("\nheld-out two-phase runs:")
        ti.evaluate(args, new, shapes, model)
        print("\nheld-out v2 runs (rho = 1):")
        ti.evaluate(args, {"test": old["test"], "train": old["train"][:1]}, shapes, model)
        if profiles:
            ti.evaluate_large(args, profiles, model)


if __name__ == "__main__":
    main()
