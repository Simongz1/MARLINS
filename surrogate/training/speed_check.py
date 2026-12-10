"""Planar front speed: network on coarse 1D strips vs the converged fine 1D FD, per material state.

At cells much larger than the front (~1 nm) the reaction front is a sharp interface and a coarse
solution is right when its front moves at the converged speed S(T0, rho, f) of the local material.
This checks that directly, at the cell sizes MOOSE uses (1 um and up), where 2D comparisons with
the fine FD are impossible.

For every state (T0 background temperature, rho relative density, f = reactive fraction = Y1 at t=0,
as MOOSE's fraction_csv):
  fine FD   steady planar front at --dx-fine into Y1 = f (train_increment.residual_1d, RK3),
            speed = d/dt of the burnt length sum(Y3 / f) dx
  NN        strip of --cells cells of h, the first --seed-cells burnt (Y3 = f at --t-seed, as a
            MOOSE seed element), stepped with dt (each h with every --dt in the trained range),
            speed fitted over the middle of the run
Writes <output>.csv (one row per state, h, dt) and <output>.png, and prints a summary table.

  python speed_check.py --model ../models/increment_surrogate_v3.pt --output speed_v3
"""
import argparse
import csv
import itertools
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def fine_front(job):
    """Steady planar front into (T0, rho, f) on the fine 1D grid; returns speed (nm/ns = m/s)."""
    t0, rho, f, dx, dt_max, k_exp, L = job
    import fd_kinetics as fd
    from train_increment import residual_1d
    start = time.time()
    x = np.arange(int(round(L / dx)) + 1) * dx
    U = np.zeros((4, len(x)))
    U[0] = f
    U[3] = np.where(x <= 30.0, 1800.0, t0)
    h = min(dt_max, fd.stable_dt(dx, dx, rho, max(rho, 1e-12) ** k_exp))
    h = 0.05 / math.ceil(0.05 / h)
    t, times, pos = 0.0, [], []
    while True:
        for _ in range(int(round(0.05 / h))):
            U1 = U + h * residual_1d(U, dx, rho, k_exp)
            U2 = 0.75 * U + 0.25 * U1 + 0.25 * h * residual_1d(U1, dx, rho, k_exp)
            U = U / 3.0 + 2.0 / 3.0 * U2 + 2.0 / 3.0 * h * residual_1d(U2, dx, rho, k_exp)
        t += 0.05
        times.append(t)
        pos.append(U[2].sum() / f * dx)
        if not np.isfinite(U).all():
            return t0, rho, f, float("nan"), float("nan"), time.time() - start
        if pos[-1] > 0.75 * L:
            break
        if t > 3 * L / 20.0:
            return t0, rho, f, 0.0, float(U[3].max()), time.time() - start  # no steady front
    times, pos = np.array(times), np.array(pos)
    use = (pos > 0.35 * L) & (pos < 0.7 * L)
    return t0, rho, f, float(np.polyfit(times[use], pos[use], 1)[0]), float(U[3, 0]), time.time() - start


IGNITION_CELLS = 2


def nn_front(model, t0, rho, f, h, dt, cells, seed_cells, t_seed):
    """Front speed of the network on a 1D strip of cells h with step dt (m/s), and the burnt T."""
    import torch
    T = torch.full((cells,), float(t0))
    Y = torch.zeros((3, cells))
    Y[0] = f
    T[:seed_cells] = t_seed
    Y[0, :seed_cells], Y[2, :seed_cells] = 0.0, f
    r = torch.full((cells,), float(rho)) if model.version >= 3 else None
    L = cells * h
    t, times, pos = 0.0, [0.0], [float(Y[2].sum()) / f * h]
    t_max = 4 * L / 20.0
    while pos[-1] < 0.8 * L and t < t_max:
        T, Y = model.predict(T, Y, dt, h=h, rho=r)
        t += dt
        times.append(t)
        pos.append(float(Y[2].sum()) / f * h)
    times, pos = np.array(times), np.array(pos)
    # ignition: first time the burnt length passes the seed + IGNITION_CELLS cells (nan: never)
    hit = np.nonzero(pos >= (seed_cells + IGNITION_CELLS) * h)[0]
    t_ign = float(times[hit[0]]) if len(hit) else float("nan")
    use = (pos > 0.3 * L) & (pos < 0.75 * L)
    if use.sum() < 3:
        return 0.0, float(T[0]), t_ign
    return float(np.polyfit(times[use], pos[use], 1)[0]), float(T[: seed_cells + 2].mean()), t_ign


_MODEL = None


def _init_worker(path):
    global _MODEL
    import torch
    torch.set_num_threads(1)  # tiny 1D strips: one thread per process is fastest
    from surrogate import KineticsSurrogate
    _MODEL = KineticsSurrogate(path, "cpu")


def _nn_job(job):
    key, (t0, r, f, h, dt, cells, seed_cells, t_seed) = job
    return key, nn_front(_MODEL, t0, r, f, h, dt, cells, seed_cells, t_seed)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--model", required=True)
    p.add_argument("--t0", type=float, nargs="+", default=[400.0, 550.0, 700.0, 850.0], help="background T, K")
    p.add_argument("--rho", type=float, nargs="+", default=[0.8, 0.9, 1.0], help="relative density")
    p.add_argument("--frac", type=float, nargs="+", default=[0.7, 0.75, 0.85, 1.0], help="reactive fraction Y1(0)")
    p.add_argument("--h", type=float, nargs="+", default=[100.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0], help="cells, nm")
    p.add_argument("--dt", type=float, nargs="+", default=[0.1, 0.5, 1.0, 2.0, 5.0],
                   help="NN steps, ns (each used where the trained range allows it for that h)")
    p.add_argument("--cells", type=int, default=60)
    p.add_argument("--seed-cells", type=int, default=2)
    p.add_argument("--t-seed", type=float, default=3800.0)
    p.add_argument("--dx-fine", type=float, default=0.25)
    p.add_argument("--dt-fine", type=float, default=4e-4)
    p.add_argument("--length", type=float, default=600.0, help="fine 1D domain, nm")
    p.add_argument("--workers", type=int, default=24)
    p.add_argument("--output", default="speed_check")
    args = p.parse_args()

    from surrogate import KineticsSurrogate
    model = KineticsSurrogate(args.model, "cpu")
    k_exp = model.cfg.get("k_exp", 0.0)
    states = list(itertools.product(args.t0, args.rho, args.frac))
    print(f"{args.model}: version {model.version}, trained h {model.h_range[0]:g}-{model.h_range[1]:g} nm, "
          f"dt {model.dt_min:g}-{model.dt_max:g} ns; {len(states)} states")

    start = time.time()
    jobs = [(t0, r, f, args.dx_fine, args.dt_fine, k_exp, args.length) for t0, r, f in states]
    with ProcessPoolExecutor(min(args.workers, len(jobs)), mp_context=mp.get_context("spawn")) as ex:
        fine = {(a, b, c): (s, tb) for a, b, c, s, tb, _ in ex.map(fine_front, jobs)}
    print(f"fine fronts ({args.dx_fine:g} nm): {time.time() - start:.0f} s")

    nn_jobs = []
    for (t0, r, f) in states:
        for h in args.h:
            dt_lo = max(model.dt_min, 0.01 * h / 75.0)
            dt_hi = min(model.dt_max, 2.0 * h / 75.0)
            for dt in args.dt:
                if dt_lo - 1e-12 <= dt <= dt_hi + 1e-12:
                    nn_jobs.append(((t0, r, f, h, dt), (t0, r, f, h, dt, args.cells, args.seed_cells, args.t_seed)))
    print(f"{len(nn_jobs)} network runs on {args.workers} processes", flush=True)
    start = time.time()
    nn = {}
    with ProcessPoolExecutor(args.workers, mp_context=mp.get_context("spawn"), initializer=_init_worker,
                             initargs=(args.model,)) as ex:
        for n, (key, res) in enumerate(ex.map(_nn_job, nn_jobs, chunksize=4), 1):
            nn[key] = res
            if n % max(1, len(nn_jobs) // 10) == 0 or n == len(nn_jobs):
                print(f"  {n}/{len(nn_jobs)} network runs, {time.time() - start:.0f} s", flush=True)
    rows = []
    for (t0, r, f, h, dt), (s, tb, t_ign) in nn.items():
        s_ref, tb_ref = fine[(t0, r, f)]
        if True:
            if True:
                rows.append(dict(T0=t0, rho=r, frac=f, h_nm=h, dt_ns=dt, fine_speed=s_ref, nn_speed=s,
                                 ratio=s / s_ref if s_ref > 0 else float("nan"), fine_T_burnt=tb_ref, nn_T_burnt=tb,
                                 t_ignition=t_ign,
                                 # delay beyond the converged front's time for those cells, in cell-crossing times h / S
                                 delay_cells=(t_ign - IGNITION_CELLS * h / s_ref) * s_ref / h if s_ref > 0 else float("nan")))
    with open(f"{args.output}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for row in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in row.items()})

    # summary: per state, fine speed and NN/fine ratio range over h and dt
    print(f"\n{'T0':>5} {'rho':>4} {'f':>5} {'fine m/s':>9}   NN / fine by h (min-max over dt)")
    print(" " * 27 + "".join(f"{h:>13g}" for h in args.h))
    for (t0, r, f) in states:
        line = f"{t0:5.0f} {r:4.2f} {f:5.2f} {fine[(t0, r, f)][0]:9.1f}   "
        for h in args.h:
            q = [x["ratio"] for x in rows if (x["T0"], x["rho"], x["frac"], x["h_nm"]) == (t0, r, f, h)]
            line += f"  {min(q):5.2f}-{max(q):4.2f}" if q else f"{'':>13}"
        print(line)
    q = np.array([x["ratio"] for x in rows if np.isfinite(x["ratio"])])
    big = np.array([x["ratio"] for x in rows if np.isfinite(x["ratio"]) and x["h_nm"] >= 1000])
    print(f"\nNN / fine over all {len(q)} runs: median {np.median(q):.3f}, 5-95% {np.percentile(q, 5):.3f}-"
          f"{np.percentile(q, 95):.3f}, worst {q.min():.3f} / {q.max():.3f}")
    if len(big):
        print(f"h >= 1 um ({len(big)} runs): median {np.median(big):.3f}, 5-95% {np.percentile(big, 5):.3f}-"
              f"{np.percentile(big, 95):.3f}, worst {big.min():.3f} / {big.max():.3f}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(13, 5))
        ax = axes[0]
        fs = np.array([x["fine_speed"] for x in rows])
        ns = np.array([x["nn_speed"] for x in rows])
        hh = np.array([x["h_nm"] for x in rows])
        sc = ax.scatter(fs, ns, c=np.log10(hh), cmap="viridis", s=12)
        lim = [0, 1.1 * max(fs.max(), ns.max())]
        ax.plot(lim, lim, "k-", lw=1)
        ax.plot(lim, [0.9 * v for v in lim], "k:", lw=0.8)
        ax.plot(lim, [1.1 * v for v in lim], "k:", lw=0.8)
        ax.set_xlim(lim); ax.set_ylim(lim)
        ax.set_xlabel("fine FD speed (m/s)"); ax.set_ylabel("NN speed (m/s)")
        fig.colorbar(sc, ax=ax, label="log10 h (nm)")
        ax.set_title("planar front speed per state (dotted: +-10%)")
        ax = axes[1]
        for f in args.frac:
            for h in args.h:
                q = [x["ratio"] for x in rows if x["frac"] == f and x["h_nm"] == h]
                if q:
                    ax.errorbar(h * (1 + 0.03 * args.frac.index(f)), np.median(q),
                                yerr=[[np.median(q) - min(q)], [max(q) - np.median(q)]], fmt="o",
                                color=f"C{args.frac.index(f)}", label=f"f = {f:g}" if h == args.h[0] else None, capsize=2)
        ax.axhline(1, color="k", lw=1)
        ax.set_xscale("log"); ax.set_xlabel("cell size h (nm)"); ax.set_ylabel("NN / fine speed (median, range)")
        ax.legend(); ax.grid(alpha=0.3)
        ax.set_title(os.path.basename(args.model))
        fig.tight_layout()
        fig.savefig(f"{args.output}.png", dpi=140)
    except ImportError:
        pass
    # ignition: delay beyond the converged front, in cell-crossing times; nan = never got through
    print(f"\nignition: time to burn {IGNITION_CELLS} cells past the seed, minus the converged front's "
          f"{IGNITION_CELLS} h / S, in cell-crossing times h / S")
    print(f"{'h':>6} {'runs':>5} {'never':>6} {'>2':>5} {'>10':>5}  median  p95    worst")
    for h in args.h:
        d = np.array([x["delay_cells"] for x in rows if x["h_nm"] == h])
        ok = d[np.isfinite(d)]
        print(f"{h:6g} {len(d):5d} {int((~np.isfinite(d)).sum()):6d} {int((ok > 2).sum()):5d} {int((ok > 10).sum()):5d}"
              + (f"  {np.median(ok):6.2f} {np.percentile(ok, 95):6.2f} {ok.max():7.1f}" if len(ok) else ""))
    bad = sorted([x for x in rows if not np.isfinite(x["delay_cells"]) or x["delay_cells"] > 10],
                 key=lambda x: (x["h_nm"], x["T0"], x["frac"], x["rho"], x["dt_ns"]))
    if bad:
        print(f"\nruns delayed by more than 10 crossing times or never through ({len(bad)}):")
        for x in bad:
            d = x["delay_cells"]
            print(f"  h {x['h_nm']:6g} dt {x['dt_ns']:4g}  T0 {x['T0']:4.0f} rho {x['rho']:.2f} f {x['frac']:.2f}: "
                  + ("never" if not np.isfinite(d) else f"{d:6.1f} crossing times ({x['t_ignition']:.0f} ns)"))
    print(f"saved {args.output}.csv, {args.output}.png")


if __name__ == "__main__":
    main()
