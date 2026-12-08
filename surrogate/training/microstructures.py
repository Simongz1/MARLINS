"""Microstructures from the matiatom generator (../matiatom/SimonsMatiatom/SimonGenerate.py) for
train_increment.py: generate a set of them, read their CSVs, and cut training windows.

What the generator writes (SimonGenerate.saveSystem, MATIATOM.field_saveAtNodes), one folder per
microstructure:
  density.csv      kg/m^3     (tables densities_new.csv / density_pore.csv)
  temperature.csv  K          (shock temperature: tables shock_new.csv / shock_pore.csv)
  fraction.csv     -          (tables fractions_new.csv / fraction_pore.csv; not used for training)
  *.png            pictures of density_i, density, fraction, temperature
CSV convention (field_saveAtNodes):
  - values at the cell CORNERS (nodes): (nx + 1) x (ny + 1) for nx x ny cells; each node value is
    the mean of the cells touching it (4 inside, 2 on an edge, 1 at a corner, non-periodic).
  - row 1 (header) = "" then the x coordinate of every node; column 1 = the y coordinate of the
    row's nodes. The value of node (i, j) (i along x, j along y) is in row j + 2, column i + 2, so
    the grid in the file is the TRANSPOSE of field[i, j]: read it and take .T.
  - coordinates in the generator's length unit (cellSize, default 1), starting at P1 = (0, 0).
    This module takes that unit as nm (--cell-nm to change it).
Table values are chosen per cell by an integer ID in density_i (RDX grains 1, binder 1-80, pores
103, background 99) and the particle speed up (km/s, row = first tabulated up above the requested
one; densities_new.csv covers 1.5-4.9 km/s).

The generator needs scipy and meshio (it imports them at module level). The training environment
only needs numpy to read the CSVs, so generation can run with another interpreter:

  python microstructures.py --out ../microstructures --count 40 --size 512 --workers 16

writes ms_000, ms_001, ... (skipping folders that already have density.csv) with a params.json
each. SimonGenerate.particle_system seeds its Voronoi grains with a fixed seed (123) and its other
random draws from os.urandom, so this module builds the same structures itself with a seed per
structure. The values are assigned by save_system below instead of SimonGenerate.saveSystem, which
looks the pore tables (columns 1-3) up by density_i: pores (103) missed them, while RDX grains (ID 1)
and binder cells that drew ID 2 or 3 were overwritten with pore-table values (1900 kg/m^3, fraction 1).
save_system assigns, per material (each cell belongs to the material saveSystem gives it: grains,
then binder, then pores take precedence in that order):
  binder (nano-PBX)  density, fraction, temperature from densities_new / fractions_new / shock_new
                     at its random ID 1-80 (as saveSystem)
  RDX grains         bulk density --grain-density (1820 kg/m^3), fraction 1, temperature from
                     shock_pore.csv column 1
  pores              density --pore-density (default 0.95 x 1820), fraction 1, temperature from
                     shock_pore.csv column 3
  background (99)    densities_new / fractions_new as saveSystem leaves it, shock_new clamped
The densities and the table columns used are written to params.json.
"""
import argparse
import contextlib
import io
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")  # the generator saves PNGs; never open a (forwarded X11) display
MATIATOM_DIR = Path(__file__).resolve().parents[1] / "matiatom" / "SimonsMatiatom"
FIELDS = ("density", "temperature", "fraction")
RHO_REF = 1820.0  # kg/m^3: fd_kinetics.RHO (1820e-9 in its units), the density the kinetics use


# ---------------------------------------------------------------- reading

def read_node_csv(path):
    """A field_saveAtNodes CSV -> (x (nx+1,), y (ny+1,), values (nx+1, ny+1)) with values[i, j]
    at (x[i], y[j])."""
    with open(path) as f:
        header = f.readline().rstrip("\r\n").split(",")
    x = np.array(header[1:], dtype=float)
    data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    y = data[:, 0]
    values = data[:, 1:].T  # file rows are y, columns x
    if values.shape != (len(x), len(y)):
        raise ValueError(f"{path}: {values.shape} values for {len(x)} x and {len(y)} y nodes")
    return x, y, values


def load(folder):
    """One generator output folder -> dict with x, y (nodes), density, temperature (and fraction
    if present) as (nx+1, ny+1) node arrays, name and params."""
    folder = Path(folder)
    out = {"name": folder.name}
    for name in FIELDS:
        path = folder / f"{name}.csv"
        if not path.exists():
            continue
        x, y, values = read_node_csv(path)
        if "x" in out and (len(x) != len(out["x"]) or len(y) != len(out["y"])
                           or not np.allclose(x, out["x"]) or not np.allclose(y, out["y"])):
            raise ValueError(f"{path}: nodes differ from the other fields in {folder}")
        out["x"], out["y"], out[name] = x, y, values
    for name in ("density", "temperature"):
        if name not in out:
            raise FileNotFoundError(f"{folder} has no {name}.csv")
    for v in (out["x"], out["y"]):
        step = np.diff(v)
        if len(v) < 3 or not np.allclose(step, step[0], rtol=1e-4):
            raise ValueError(f"{folder}: node coordinates are not uniformly spaced")
    params = folder / "params.json"
    out["params"] = json.loads(params.read_text()) if params.exists() else {}
    return out


def find(root):
    """Folders under root (root itself included) that hold a density.csv, sorted by name."""
    root = Path(root)
    if (root / "density.csv").exists():
        return [root]
    return sorted(p.parent for p in root.glob("*/density.csv"))


def _periodic_bilinear(values, u, v):
    """values (N, M) periodic samples; u (n,), v (m,) fractional indices -> (n, m)."""
    N, M = values.shape
    i0 = np.floor(u).astype(int)
    j0 = np.floor(v).astype(int)
    a = (u - i0)[:, None]
    b = (v - j0)[None, :]
    i0, i1 = i0 % N, (i0 + 1) % N
    j0, j1 = j0 % M, (j0 + 1) % M
    return ((1 - a) * (1 - b) * values[np.ix_(i0, j0)] + a * (1 - b) * values[np.ix_(i1, j0)]
            + (1 - a) * b * values[np.ix_(i0, j1)] + a * b * values[np.ix_(i1, j1)])


def sample(ms, n, dx, rng, cell_nm=1.0, augment=True):
    """Fields on the FD nodes x = i dx, y = j dx (i, j < n) from a random window of the microstructure.

    The generator's structures wrap around (pores and Voronoi grains are periodic), so the node grid
    without its last row and column is treated as periodic: any window size works, and the offset is
    uniform over the whole structure. Bilinear interpolation; with augment, random flips and a
    transpose. Returns {"density": (n, n) kg/m^3, "temperature": (n, n) K, ...}."""
    hx = (ms["x"][1] - ms["x"][0]) * cell_nm
    hy = (ms["y"][1] - ms["y"][0]) * cell_nm
    shape = (len(ms["x"]) - 1, len(ms["y"]) - 1)
    u = (rng.uniform(0, shape[0] * hx) + np.arange(n) * dx) / hx
    v = (rng.uniform(0, shape[1] * hy) + np.arange(n) * dx) / hy
    flip_x, flip_y, swap = rng.integers(2, size=3).astype(bool) if augment else (False, False, False)
    out = {}
    for name in FIELDS:
        if name not in ms:
            continue
        f = _periodic_bilinear(ms[name][:shape[0], :shape[1]], u, v)
        if flip_x:
            f = f[::-1]
        if flip_y:
            f = f[:, ::-1]
        out[name] = np.ascontiguousarray(f.T if swap else f)
    return out


# ---------------------------------------------------------------- generation

def draw_params(rng, size, up_range, single_fraction):
    """Random generator settings for one structure (lengths in generator cells)."""
    if rng.uniform() < single_fraction:
        return {"kind": "single", "size": size, "up": float(rng.uniform(*up_range)),
                "radius": float(rng.uniform(3, min(20, size / 6))),
                "binder": bool(rng.uniform() < 0.7), "binder_id": int(rng.integers(1, 81))}
    return {"kind": "particle", "size": size, "up": float(rng.uniform(*up_range)),
            "voronoi_length": float(np.exp(rng.uniform(np.log(max(8.0, size / 12)), np.log(min(200.0, size / 3))))),
            "binder_fraction": float(rng.uniform(0.0, 0.8)),
            "pores": int(rng.integers(0, 41)), "pore_radius": float(rng.uniform(3, 15))}


def table_row(path, up):
    """Row of a Merlin table for particle speed up, chosen as field_readMerlinCSV does: the first row
    whose up value is greater than up, clamped to the first and last rows."""
    data = np.loadtxt(path, delimiter=",", ndmin=2)
    ups = data[:, 0]
    if up < ups.min():
        return data[int(np.argmin(ups))]
    above = ups > up
    return data[int(np.argmax(above))] if above.any() else data[int(np.argmax(ups))]


def save_system(SG, mat, output_dir, up=1.0, nanoID=None, grain_density=1820.0, pore_density=0.95 * 1820.0,
                grain_column=1, pore_column=3):
    """Assign density, fraction and temperature per material and save them (see the module docstring).
    Run with the working directory at MATIATOM_DIR (the tables are read from ./matiatom/csv)."""
    os.makedirs(output_dir, exist_ok=True)
    nx, ny = mat._shape
    mat.cellField("density_i")
    mat.field_randInt(cellFieldName="density_i", Range=[99, 99])
    masks = {}
    for name, mid in (("pore", 3), ("binder", 2), ("grain", 1)):  # saveSystem's order: later ones win
        masks[name] = np.zeros((nx, ny), dtype=bool)
        for sub in mat.subgrid(matID=mid):
            masks[name] |= sub
    masks["binder"] &= ~masks["grain"]
    masks["pore"] &= ~(masks["grain"] | masks["binder"])
    binder = [1, 80] if nanoID is None else [nanoID, nanoID]
    mat.field_randInt(cellFieldName="density_i", Range=binder, subgrid=masks["binder"])
    mat.field_set("density_i", 1, subgrid=masks["grain"])
    mat.field_set("density_i", 103, subgrid=masks["pore"])
    mat.field_add("density_i", 0.2)
    mat.field_plot(output_dir, pixelLength=1000, cellFieldName="density_i")
    csv_dir = "./matiatom/csv/"
    shock_pore = table_row(csv_dir + "shock_pore.csv", up)
    fixed = {"grain": {"density": grain_density, "fraction": 1.0, "temperature": float(shock_pore[grain_column])},
             "pore": {"density": pore_density, "fraction": 1.0, "temperature": float(shock_pore[pore_column])}}
    for field, initial, table, clamp in (("density", 1900, "densities_new.csv", False),
                                         ("fraction", 1.0, "fractions_new.csv", False),
                                         ("temperature", 300, "shock_new.csv", True)):
        mat.cellField(field, initialValue=initial)
        mat.field_readMerlinCSV(csvLocation=csv_dir + table, outputField=field, isClamp=clamp, up=up,
                                cellField="density_i")  # binder (and background) from the tables
        for name in ("grain", "pore"):
            mat.cellFields[field][masks[name]] = fixed[name][field]
        mat.field_saveAtNodes(output_dir, field)
        mat.field_plot(output_dir, pixelLength=1000, cellFieldName=field)
    return {"grain_density": grain_density, "pore_density": pore_density,
            "grain_temperature": fixed["grain"]["temperature"], "pore_temperature": fixed["pore"]["temperature"],
            "grain_column": grain_column, "pore_column": pore_column,
            "cells": {name: int(mask.sum()) for name, mask in masks.items()}}


def _make_one(job):
    folder, params, seed, densities = job
    folder = Path(folder).resolve()  # absolute: the generator runs with the working directory at MATIATOM_DIR
    if (folder / "density.csv").exists():
        return f"{folder.name}: exists, kept"
    start = time.time()
    sys.path.insert(0, str(MATIATOM_DIR))
    cwd = os.getcwd()
    log = io.StringIO()
    try:
        os.chdir(MATIATOM_DIR)  # saveSystem reads ./matiatom/csv/*.csv
        with contextlib.redirect_stdout(log):
            import SimonGenerate as SG
            size = params["size"]
            mat = SG.MERLINIATOM(cellSize=1.0, P1=[0, 0], P2=[size, size], PropertyNames=["Density"])
            mat._rng = np.random.default_rng(seed)  # MATIATOM seeds this from os.urandom
            for value in (0.0, 1.0, 2.0, 3.0):  # void, RDX, nano-PBX binder, porous RDX
                mat.material(PropValues=[value])
            mat.cellField("density_i")
            mat.cellField("pore_i")
            if params["kind"] == "single":
                mat.circle(3, mat.randLoc(), params["radius"])
                mat.fill(matID=2 if params["binder"] else 1)
                binder_id = params["binder_id"]
            else:
                placed = 0
                while placed < params["pores"]:
                    if mat.circle(3, mat.randLoc(), params["pore_radius"]):
                        placed += 1
                width = SG.predictBW(params["voronoi_length"], params["binder_fraction"])
                params["binder_width"] = width
                mat.voronoiTessellation(matID_grain=1, grain_to_grain=params["voronoi_length"], matID_binder=2,
                                        binder_width=width, seed=seed)
                mat.fill(matID=1, addFraction=1.0)
                binder_id = None
            folder.mkdir(parents=True, exist_ok=True)
            params["assigned"] = save_system(SG, mat, str(folder) + "/", up=params["up"], nanoID=binder_id,
                                             **densities)
    finally:
        os.chdir(cwd)
    (folder / "params.json").write_text(json.dumps({**params, "seed": seed}, indent=1))
    (folder / "generator.log").write_text(log.getvalue())
    return f"{folder.name}: {params['kind']}, up {params['up']:.2f} km/s, {time.time() - start:.0f} s"


def generate(out, count, size, seed=0, up_range=(1.5, 3.0), single_fraction=0.1, workers=1,
             grain_density=1820.0, pore_density=0.95 * 1820.0):
    """Make ms_000 ... ms_{count-1} under out (folders that already have density.csv are kept)."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    jobs = []
    for k in range(count):
        params = draw_params(rng, size, up_range, single_fraction)
        jobs.append((str(out / f"ms_{k:03d}"), params, int(rng.integers(2 ** 31)),
                     {"grain_density": grain_density, "pore_density": pore_density}))
    with Pool(max(1, workers)) as pool:
        for line in pool.imap_unordered(_make_one, jobs):
            print(line, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, required=True, help="folder for ms_000, ms_001, ...")
    p.add_argument("--count", type=int, default=40)
    p.add_argument("--size", type=int, default=512, help="cells per side (generator cells of --cell-nm)")
    p.add_argument("--up", type=float, nargs=2, default=[1.5, 3.0],
                   help="particle speed range, km/s (sets the table temperatures and densities)")
    p.add_argument("--single-fraction", type=float, default=0.1,
                   help="fraction of single-pore structures (the rest are Voronoi grains + binder + pores)")
    p.add_argument("--grain-density", type=float, default=1820.0, help="RDX grain (bulk) density, kg/m^3")
    p.add_argument("--pore-density", type=float, default=0.95 * 1820.0, help="pore density, kg/m^3")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    args = p.parse_args()
    generate(args.out, args.count, args.size, args.seed, args.up, args.single_fraction, args.workers,
             args.grain_density, args.pore_density)
    for folder in find(args.out):
        ms = load(folder)
        print(f"{folder.name}: density {ms['density'].min():.0f}-{ms['density'].max():.0f} kg/m^3 "
              f"(rho/RHO {ms['density'].min() / RHO_REF:.2f}-{ms['density'].max() / RHO_REF:.2f}), "
              f"T {ms['temperature'].min():.0f}-{ms['temperature'].max():.0f} K")


if __name__ == "__main__":
    main()
