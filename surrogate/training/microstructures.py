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

def _value(rng, v):
    """A number from one value or a [min, max] range (uniform)."""
    v = list(np.atleast_1d(v).astype(float))
    return float(v[0]) if len(v) == 1 else float(rng.uniform(v[0], v[-1]))


def draw_params(rng, size, up_range, single_fraction, fixed=None):
    """Random generator settings for one structure (lengths in generator cells).

    fixed: optional overrides for particle structures, each one value or [min, max]:
      grain_size (Voronoi grain-to-grain length), binder_width (binder layer width; replaces the
      binder fraction), pores (count), pore_radius."""
    fixed = {k: v for k, v in (fixed or {}).items() if v is not None}
    if "particle_diameter" in fixed:  # polydisperse particles (--particle-diameter)
        d = list(np.atleast_1d(fixed["particle_diameter"]).astype(float))
        w = list(np.atleast_1d(fixed.get("binder_width", [0.1 * d[0]])).astype(float))
        return {"kind": "laguerre", "size": size, "up": float(rng.uniform(*up_range)),
                "diameter": [d[0], d[-1]], "binder_width_range": [w[0], w[-1]]}
    if rng.uniform() < single_fraction:
        return {"kind": "single", "size": size, "up": float(rng.uniform(*up_range)),
                "radius": float(rng.uniform(3, min(20, size / 6))),
                "binder": bool(rng.uniform() < 0.7), "binder_id": int(rng.integers(1, 81))}
    params = {"kind": "particle", "size": size, "up": float(rng.uniform(*up_range)),
              "voronoi_length": float(np.exp(rng.uniform(np.log(max(8.0, size / 12)), np.log(min(200.0, size / 3))))),
              "binder_fraction": float(rng.uniform(0.0, 0.8)),
              "pores": int(rng.integers(0, 41)), "pore_radius": float(rng.uniform(3, 15))}
    if "grain_size" in fixed:
        params["voronoi_length"] = _value(rng, fixed["grain_size"])
    if "binder_width" in fixed:
        params["binder_width"] = _value(rng, fixed["binder_width"])
        params.pop("binder_fraction")
    if "pores" in fixed:
        params["pores"] = int(round(_value(rng, fixed["pores"])))
    if "pore_radius" in fixed:
        params["pore_radius"] = _value(rng, fixed["pore_radius"])
    return params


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
    rand_int(mat, "density_i", 99, 99)
    masks = {}
    for name, mid in (("pore", 3), ("binder", 2), ("grain", 1)):  # saveSystem's order: later ones win
        masks[name] = material_mask(mat, mid)
    masks["binder"] &= ~masks["grain"]
    masks["pore"] &= ~(masks["grain"] | masks["binder"])
    binder = [1, 80] if nanoID is None else [nanoID, nanoID]
    rand_int(mat, "density_i", binder[0], binder[1], masks["binder"])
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


def laguerre_binder(size, d_range, w_range, rng, fill=1.0, tries=3000):
    """Binder mask (size x size cells) of a polydisperse particle structure, periodic.

    Particle diameters are drawn uniformly from d_range (generator cells) until their disks cover
    `fill` x the domain area, placed largest first as non-overlapping disks (random sequential
    addition, `tries` attempts each; ones that do not fit are skipped). The plane is split among
    them by a power (Laguerre) diagram with weights r^2, so each particle's cell follows its disk;
    a cell is binder when its distance to the power bisector between its two nearest particles is
    under half that interface's width, drawn uniformly from w_range per interface.
    Returns (binder mask, owner index per cell, disk centers, radii)."""
    L = float(size)
    target = fill * L * L
    radii = []
    while sum(np.pi * r * r for r in radii) < target:
        radii.append(0.5 * rng.uniform(*d_range))
    radii = np.sort(np.array(radii))[::-1]
    centers, kept = [], []
    for r in radii:
        for _ in range(tries):
            c = rng.uniform(0, L, 2)
            if centers:
                d = np.array(centers) - c
                d -= L * np.round(d / L)
                if np.any(np.hypot(d[:, 0], d[:, 1]) < np.array(kept) + r):
                    continue
            centers.append(c)
            kept.append(r)
            break
    C, R = np.array(centers), np.array(kept)
    n = len(C)
    width = rng.uniform(*w_range, size=(n, n))
    width = np.triu(width, 1) + np.triu(width, 1).T  # one width per interface
    shifts = np.array([[a, b] for a in (-L, 0.0, L) for b in (-L, 0.0, L)])
    TC = (C[None, :, :] + shifts[:, None, :]).reshape(-1, 2)  # periodic images
    TW = np.tile(R * R, len(shifts))
    owner_of = np.tile(np.arange(n), len(shifts))
    xs = np.arange(size) + 0.5
    binder = np.zeros((size, size), dtype=bool)
    owner = np.zeros((size, size), dtype=int)
    for i0 in range(0, size, 32):  # rows in chunks: cells x images
        X, Y = np.meshgrid(xs[i0:i0 + 32], xs, indexing="ij")
        P = np.stack([X.ravel(), Y.ravel()], 1)
        pw = ((P[:, None, :] - TC[None]) ** 2).sum(-1) - TW[None]
        order = np.argsort(pw, axis=1)
        a = order[:, 0]
        g1 = owner_of[a]
        # nearest image that belongs to another particle
        other = owner_of[order] != g1[:, None]
        b = order[np.arange(len(P)), other.argmax(1)]
        g2 = owner_of[b]
        dist = (pw[np.arange(len(P)), b] - pw[np.arange(len(P)), a]) / (2 * np.hypot(*(TC[b] - TC[a]).T))
        rows = slice(i0, i0 + X.shape[0])
        binder[rows] = (dist < 0.5 * width[g1, g2]).reshape(X.shape)
        owner[rows] = g1.reshape(X.shape)
    return binder, owner, C, R


# ---------------------------------------------------------------- fast matiatom steps
# matiatom loops over every cell in Python (voronoiTessellation, add/fill, material, subgrid,
# field_randInt). These do the same work on whole arrays and draw the same random numbers in the
# same order, so a given seed gives the same structure (--reference-loops runs matiatom's own).
REFERENCE_LOOPS = False


def _set_reference(flag):
    global REFERENCE_LOOPS
    REFERENCE_LOOPS = flag


def _floats(grid):
    """Float array of a matiatom material grid (each cell holds [v] or v)."""
    try:
        return grid.astype(float)  # all plain numbers (the fast path stores floats)
    except (TypeError, ValueError):
        pass
    return np.fromiter((c[0] if isinstance(c, (list, tuple, np.ndarray)) else c for c in grid.ravel()),
                       float, grid.size).reshape(grid.shape)


def _new_material(mat, value):
    """mat.material(PropValues=[value]) without its per-cell loop (cells hold floats, not [0])."""
    if REFERENCE_LOOPS:
        return mat.material(PropValues=[value])
    mat.cellMaterials.append(np.zeros(mat._shape).astype(object))
    mat.PropertyValues[0].append(value)


def _deposit(mat, mid, where, amount=1.0):
    """mat.add(i, j, mid, amount) for every cell in `where` (capped so each cell's total stays <= 1)."""
    F = [_floats(g) for g in mat.cellMaterials]
    total = 0
    for f in F:  # add() sums the materials in this order
        total = total + f
    add = np.minimum(amount, np.maximum(0.0, 1.0 - total))
    new = np.where(where, np.maximum(0.0, F[mid] + add), F[mid])
    grid = np.empty(new.shape, dtype=object)
    grid[...] = new
    mat.cellMaterials[mid] = grid


def voronoi(mat, matID_grain, grain_to_grain, matID_binder, binder_width, seed, numtries=int(1e4)):
    """mat.voronoiTessellation(...) on whole arrays (no subgrid)."""
    if REFERENCE_LOOPS:
        return mat.voronoiTessellation(matID_grain=matID_grain, grain_to_grain=grain_to_grain,
                                       matID_binder=matID_binder, binder_width=binder_width, seed=seed)
    from scipy.spatial import cKDTree
    L = mat._domain_size
    n_seeds = max(1, int(1.0 / grain_to_grain ** 2 * L[0] * L[1]))
    rng = np.random.default_rng(int(seed))
    seeds = []
    tree = None

    def exact_ok(c, S):  # matiatom's test: minimum-image distance to every seed >= grain_to_grain
        d = S[None, :, :] - c[:, None, :]
        d -= L * np.round(d / L)
        return np.sqrt((d * d).sum(-1)).min(1) >= grain_to_grain

    for _ in range(n_seeds):  # same draws as matiatom: two uniforms per try, stop at the first fit
        if not seeds:
            seeds.append(rng.random(2) * L)
            continue
        S = np.array(seeds)
        if len(S) > 64:  # periodic tree to screen the tries; tries near the threshold use exact_ok
            tree = cKDTree(np.mod(S, L), boxsize=L)
        left = numtries
        while left > 0:
            k = min(left, 4096)
            state = rng.bit_generator.state
            c = rng.random((k, 2)) * L
            if len(S) > 64:
                dist, _ = tree.query(np.mod(c, L), k=1)
                ok = dist >= grain_to_grain
                near = np.abs(dist - grain_to_grain) < 1e-6 * grain_to_grain
                if near.any():
                    ok[near] = exact_ok(c[near], S)
            else:
                ok = exact_ok(c, S)
            if ok.any():
                j = int(np.argmax(ok))
                rng.bit_generator.state = state
                rng.random(2 * (j + 1))  # consume exactly the tries matiatom makes
                seeds.append(c[j])
                break
            left -= k
    seeds = np.array(seeds)
    n = len(seeds)
    offsets = np.array([[a * L[0], b * L[1]] for a in (-1, 0, 1) for b in (-1, 0, 1)])
    tiled = np.vstack([seeds + o for o in offsets])
    P = mat.cellCenters[..., :2].reshape(-1, 2)
    if len(tiled) >= 2:
        _, idx = cKDTree(tiled).query(P, k=2)
        # distances as matiatom computes them (np.linalg.norm), so threshold cases match
        d1 = np.sqrt(((tiled[idx[:, 0]] - P) ** 2).sum(-1))
        d2 = np.sqrt(((tiled[idx[:, 1]] - P) ** 2).sum(-1))
        g1, g2 = idx[:, 0] % n, idx[:, 1] % n
        binder = ((g1 != g2) & (np.abs(d2 - d1) < binder_width)).reshape(mat._shape)
    else:
        binder = np.zeros(mat._shape, dtype=bool)
    _deposit(mat, matID_binder, binder)
    _deposit(mat, matID_grain, ~binder)


def fill(mat, matID):
    """mat.fill(matID, addFraction=1.0) on whole arrays."""
    if REFERENCE_LOOPS:
        return mat.fill(matID=matID, addFraction=1.0)
    _deposit(mat, matID, np.ones(mat._shape, dtype=bool))


def material_mask(mat, mid):
    """Union of mat.subgrid(matID=mid) (cells holding at least 1e-6 of the material)."""
    if REFERENCE_LOOPS:
        m = np.zeros(mat._shape, dtype=bool)
        for sub in mat.subgrid(matID=mid):
            m |= sub
        return m
    return _floats(mat.cellMaterials[mid]) >= 1e-6


def rand_int(mat, name, lo, hi, mask=None):
    """mat.field_randInt(name, [lo, hi], subgrid=mask) with one vectorized draw from mat._rng
    (numpy gives the same numbers as matiatom's one-at-a-time draws)."""
    if REFERENCE_LOOPS:
        return mat.field_randInt(cellFieldName=name, Range=[lo, hi], subgrid=mask)
    field = mat.cellFields[name]
    mask = np.ones(mat._shape, dtype=bool) if mask is None else mask
    field[mask] = mat._rng.integers(int(lo), int(hi) + 1, size=int(mask.sum())).astype(float)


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
                _new_material(mat, value)
            mat.cellField("density_i")
            mat.cellField("pore_i")
            if params["kind"] == "laguerre":
                binder, owner, C, R = laguerre_binder(size, params["diameter"], params["binder_width_range"],
                                                      np.random.default_rng(seed))
                _deposit(mat, 2, binder)
                fill(mat, 1)
                binder_id = None
                grain = ~binder
                eq = [2 * np.sqrt((grain & (owner == k)).sum() / np.pi) for k in range(len(C))]
                params.update(particles=len(C), disk_diameter=[float(2 * R.min()), float(2 * R.max())],
                              grain_eq_diameter={"min": float(np.min(eq)), "median": float(np.median(eq)),
                                                 "max": float(np.max(eq))},
                              binder_area_fraction=float(binder.mean()))
            elif params["kind"] == "single":
                mat.circle(3, mat.randLoc(), params["radius"])
                fill(mat, 2 if params["binder"] else 1)
                binder_id = params["binder_id"]
            else:
                placed = 0
                while placed < params["pores"]:
                    if mat.circle(3, mat.randLoc(), params["pore_radius"]):
                        placed += 1
                if "binder_width" in params:  # given directly (--binder-width)
                    width = params["binder_width"]
                else:
                    width = SG.predictBW(params["voronoi_length"], params["binder_fraction"])
                    params["binder_width"] = width
                voronoi(mat, 1, params["voronoi_length"], 2, width, seed)
                fill(mat, 1)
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
             grain_density=1820.0, pore_density=0.95 * 1820.0, fixed=None):
    """Make ms_000 ... ms_{count-1} under out (folders that already have density.csv are kept)."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    jobs = []
    for k in range(count):
        params = draw_params(rng, size, up_range, single_fraction, fixed)
        jobs.append((str(out / f"ms_{k:03d}"), params, int(rng.integers(2 ** 31)),
                     {"grain_density": grain_density, "pore_density": pore_density}))
    with Pool(max(1, workers), initializer=_set_reference, initargs=(REFERENCE_LOOPS,)) as pool:
        for line in pool.imap_unordered(_make_one, jobs):
            print(line, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, required=True, help="folder for ms_000, ms_001, ...")
    p.add_argument("--count", type=int, default=40)
    p.add_argument("--size", type=int, default=512, help="cells per side (generator cells of --cell-nm)")
    p.add_argument("--up", type=float, nargs="+", default=[1.5, 3.0],
                   help="particle speed, km/s: value or min max (sets the table temperatures and densities)")
    p.add_argument("--single-fraction", type=float, default=0.1,
                   help="fraction of single-pore structures (the rest are Voronoi grains + binder + pores)")
    p.add_argument("--grain-density", type=float, default=1820.0, help="RDX grain (bulk) density, kg/m^3")
    p.add_argument("--pore-density", type=float, default=0.95 * 1820.0, help="pore density, kg/m^3")
    g = p.add_argument_group("fixed particle-structure settings (value or min max; default: random)")
    g.add_argument("--grain-size", type=float, nargs="+", help="Voronoi grain-to-grain length, generator cells")
    g.add_argument("--binder-width", type=float, nargs="+",
                   help="binder layer width, generator cells (replaces the random binder fraction)")
    g.add_argument("--particle-diameter", type=float, nargs="+", metavar="D",
                   help="polydisperse particles: diameters drawn from min max (generator cells), packed and "
                        "split by a power diagram; --binder-width min max is then drawn per interface")
    g.add_argument("--pores", type=float, nargs="+", help="number of pores")
    g.add_argument("--pore-radius", type=float, nargs="+", help="pore radius, generator cells")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--reference-loops", action="store_true",
                   help="use matiatom's own per-cell routines (slow; to check the fast ones give the same structure)")
    p.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    args = p.parse_args()
    global REFERENCE_LOOPS
    REFERENCE_LOOPS = args.reference_loops
    up = (args.up[0], args.up[-1])
    fixed = {"grain_size": args.grain_size, "binder_width": args.binder_width, "pores": args.pores,
             "pore_radius": args.pore_radius, "particle_diameter": args.particle_diameter}
    generate(args.out, args.count, args.size, args.seed, up, args.single_fraction, args.workers,
             args.grain_density, args.pore_density, fixed)
    for folder in find(args.out):
        ms = load(folder)
        print(f"{folder.name}: density {ms['density'].min():.0f}-{ms['density'].max():.0f} kg/m^3 "
              f"(rho/RHO {ms['density'].min() / RHO_REF:.2f}-{ms['density'].max() / RHO_REF:.2f}), "
              f"T {ms['temperature'].min():.0f}-{ms['temperature'].max():.0f} K")


if __name__ == "__main__":
    main()
