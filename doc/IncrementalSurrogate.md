# Incremental kinetics surrogate in MOOSE (nok_incremental)

The incremental surrogate (`1D_reactive_model/ml/train_increment.py`) replaces **conduction and
reaction** of `temperature`, `Y1`, `Y2`, `Y3`. Everything mechanical stays in the FE model
(stress, inertia, MISTERnet shock heating, plastic and elastic heating).

## Pieces

| File | What it is |
| --- | --- |
| `ml/include/userobjects/IncrementalSurrogateUO.h`, `ml/src/userobjects/IncrementalSurrogateUO.C` | ElementUserObject. At `TIMESTEP_BEGIN` it gathers the start-of-step element values of T, Y1, Y2, Y3 onto the nx x ny grid (by element centroid on the reference mesh, MPI sum), runs the TorchScript model once on rank 0 for the step `dt`, broadcasts, and stores per element the rates `(U_new - U_old) / dt`. |
| `ml/include/material/IncrementalSurrogateMaterial.h`, `ml/src/material/IncrementalSurrogateMaterial.C` | Exposes the rates as AD material properties `inc_T_dot`, `inc_Y1_dot`, `inc_Y2_dot`, `inc_Y3_dot` (prefix set by `prefix`). |
| `increment_surrogate_ts.pt` | The checkpoint exported to TorchScript with **torch 2.1.0** (same version as MOOSE's libtorch). |
| `1D_reactive_model/ml/export_torchscript.py` | Export script. It checks the exported module against `surrogate.py` before saving. |

`ml` here is `/depot/aamp/data/gonz1075/moose-torch/ml`.

## How the step works

Each equation keeps its `MassLumpedTimeDerivative`, and gets one `ADMatBodyForce` with the matching
`inc_*_dot`. With the FE sources the update is

    U_new = U_old + dt * (surrogate rate from U_old + mechanical sources)

This is Lie splitting: the surrogate advances conduction and reaction over `dt` from the
start-of-step state, and the mechanics add their heat on top. The rates are explicit, so they don't
enter the Jacobian.

Model interface (from `export_torchscript.py`):
- input `(1, 7, nx, ny)` float64: channels Y1, Y2, Y3, T [K], dt [ns], hx [nm], hy [nm]
- output `(1, 4, nx, ny)`: Y1, Y2, Y3, T at t + dt

Sub-stepping (dt above the trained range or above the front Courant cap) is compiled into the
module. The domain boundary is zero flux.

## Changes in `nok_incremental.i` relative to `nok/nok_monomial.i`

Removed (commented with `#INC`), because they are reaction:
- `heat_react`, `Y1_surr`, `Y2_surr`, `Y3_surr` (MISTERnet reaction heat and species)
- `chem_from_prop`, `Y1_source`, `Y2_term1`, `Y2_term2`, `Y3_term1` (Arrhenius chemistry)

Conduction was already off.

Kept: `heat_shock` (MISTERnet shock heating), `PlasticHeat`, `ElasticHeat`, and all mechanics.

Added:
- `[UserObjects/incremental]` (`IncrementalSurrogateUO`)
- `[Materials/incremental_rates]`
- kernels `inc_T`, `inc_Y1`, `inc_Y2`, `inc_Y3`
- `chemY1_IC`: Y1 = 1. In `nok_monomial.i`, Y1 has no IC, so it starts at 0. `ADPBXStress` uses Y1
  as the unreacted fraction (`p = Y1 p_unreacted + (phi - Y1) p_reacted`, Y1 clamped to
  `fraction_csv`), so the reference run starts the material as fully reacted products. Check
  whether that was intended.

UserObject parameters:
- `nx`, `ny`: must equal the mesh's element counts. The object checks that every grid cell holds
  exactly one element; adaptivity is not supported.
- `length_scale = 1000`: nm per mesh unit (the mesh is in um).
- `time_scale = 1`: ns per time unit.
- `mask = fraction_csv`, `mask_threshold = 0.5`: cells below the threshold (binder-rich) get zero
  rates but still enter the network as neighbours. Remove `mask` to update every cell.
- `num_threads`: torch threads on rank 0. The other ranks wait for the broadcast.

## Run

The build and run must not pick up the system OpenMPI module headers:

```bash
module purge; unset CPATH; conda activate moose
mpiexec -n 64 /depot/aamp/data/gonz1075/moose-torch/ml/ml-opt -i nok_incremental.i
```

If `CPATH` keeps `/apps/spack/.../openmpi/.../include`, PETSc stops with "PETSc was configured with
MPICH but now appears to be compiling using a non-MPICH mpi.h".

## Verification (Nov 27, a294)

- `smoke.e` (20 steps, uniform 300 K): the per-element `inc_T_dot` equals `surrogate.py` on the same
  80 x 300 field exactly, including which edge gets which sign. This confirms the grid mapping and
  the x/y orientation.
- `hotspot_check.e` (`nok_incremental_hotspot.i`: 10 x 10 um block at 2500 K, 2 steps, output every
  step): the rates applied at step 2 match `surrogate.py` evaluated on the step-1 state. Largest
  differences: T 1e-16 K/ns, Y1 1.2e-5, Y2 5e-6, Y3 1.4e-6 per ns.
- `hotspot.e` (1 ns, shock included, runs without problems): the block burns to Y3 = 0.77 and
  T = 5450 K, which is consistent with the heat release of the FD kinetics (about 3270 K for full
  conversion from 2500 K). The burning sits at the block's corners and edges. The next section
  explains why.
- `run20ns.e` (20 ns of the shock problem, 64 ranks): 4000 steps, all converged, 8121 s in total.
  `FEProblem::computeUserObjects` (the surrogate plus the Voronoi UO) took 12.8 % of the run,
  0.13 s per call. The interior stays at the shock temperature (about 520 K; MISTERnet shock
  temperature 527 K), no cell exceeds 1000 K, and nothing ignites. The v1 edge drift accumulates:
  the coldest edge cell falls to -48 K and the hottest reaches 751 K by 20 ns. See
  `run20ns_summary.csv` and `run20ns_fields.png`.

## Seeded shock case (MISTnet seeds, incremental growth): `nok_incremental_seeded.i`

This is the coupling actually intended. It is `nok/nok_monomial.i` with:
- the Arrhenius chemistry off;
- MISTERnet unchanged (`heat_shock`, `heat_react`, `Y*_surr` seed the burnt hotspots from the
  precomputed surrogate rates);
- the incremental surrogate (`increment_surrogate_v2_ts.pt`, your v2 from Gilbreth) for conduction
  and growth.

Plasticity, EOS weighting and the Y1 initialization are untouched.

The switch: `indicator_aux` (a `MaterialRealAux` copy of `indicator_surrogate`, updated at
TIMESTEP_END) is passed to the UO as `window_indicator`. A cell whose MISTERnet window is open gets
no incremental update. When the window closes it is advanced by the growth model from the next
step on. Every cell, open window or not, enters the network as a neighbour, so a seed drives
growth into the cells around it as soon as they are outside a window.

Note: `inactive` is a reserved MOOSE parameter name, hence `window_indicator` / `window_threshold`.

Launch: `./run_seeded.sh` (40 ns, 64 ranks, 4.6 h on a294). Output: `seeded.e`, every 0.25 ns.
Compare with `python analyze_seeded.py seeded.e ../nok/nok_monomial_out.e`, which writes
`seeded_vs_reference.{csv,png}`.

Results (40 ns):
- Shock position, MISTERnet window cells and seed locations match the reference. Late in the run
  the shock is about 1 um ahead, a consequence of the extra burnt material in the EOS weighting.
- No cell inside an open window received an incremental rate at any output.
- Burnt mass (sum Y3, in cells), seeded vs reference: 16 vs 8.5 at 5 ns, 62 vs 23 at 10 ns,
  304 vs 44 at 20 ns, 862 vs 66 at 30 ns, 1778 vs 87 at 40 ns. Burnt cells (Y3 > 0.5): 1793 vs 87
  at 40 ns.
- New seeds right behind the shock and older hotspots further back grow in the same call. The
  oldest hotspots, near the impact face, are about 4-6 um across after about 35 ns, which is
  consistent with the trained front speed of 70-90 nm/ns. Peak T is about 3970 K vs 3384 K in the
  reference.
- 3 failed nonlinear solves (at 10.755 ns and 26.68 ns), all recovered by MOOSE's dt cut. The
  reference also cuts steps (from 21.4 ns on).

## Time-step floor (export_torchscript.py)

For v2, the smallest trained step depends on the cell size (`synth_dt_bounds`: dt >= max(dt_min,
0.01 h / S_REF), about 0.133 ns for 1 um cells). With MOOSE's 5 ps step, the unfloored module grew
a burnt seed at about 13 nm/ns. The export now runs steps below the floor as one floor-length step
scaled by dt / floor, which gives about 57 nm/ns and rising toward the trained 72 nm/ns. The
earlier export is kept as `increment_surrogate_v2_nofloor_ts.pt`, and its run as
`burnt5ns_nofloor.*`. `surrogate.py` still uses the global dt_min, so Python calls with tiny dt on
large cells have the same issue.

## Model caveats (not wrapper bugs)

- The UO passes the reference cell size (1 um). In compressed material the physical cell is
  smaller, so the growth per step is slightly underestimated there. The deformed size (from J)
  could be passed instead.

- v1 shuts reaction off in uniform hot cells once cells are large. Probe (`surrogate.py`,
  10 x 10 block at 2500 K, dt = 5 ps), -dY1/dt at the block centre: 2.05 /ns at h = 16 nm,
  0.54 at 64 nm, 0 at 250 nm and 1000 nm. For a uniform 2500 K field it is 2.03 /ns at 16 nm and 0
  at 1000 nm. With 1 um cells, v1 therefore only reacts where there are gradients, so its hotspot
  physics on this mesh is not meaningful. This is the extrapolation that the v2 large-cell
  training was designed to fix.

- `increment_surrogate.pt` (Nov 23) is **version 1**, trained for cells of 4-64 nm. The mesh has
  1 um = 1000 nm cells, so the network extrapolates.
- v1 has the unbounded additive learned heat flux. On a uniform 300 K field it gives about
  +-13 K/ns in the cells next to the x boundaries and +-4.7 K/ns next to the y boundaries, with 0 in
  the interior. The wrapper reproduces `surrogate.py` exactly here, so this is the model.
- The v2 model (monotone flux, synthetic large-cell training up to 4 um) has not been trained yet.
  Train it, export it with `export_torchscript.py` (with torch 2.1.0), and replace
  `increment_surrogate_ts.pt`. Nothing else changes.
- The network was trained on pure RDX. Y in mixed cells is the mixture fraction, so the heat of
  reaction scales with Y1 as in the Arrhenius model, but those inputs are off the training
  distribution.
