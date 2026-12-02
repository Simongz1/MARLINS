# Incremental kinetics surrogate: build, train, export and run

This folder holds everything needed to rebuild the libtorch-enabled MOOSE app (`ml-opt`), retrain
the incremental surrogate, export it for MOOSE, and run the coupled shock simulations. It
reproduces the working build at `/depot/aamp/data/gonz1075/moose-torch` on Negishi.

How the surrogate couples to the FE model (the grid mapping, Lie splitting, parameters and
verification) is described in [`COUPLING.md`](COUPLING.md).

## The build at a glance

| Component | Version | Where it comes from |
| --- | --- | --- |
| MOOSE | commit `b6f1f598f8407410eee441c601bd0a7fb2639f61` (2026-08-24) | `github.com/idaholab/moose` |
| PETSc, libMesh, WASP, MPICH, GCC 14.4 | `moose-dev=2026.08.19=mpich` | INL conda channel (conda env `moose`) |
| libtorch | 2.1.0, CPU build (`2.1.0+cpu`) | `moose/scripts/setup_libtorch.sh` (PyTorch download) |
| App | MARLINS `mistv2consistent` + the surrogate objects in this commit | this repository |
| Training torch | 2.15.0+cu132, Python 3.12, numpy 2.5.5 | `env/train.yml` (Gilbreth GPU) |
| Export torch | 2.1.0, Python 3.11, numpy < 2 | `env/export.yml` |

Negishi provides no torch or libtorch module. libtorch is a private copy inside the MOOSE checkout,
and PETSc and libMesh come from conda, so none of the MOOSE submodules are built.

## What is in this folder

| Path | Contents |
| --- | --- |
| `env/moose.yml` | Conda env for building and running MOOSE |
| `env/train.yml`, `env/export.yml` | Python envs for training and for TorchScript export |
| `training/train_increment.py` | Data generation (fine FD + synthetic fronts) and training |
| `training/fd_kinetics.py` | Python port of the 2D FD kinetics solver (`kinetics2D.C`), used for data |
| `training/surrogate.py` | `KineticsSurrogate`: loads a checkpoint and steps fields from Python |
| `training/export_torchscript.py` | Checkpoint to TorchScript, checked against `surrogate.py` before saving |
| `models/` | Trained checkpoints and the TorchScript exports MOOSE loads (table below) |
| `inputs/` | Coupled MOOSE inputs, their CSV tables and a Negishi job script |

The training scripts are copies from `Simongz1/reactive-solver` (branch `surrogate`, folder `ml/`),
which is where they are developed.

The C++ side is in the app itself:
- `include/userobjects/IncrementalSurrogateUO.h`, `src/userobjects/IncrementalSurrogateUO.C`
- `include/material/IncrementalSurrogateMaterial.h`, `src/material/IncrementalSurrogateMaterial.C`

### Models

| File | What it is |
| --- | --- |
| `increment_surrogate.pt` | v1 checkpoint (cells of 4-64 nm only) |
| `increment_surrogate_v2.pt` | v2 checkpoint (monotone flux, synthetic large-cell fronts up to 4 um). The training arguments are stored inside it under `args`. |
| `increment_surrogate_v2_ts.pt` | **v2 TorchScript, the one the inputs use.** Has the cell-size dependent dt floor. |
| `increment_surrogate_v2_nofloor_ts.pt` | v2 exported with `--no-dt-floor` (kept for comparison) |
| `increment_surrogate_ts.pt` | v1 TorchScript |

`*.pt` is in the repository `.gitignore`, so these were added with `git add -f`. Do the same for
new models.

## 1. Install MOOSE with libtorch (Negishi)

The app's Makefile looks for MOOSE next to it, so use this layout:

```
<parent>/moose   MOOSE checkout
<parent>/ml      this repository (MARLINS), branch mistv2consistent
```

The working build uses `<parent> = /depot/aamp/data/gonz1075/moose-torch`. Depot is not purged; scratch is.

### 1.1 Conda environment

```bash
ml purge
```

```bash
ml conda
```

```bash
conda env create -f ml/surrogate/env/moose.yml
```

```bash
conda activate moose
```

Always `unset CPATH` before building or running. If `CPATH` still contains
`/apps/spack/.../openmpi/.../include`, PETSc stops with "PETSc was configured with MPICH but now
appears to be compiling using a non-MPICH mpi.h".

```bash
unset CPATH
```

### 1.2 MOOSE source

```bash
cd <parent>
```

```bash
git clone https://github.com/idaholab/moose.git
```

```bash
git -C moose checkout b6f1f598f8407410eee441c601bd0a7fb2639f61
```

Do not run `git submodule update` or the PETSc/libMesh update scripts: conda provides them. A
different MOOSE commit needs a `moose-dev` package from the same period.

### 1.3 libtorch

```bash
cd <parent>/moose
```

```bash
./scripts/setup_libtorch.sh --version=2.1.0 --cleanup
```

This downloads PyTorch's prebuilt CPU libtorch and unpacks it into
`moose/framework/contrib/libtorch` (about 1.5 GB). It is gitignored, so it isn't in any repository.
2.1.0 is the script's default at this MOOSE commit. `--libtorch-distribution=cu121` etc. gives a
CUDA build. The CPU build is enough because the surrogate runs once per step on rank 0.

Check it:

```bash
cat framework/contrib/libtorch/build-version
```

It should print `2.1.0+cpu`.

### 1.4 Configure MOOSE for libtorch

```bash
./configure --with-libtorch=<parent>/moose/framework/contrib/libtorch
```

This only writes `conf_vars.mk` (`ENABLE_LIBTORCH := true`, `LIBTORCH_DIR := ...`). It doesn't
download or build anything. Check with:

```bash
grep LIBTORCH conf_vars.mk
```

### 1.5 Build the app

```bash
cd <parent>
```

```bash
git clone -b mistv2consistent https://github.com/Simongz1/MARLINS.git ml
```

```bash
cd ml
```

```bash
make -j 16
```

`ALL_MODULES := yes` in the Makefile builds against every MOOSE module. The result is `ml/ml-opt` plus `ml/lib/libml-opt.so`.
On a login node keep `-j` modest, or build in an interactive job.

### 1.6 Check the build

From `ml/surrogate/inputs`:

```bash
../../ml-opt -i pbx_1mm_1.75kms.i --check-input
```

This loads the TorchScript model, so it also confirms that libtorch can read it.

## 2. Run a coupled simulation

`inputs/` has two 80 x 1000 um cases at 1.75 km/s:
- `pbx_1mm_1.75kms.i`: Voronoi PBX microstructure (`bulk_grains = true`)
- `random_1mm_1.75kms.i`: fully random `density_i` (`bulk_grains = false`)

Change `velocity` in `[BCs]` for another impact speed. All paths are relative (`csv/...` and
`../models/increment_surrogate_v2_ts.pt`), so run from `inputs/` or from a copy of it that keeps
`models/` next to it. The `nx`, `ny` of `[UserObjects/incremental]` must equal the mesh's element
counts.

```bash
cd ml/surrogate/inputs
```

```bash
sbatch run_negishi.sh pbx_1mm_1.75kms.i
```

The script purges modules, unsets `CPATH`, activates `moose` and runs on 128 ranks with
`ML_DIR=/depot/aamp/data/gonz1075/moose-torch/ml`. Set `ML_DIR` for another build.

## 3. Train the surrogate (Gilbreth GPU)

Data generation (float64 FD runs) dominates the cost, so use a GPU for both generation and training.

### 3.1 Environment

```bash
conda env create -f ml/surrogate/env/train.yml
```

```bash
conda activate surrogate-train
```

```bash
python -c "import torch; print(torch.__version__, torch.cuda.is_available())"
```

v2 was actually trained in a venv (`/depot/aamp/data/gonz1075/torch` on Gilbreth: Python
3.12.11, torch 2.15.0+cu132, numpy 2.5.5, matplotlib 3.11.2, pandas 3.1.1). The env file
reproduces it. If the GPU driver is older than CUDA 13.2, swap the index for `cu128`.

### 3.2 The v2 command

Run from `ml/surrogate/training` (the scripts import each other):

```bash
python -u train_increment.py --n 512 --factors 4 8 16 32 64 --t-end 3 --trajectories 64 --gen-device cuda --device cuda --epochs 8000 --data increment_data.pt --out increment_surrogate_v2.pt
```

Everything else used the defaults, which are stored in the checkpoint:

```bash
python -c "import torch; print(torch.load('../models/increment_surrogate_v2.pt', weights_only=False)['args'])"
```

`--data` is a cache: it is generated and written on the first run, and reused if it exists. The v2
cache is `/scratch/gilbreth/gonz1075/reactive-solver/increment_data.pt` (scratch, may be purged).
It isn't in the repository because of its size and because it can be regenerated.

A job for Gilbreth:

```bash
#!/bin/bash -l
#SBATCH -A <account>
#SBATCH -p <gpu partition>
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH -t 12:00:00
#SBATCH -J increment
#SBATCH -o increment_%j.out

ml conda
conda activate surrogate-train
cd <parent>/ml/surrogate/training
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
python -u train_increment.py --n 512 --factors 4 8 16 32 64 --t-end 3 --trajectories 64 --gen-device cuda --device cuda --epochs 8000 --data increment_data.pt --out increment_surrogate_v2.pt
```

### 3.3 Try it from Python

```python
from surrogate import KineticsSurrogate
model = KineticsSurrogate("../models/increment_surrogate_v2.pt")
T_new, Y_new = model.predict(T, Y, dt, h=(hx, hy))   # K, Y (3, nx, ny), ns, nm
```

## 4. Export to TorchScript for MOOSE

The exported file has to be written by **torch 2.1.0**, the same version as libtorch. A file saved
by a newer torch, like the training env's 2.15, generally won't load in `ml-opt`. torch 2.1.0
needs Python 3.11 or older and numpy < 2, so it gets its own env:

```bash
conda env create -f ml/surrogate/env/export.yml
```

```bash
conda activate surrogate-export
```

From `ml/surrogate/training`:

```bash
python export_torchscript.py ../models/increment_surrogate_v2.pt --output ../models/increment_surrogate_v2_ts.pt
```

The script compiles the sub-stepping and the cell-size dependent dt floor into the module, compares
the reloaded module with `surrogate.py` on random fields, and saves only if they agree.
`--no-dt-floor` gives the `_nofloor` variant. The module's interface:
- input `(1, 7, nx, ny)` float64: Y1, Y2, Y3, T [K], dt [ns], hx [nm], hy [nm]
- output `(1, 4, nx, ny)` float64: Y1, Y2, Y3, T at t + dt

Then point `model_file` in `[UserObjects/incremental]` at the new file and run
`--check-input` (section 1.6).

## 5. Changing the libtorch version

To use a newer libtorch (for example to export directly from the training env):

```bash
cd <parent>/moose
```

```bash
rm -rf framework/contrib/libtorch
```

```bash
./scripts/setup_libtorch.sh --version=X.Y.Z --cleanup
```

```bash
./configure --with-libtorch=<parent>/moose/framework/contrib/libtorch
```

```bash
cd ../ml && make clean && make -j 16
```

Then export with the same torch version. A newer libtorch may also need a newer MOOSE commit and
C++ standard, so check MOOSE's supported versions first.

## Troubleshooting

| Symptom | Cause |
| --- | --- |
| "PETSc was configured with MPICH but now appears to be compiling using a non-MPICH mpi.h" | `CPATH` still points at the system OpenMPI. `ml purge; unset CPATH`. |
| `--check-input` fails loading the model ("version", "constants.pkl", unknown op) | The `.pt` was exported with a newer torch than libtorch 2.1.0. Re-export in `surrogate-export`. |
| `Unknown type IncrementalSurrogateUO` | The app was built without these sources, or from another branch. |
| UO error that grid cells don't hold exactly one element | `nx`, `ny` don't match the mesh, or adaptivity is on. |
| `export_torchscript.py` fails importing numpy | numpy 2 in the export env. torch 2.1.0 needs numpy < 2. |
