# CCD Two-Phase (CREST)

**CREST** is a research method for two-phase incompressible flow (for example a light drop in a heavy liquid)
built on **CCD**, the combined compact difference method: the first derivative f′ and the second derivative f″
are unknowns of one coupled implicit system (CCD is not "compact difference" in general). The aim, not
yet reached, is high spatial and temporal accuracy near the interface together with correct mass, momentum and energy
balances at large density ratios. This repository is the code, the notes and the machine-checked (Lean) parts of the proofs.

## The five basic ideas

Explained one by one, with the alternatives and the price, in [`docs/crest_overview.md`](docs/crest_overview.md)
(in Japanese). Definition: `docs/notes/190_crest_scheme_definition.md`; mathematics: `docs/notes/186_crest_mathematical_system.md`.
1. **CCD builds a smooth approximation space; it is not used to replace derivatives by differences.** The viscous
   terms come from integrals over that space (the weak form), and surface tension from the change of the curve's length.
2. **The velocity is the curl of a stream function, one per fluid** (plus a uniform flow in the outer fluid). Inside
   each fluid it is divergence-free at every point by construction. The test velocities are too, so the pressure drops
   out of the equations, up to a small remainder at the interface, and is not an unknown.
3. **The interface is one smooth closed curve built from the same basis.** The two fluids are tied weakly on that
   curve. The interface is not fitted to the grid.
4. **The computational points are carried with the flow, and within a step their weights do not change.** Together with
   area-preserving maps, a final orthogonal projection, and interface forces that sum to zero, and under stated
   assumptions, this gives the mass balance and the total momentum balance (up to the external force) inside one step,
   not across steps.
5. **The mid-time equations and the interface motion are solved together, and the velocity is then projected onto the
   new interface's space.** The surface force and the interface motion use the same map. Without external forces, and
   under stated assumptions, the sum of kinetic and surface energy then cannot grow within one step.

## One step

```mermaid
flowchart TD
  A["1. start of the step: velocity, interface, quadrature points"]
  B["2. carry the points to mid-time and solve, together, the mid-time velocity and the interface motion (including the area-preserving correction) → new interface"]
  C["3. carry the points to the end of the step and fit them onto the new interface (weights unchanged)"]
  D["4. project onto the velocity space that matches the new interface → new velocity"]
  E["5. rebuild the points for the next step (the seam, where a small momentum error enters)"]
  A --> B --> C --> D --> E
  E -. next step .-> A
```

## What is conserved and what is approximate

Inside one step there are written proofs, under the assumptions listed in note 186 (section 5), of: the mass of each
fluid, the total momentum (up to the external force), and an inequality for the sum of kinetic and surface energy (no
external force, no gravity). The project's ledger marks them as checked by two people, but does not record by whom;
parts are machine-checked in Lean. The price:
- Momentum and kinetic energy are slightly off at the seam between steps, where the points are rebuilt.
- The balance is not exact place by place (local momentum conservation, see below).
- The time step is tied to the square of the grid width (`tau` of order `h^2`).
- There is a rounding floor.

## Status

This is research in progress. What follows is what two people have checked, with the range it was measured in.
The current state is kept in [`docs/now.md`](docs/now.md) (the list below is a short copy, 2026-12-27); the one-page hand-over for newcomers is
[`docs/handover_overview.md`](docs/handover_overview.md) (in Japanese).
"order n" means that halving the grid width divides the error by 2^n.

**What can be said.** Setting for all items: two dimensions, periodic box, one circular drop, a smooth flow with a
known answer, equal viscosity in both fluids, short final time.
- Density ratio 100, grids 36, 48 and 60, three drop positions: all measured slopes of the velocity error (the exponent
  in the grid size) are above the thresholds fixed beforehand, which are 3.8 inside the fluids and 1.8 near the
  interface and overall. Density ratio 1000: the same, for one drop position. This means "above the threshold on these
  grids", not a proven order.
- Time step halved on a fixed grid of 48, density ratios 100 and 1000: consistent with second order in time. On
  coarser grids (density ratio 100) it is not: grid 24 does not agree, and grid 36 could not be decided.

**What cannot be said yet.**
- The convergence theorem is still being repaired. No error order is claimed as proven.
- Local momentum conservation does not meet the agreed acceptance criteria in the current version (criteria and
  results: `docs/handover_overview.md`, `docs/decisions.md`).
- No requirement is claimed as satisfied.
- Gravity, three dimensions, walls, several drops, merging or breakup, and GPU are not part of the method yet.
- Measurements with different viscosities in the two fluids, of a drop at rest, of surface waves and of the energy
  balance are planned; there are no results yet.

## How to run

All commands are run from the repository root. Python 3.13 (the version the pinned packages were checked with).

**1. Environment** (CPU only; pinned packages with hashes, see `requirements/README.md`):
```bash
python3 -m venv .venv && . .venv/bin/activate
pip install --require-hashes -r requirements/cpu.lock
pip install --no-deps --no-build-isolation --no-index -e ".[dev]"
```
This takes about 15 seconds with a network connection. A GPU needs `requirements/gpu.lock` instead (not tested here).

**2. Smallest CREST example**: one time step of the drop problem on a 24 x 24 grid, one thread, a few seconds.
```bash
source crest/step/env.sh seriesT 24 1                # problem name, grid size, number of threads
python crest/step/one_step.py sparse 0 out.npz      # version "sparse", starting from step 0
python -c "import numpy as np; q = np.load('out.npz'); print(q['mass2'], q['ndof'], q['its'])"
```
It is right if the last line prints `[0.09986619 0.39767266] 948 [2 7 7 2 2]`: the integral of the squared velocity
in each fluid, the number of unknowns, and the iteration counts. The run takes about 10 seconds and 0.4 GB.
Other grids and versions, and more steps:
`crest/step/README.md` (in Japanese). Larger grids need much more memory (grid 48 with the default version: about 3 GB).

**3. Lean proofs** (`formal/`): needs the Lean toolchain (v4.36.0, installed by `elan`) and a prepared Mathlib
(a download of several GB, pre-built cache). Then
```bash
python3 -I formal/check.py selftest   # check the checker, about 1.5 minutes (recorded)
python3 -I formal/check.py            # build and re-check all proofs; the continuous-integration limit is 30 minutes
```
Do not run `lake` or `lean` directly and do not run `lake update`. The Lean commands above were not run for this
README: they depend on a Mathlib that is not part of a fresh clone.

**4. Tests** (`pytest`; the slow marker is off by default):
```bash
OMP_NUM_THREADS=1 python -m pytest -q tests/test_boundary_and_operators.py tests/test_face_divergence.py tests/test_conserving.py
```
These three files take about one minute on one core (30 tests). The step scripts of CREST:
`python -m pytest -q crest/step/tests` (about 3 minutes). The whole suite takes about 35 minutes with
`-n auto`; run it when the library `basilisk_cupy/` changes.

## Map

- `crest/`: the CREST scripts. `crest/step/` holds the one-time-step scripts of the current method (kept);
  the rest is a set of speed-comparison prototypes (Numba, Rust, sparse solvers) that are not adopted.
- `basilisk_cupy/`: the Python package (the repository was formerly called `basilisk-cupy`): grids, CCD / FCCD
  operators, solvers, VOF / level-set interfaces, time integrators, with NumPy and CuPy back ends. It began as a
  port of [Basilisk](http://basilisk.fr); see [`docs/basilisk_port.md`](docs/basilisk_port.md).
- `formal/`: Lean 4 + Mathlib proofs of the algebra behind the method's theorems, and the checker `check.py`.
- `docs/`: `now.md` (current state), `decisions.md` (decisions), `notes/` (numbered design and theory notes),
  `theory/`, `figures/`, `operations.md`, and `basilisk_port.md`.
- `design/`: scripts and records of numerical design checks; `cases/`, `tests/`, `tools/`, `prototypes/`:
  research cases, tests, helper scripts, early prototypes. `requirements/`: pinned dependencies.

## Reading order

1. This file, then `docs/crest_overview.md` (the ideas, step by step, for a newcomer; Japanese), then
   `docs/handover_overview.md` (the method in one page, results, open problems; Japanese).
2. `docs/now.md` and `docs/decisions.md`: where things stand and what was decided.
3. `docs/notes/190_crest_scheme_definition.md` (the definition of the method), [`docs/crest_theorems.md`](docs/crest_theorems.md)
   (a map of the theorems, their status and what depends on what; Japanese), then `191_crest_theorem_table.md`, `186_crest_mathematical_system.md`,
   `187_crest_convergence_theorem.md` and `192_local_balance_theorem.md`.
4. `crest/step/README.md` to run the method, `formal/README.md` for the Lean side, and
   [`docs/basilisk_port.md`](docs/basilisk_port.md) for the operator library and its validation.

## License

GNU General Public License, version 3 only (`GPL-3.0-only`); see [`LICENSE`](LICENSE). Copyright (C) 2026
t0m0h1r0. Parts of `basilisk_cupy/` are a port of [Basilisk](http://basilisk.fr), whose source distribution
carries the GPL version 3 in `src/COPYING` and lists its authors in `src/AUTHORS`; this licence does not narrow
any right that the code derived from Basilisk already carries. [`NOTICE.md`](NOTICE.md) records which files port
or follow Basilisk, where the reference data in `tests/data/` and `cases/prosperetti_*.txt` come from, and what
has not been confirmed.
