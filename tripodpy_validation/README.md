# Checking the Fortran TriPoD in planete against TriPoDPy

`tripod.f90` is a port of TriPoDPy (Kaufmann et al. 2025; method: Pfeil et al. 2024). This folder checks that the port,
**as it runs inside planete**, evolves the dust the same way TriPoDPy does.

To do that, TriPoDPy is run on the gas of a finished planete run:
* it starts from the same initial dust;
* it uses the same constants;
* it copies the places where the Fortran deliberately differs from TriPoDPy.

The gas is then identical, so any remaining difference in Σ_d or s_max comes from the dust implementation.

| file | what it does |
|---|---|
| `run_tripodpy_mirror.py` | builds and runs the TriPoDPy simulation from a planete run directory |
| `compare_with_tripodpy.py` | compares the two runs at every common output time, writes plots, prints PASS/FAIL |

## Requirements

Python ≥ 3.11 with `tripodpy` (tested with 1.0.0), `h5py` and `matplotlib`. The environment in
`plenete_source/.venv` has all of them:

```bash
PY=/Users/ayann/Python_stuff/plenete_source/.venv/bin/python
KIT=/Users/ayann/Python_stuff/plenete_source/tri_growth_test/planete_tripodf/tripodpy_validation
```

## Procedure

### 1. Build planete with the configuration you want to check

The switches that matter:

| switch | file | meaning |
|---|---|---|
| `tripod_coupling_mode` | `tri_growth_test/parameters.h` | 1: gas substep limited by TriPoD; 2: TriPoD subcycles inside each gas substep |
| `use_growth_fudge` | `planete_tripodf/tripod.f90` (top of the module) | `.true.`: growth rate damped near v_frag inside 1 AU (faster); `.false.`: plain TriPoDPy growth (slower) |

Build with the main Makefile in `tri_growth_test/`. Three pitfalls:

* **Debug objects.** `planete_tripodf/Makefile` (standalone tests) writes the same `planete_tripodf/*.o` files with
  `-O0 -fcheck=all`. If you built the standalone tests last, delete those objects before building planete.
* **Clean builds fail.** In the main Makefile every object depends on all module objects, including `tripod.o`, while
  `tripod.f90` needs `interpolation.mod`. A build from a clean tree therefore stops with
  "Cannot open module file 'interpolation.mod'". Compile `planete_tripodf/constants.f90`, `interpolation.f90` and
  `csc_builder.f90` by hand first, with the Makefile's flags, then run `make`.
* **Two `parameters.h` files.** gfortran resolves `include 'parameters.h'` in `tripod.f90` to
  `planete_tripodf/parameters.h`, not `tri_growth_test/parameters.h`. Keep `nrad_max` the same in both.

### 2. Run planete

Use a fresh run directory with a copy of the `input` you want to check, plus:

```
disk_dt   1d3     ! output interval: gap_NNNN.outputdat and structure_disk.outputdat every 1 kyr (+ one 100 yr later)
time_end  3e4     ! quick check (seconds to a minute of planete); 1e5 for a full check
```

TriPoDPy only sees the gas at these output times and interpolates linearly between them. The reference results
below used `disk_dt 1d3`. A shorter interval samples the gas more finely, at the price of larger output files.

### 3. Run TriPoDPy on the planete gas

```bash
$PY $KIT/run_tripodpy_mirror.py --planete_dir RUN --out RUN/tripodpy_mirror --dt_cap_yr 1
```

What it does:
* It reads the constants from `tripod.f90` (v_frag, f_crit, f_drift, f_fudge, a_lim, q_*, floors, cfl, boundary
  values, `use_growth_fudge`), from `variables_tp.f90` (rho_s, a_0_tp) and from `RUN/input` (`Mstar`, `alpha_tp`),
  and prints them.
* It writes TriPoDPy snapshots at exactly planete's output times, into `RUN/tripodpy_mirror/data`, plus
  `run_info.json`.

Options and checks:
* **`--growth_fudge`.** The default `auto` takes `use_growth_fudge` from the current `tripod.f90`. If the binary
  that produced `RUN` was built with a different setting, pass `--growth_fudge on|off` explicitly.
* **The `t0 check` line** compares TriPoDPy's derived quantities (St, v_rel, q) with what planete wrote for the same
  initial state. Expected: St median ~1e-8, v_rel median ~1e-4 (up to 1–2 % beyond ~30 AU, see below), q identical.
  If it prints a WARNING, a constant or the build does not match; fix that before comparing.
* **Use `--dt_cap_yr 1`.** TriPoDPy's own step control misbehaves in the inner dust trap, in two ways (see below):
  * with the fudge on, s_max of one cell collapses to `s_lim` about every 50 steps, which costs many steps and
    makes s_max noisy at output times;
  * with the fudge off, the step collapsed to ~0 and the run stalled at 74.9 kyr.

  Capping the step at 1 yr avoids both. It only shortens TriPoDPy's steps and does not change the equations. The cause
  is a TriPoDPy `dt_Sigma` problem (see "Known differences"); the cap stands in for the Σ limit TriPoDPy loses.
* **`--out` must be a new or empty directory.** TriPoDPy refuses to overwrite existing `data*.hdf5` files. To rerun,
  delete the old output folder or choose a new name. A stopped run cannot be resumed; it starts again from t = 0.
* **Run time.** With the cap, a 30 kyr check takes a few minutes. 100 kyr takes about an hour, because the steps
  shrink as dust piles up in the trap.
* **`--t_end_yr`** stops earlier than the planete run. Use `--check_only` to stop after the t0 check.
* **`--gas_velocity auto|on|off`** (mirror only): whether the dust moves with planete's gas velocity. `auto` reads
  `use_gas_velocity` from `tripod.f90`. It must match the binary that made the planete run.
* **`--step_control tripodpy|fortran`**: `tripodpy` (default) uses TriPoDPy's own time-step rules. `fortran` uses
  those of `tripod.f90` (`dt_pred` only where a_max > a_lim and not at the edges; `dt_smax` with `min`). Since
  TriPoDPy 7b056ef `dt_smax` uses `max`, which gives up to ~70× shorter steps in the inner disk when the dust moves
  with the gas. Both give the same result within ~0.02 %, and `fortran` is ~4× faster.
* **Gas output cadence with gas advection** (`use_gas_velocity = .true.`). The kit only knows planete's gas at its
  output times and interpolates linearly between them. During the first ~10 kyr the inner gas still relaxes, and the
  default 1 kyr spacing then gives ~1 % differences in 0.1–1 AU that are only interpolation. For a strict early-phase
  check write the gas every 100 yr (`disk_dt 1d2`, e.g. a 10 kyr run). After ~20 kyr the 1 kyr spacing is enough.
  How the kit treats the first output interval follows `--gas_refresh` (below). The remaining differences shrink
  with the coupling interval: 0.31 % (100 yr) → 0.02 % (10 yr) in 0.3–1 AU at 1 kyr. They are the coupling's
  time resolution, not the port.
* **`--mu auto|planete|2.27`**: the mean molecular mass. `planete` = k_B·T/c_s² from the planete gas, which is what
  the Fortran gets since 2026-12-14 (2.2792 for the default composition). `2.27` = the fixed 2.27 u of older binaries.
  `auto` checks `disk_evo.f90`. It is stored in `run_info.json`. Where all TriPoD parameters are set:
  `planete_tripodf/PARAMETERS.md`.
* **`--gas_refresh auto|on|off`**: whether planete refreshed TriPoD's gas every gas substep
  (`tripod_refresh_gas_substep` in `tri_growth_test/parameters.h`, 2026-12-14; absent = off). It decides how the kit
  treats the first output interval, where planete writes `vrad_gas = 0` at t = 0:
  * off: the t = 0 gas is held over the interval, as TriPoD saw it during planete's first outer step;
  * on: the first computed gas velocity is used from t = 0, because only the first 1e-4 yr gas substep sees zero.
  It must match the binary that made the run; it is stored in `run_info.json`.
* **`--variant ref`** runs plain TriPoDPy physics instead (dust advected with the gas, no fudge, standard D). It
  shows how much the Fortran-only choices matter, so it is not expected to agree.

### 4. Compare

```bash
$PY $KIT/compare_with_tripodpy.py --planete_dir RUN --tripodpy_dir RUN/tripodpy_mirror
```

For every common output time the script computes:
* the total dust mass, and the dust mass inside 0.3 AU;
* per radial zone (0.1–0.3, 0.3–1, 1–10, 10–100, 100–1000 AU), the median |relative difference| of Σ_d and of
  s_max, in cells with Σ_d > 1e-8 g/cm².

Output:
* a table at a few times and the worst values over all times;
* `profiles.png` and `differences_vs_time.png` in `RUN/tripodpy_mirror/plots`;
* `RESULT: PASS` or `RESULT: FAIL`, with exit code 0 or 1.

The default tolerances are 1 % for Σ_d and dust mass and 2 % for s_max (`--tol_sigma`, `--tol_smax`).

## Reference results (December 2026, 0 → 100 kyr, default `input`, `disk_dt 1d3`)

All planete runs: the fixed code with both bug fixes. The worst values are taken over all common output times and
radial zones (zone medians).

| planete run (wall time) | TriPoDPy | covered | worst Σ_d | worst s_max | worst ΔM/M | result |
|---|---|---|---|---|---|---|
| mode 1, fudge on (315 s) | mirror, fudge on, **no cap** (3.3 h, 2.86 M steps) | 0–100 kyr | 0.06 % | 3.5 % | 0.0000 % | FAIL (s_max) |
| mode 2, fudge on (106 s) | mirror, fudge on, cap 1 yr (1.9 h, run in two parts) | 0–100 kyr | 0.36 % | 1.7 % | 0.0006 % | PASS |
| mode 2, fudge off (386 s) | mirror, fudge off, cap 1 yr (61 min, 1.6 M steps) | 0–100 kyr | 0.40 % | 1.25 % | 0.0001 % | PASS |
| mode 2, fudge off (386 s) | mirror, fudge off, **no cap** | 0–74 kyr (stalled) | 0.34 % | 1.25 % | 0.0001 % | PASS until the stall |
| mode 2, fudge on (106 s) | mirror, fudge on, **no cap, TriPoDPy 7b056ef** (28 min, 0.69 M steps) | 0–100 kyr | 0.39 % | 1.33 % (at t = 100 yr) | 0.0000 % | PASS |
| **mode 2, fudge on, gas velocity on** (85 s) | mirror, gas velocity on, TriPoDPy 7b056ef (20 min, 0.50 M steps) | 0–100 kyr | 1.08 % (2.1 kyr, 0.3–1 AU) | 1.75 % (100 yr) | 0.0017 % | FAIL by Σ_d at early outputs only: gas interpolation, see below |
| **mode 2, gas velocity on**, `disk_dt 1d2`, `dt_no_pl 100` (10 kyr) | mirror, gas velocity on, `--step_control fortran` (26 s) | 0–10 kyr | 0.43 % | 1.67 % (100 yr) | 0.0019 % | PASS |
| **mode 2, gas velocity on, gas refresh per substep**, `disk_dt 1d2`, `dt_no_pl 100` (20 kyr) | mirror, `--step_control fortran` | 0–20 kyr | 0.61 % | 0.23 % | 0.0017 % | PASS |
| same, 10 yr coupling (`dt_min 10`, `dt_no_pl 10`, `disk_dt 1d1`, 3 kyr) | mirror, `--step_control fortran` | 0–3 kyr | 0.026 % | 0.22 % (10 yr) | 0.0000 % | PASS |
| mode 2, gas velocity on, refresh, **μ from k_B T/c_s²**, `disk_dt 1d2`, `dt_no_pl 100` (20 kyr) | mirror, `--mu planete`, `--step_control fortran` | 0–20 kyr | 0.61 % | 0.11 % | 0.0017 % | PASS |

Notes:
* The only failure comes from TriPoDPy, not from the port. Without the cap, s_max in 0.1–0.3 AU jumps between
  0.1 % and 3.5 % from one output to the next, because TriPoDPy's collapse cycle in the trap is at a different phase
  at each output. With the cap, the same zone stays at ~0.3 % up to ~65 kyr (see below), and Σ_d agrees to 0.06 %
  throughout.
* With the fudge off and the cap, the worst s_max value is at t = 100 yr, an early transient while a_max first grows
  in the inner disk.
* With the fudge on, the cap is not fully enough at late times. After ~65 kyr, when the trap is densest, TriPoDPy
  still occasionally clamps one cell (cell 10, 0.12 AU) to `s_lim`, and the 0.1–0.3 AU s_max median spikes to
  ≤ 1.7 %. planete shows no such dip. This is the same TriPoDPy `dt_Sigma` problem (see "Known differences"); a
  mirror with the Fortran mask in `dt_Sigma` should remove it.
* With TriPoDPy 7b056ef (the dt_Sigma fix, see below) the uncapped mirror passes. Its worst s_max value is the
  early transient at 100 yr; the late collapse spikes of the old version are gone. Use 7b056ef or newer, and the
  cap is not needed (`--dt_cap_yr 0`).
* **Gas velocity on (default since 2026-12-14).** With the dust moving with the gas, the inner disk follows planete's
  gas velocity closely. With the default 1 kyr output spacing the kit interpolates the gas over 900 yr gaps while
  the inner disk still relaxes, which gives ≤ 1.1 % in 0.3–1 AU during the first few kyr (0.7 % at 10 kyr,
  ≤ 0.3 % after 30 kyr). With the gas written every 100 yr the same comparison passes at 0.43 %.
  * Neither the planete outer step (`dt_no_pl 100`: unchanged) nor the TriPoDPy step rules (`--step_control
    fortran`: unchanged, with 4× fewer steps) affect these differences.
  * One step from the same state with the same dt agrees to ~1e-11 (`tripod_python_comparison/onestep_check/
    one_step_vgas.f90`).
* The mode-2, fudge-on TriPoDPy run was stopped at 84 kyr and continued from that snapshot with
  `plenete_source/tripod_python_comparison/continue_tripodpy_mirror.py`. The comparison shows no jump at the restart.
* The Σ_d differences in mode 2 (≲ 0.4 %) are larger than in mode 1 (≲ 0.06 %). In mode 2 the dust sees gas that is
  held fixed over ~700 yr substeps, while TriPoDPy interpolates the gas smoothly in time.
* Switching the fudge off changes planete's dust very little (Σ_d ≤ 0.03 %, s_max ≤ 0.6 % zone medians; up to ~9 % in
  single trap cells). It makes mode 2 3.6× slower (386 s instead of 106 s to 100 kyr).

The runs are in `plenete_source/tripod_python_comparison/` (`planete_mode1`, `planete_mode2`, `planete_mode2_nofudge`).
The TriPoDPy outputs are in the `tripodpy_mirror_cap*` subfolders; the uncapped mode-1 mirror is `python_mirror`.

## What the mirror copies from the Fortran

These are deliberate choices in `tripod.f90` that differ from TriPoDPy. The mirror applies them to TriPoDPy by
wrapping its functions; TriPoDPy itself is not modified.

* **Gas advection of the dust follows `use_gas_velocity` in `tripod.f90`** (added 2026-12-14, default `.true.`).
  With `.true.` the dust moves with planete's gas velocity (`vrad_gas_sd`), as in TriPoDPy, and the mirror uses the
  gas velocity from `structure_disk.outputdat`. With `.false.`, or with older sources that lack the switch,
  `update_dust` sets `v_gas = 0`. The dust then only drifts through the pressure gradient, the inner pressure maximum
  (~0.14 AU) becomes a closed trap, and the mirror uses v_gas = 0 too. `--gas_velocity on|off` overrides the
  detection (`auto`); the choice is stored in `run_info.json`. All reference runs before 2026-12-14 have v_gas = 0.
* **Diffusion switched off at the edges.** D = 0 in the two cells at each edge; TriPoDPy only does this in the first cell.
* **`growth_fudge`**, when `use_growth_fudge = .true.`. Inside 1 AU, where v_rel(4,5) is within 5 % of v_frag, the
  s_max growth rate and `smax_dot_hyd` are multiplied by Ω(1 AU)/Ω(r).
* **Fortran constants and boundary values** are taken as they are, read from the sources.

The gas is prescribed rather than evolved by TriPoDPy:
* `nu = 0`, and TriPoDPy's gas integration steps are removed;
* Σ_g, T, H and η come from `structure_disk.outputdat`;
* c_s² = P/ρ_mid with ρ_mid = Σ/(√(2π) H), and μ = 2.27 u, as in `disk_evo.f90`.

## Known differences and limits

* **Initial v_rel offset.** Beyond ~30 AU, v_rel(4,5) at t0 differs by 1–2 % from what planete wrote. The cause is
  not found (probably planete computes the initial dust with a slightly different gas state than the first written
  structure). It does not show up in the later comparison.
* **TriPoDPy step-control problems in the trap (without the step cap).**
  * *With the fudge on:* when the growth rate passes through zero near v_frag, TriPoDPy's step grows by up to ~85× in
    one step. That step overshoots, and s_max collapses to `s_lim`. The cycle only appears with the fudge on; without
    it, the capped and uncapped runs take the same number of steps up to ~75 kyr.
  * *With the fudge off:* the run stalled at t = 74,886 yr, with its step below ~1e-7 yr for 400 000 steps. The capped
    run passed this time without problems.
  * *Cause (found 2026-12-14): TriPoDPy's `dt_Sigma`, not the port.* TriPoDPy evaluates its f_crit step prediction
    (`dt_pred`) also in outer cells clamped at `s_lim` (~300 AU at 30 kyr). There `enforce_f` has set
    Σ₁ = f_crit Σ and dΣ₁/ds = 0, so `dt_pred` is round-off:
    * exactly 0: `dt_Sigma` returns 0.0, and `dust.dt` (`dt_Sigma(sim) or 1e100`) treats that as "no limit". Only
      dt_smax is left, and the collapse cycle above follows. With the fudge on this happens in almost every step.
    * ~1e-21 instead of 0: a ~1e-11 yr step for the whole grid, which is the stall.

    `tripod.f90 calc_dt_Sigma` requires `a_max > a_lim` in that mask and skips the edge cells, so the Fortran is
    immune. Checks (`plenete_source/tripod_python_comparison/onestep_check/`):
    * Given the same state, one Fortran step with TriPoDPy's dt reproduces TriPoDPy's step (~1e-12 in Σ_d), including
      the collapse. With its own dt (0.19 instead of 2.8 yr) the Fortran does not collapse.
    * Uncapped TriPoDPy with the Fortran mask in `dt_Sigma` (patched in-process, TriPoDPy unchanged):
      * fudge on, 30–31 kyr: 0 collapses instead of 85, 1660 steps instead of 4865;
      * fudge off, from 74.1 kyr: passes the stall point (75.6 kyr, 0 collapses), where the original was stuck at
        74.6 kyr after 100 000 steps.

    The 1 yr cap only hides the missing Σ limit; with the mask fix no cap is needed. The overview notebook
    (`plenete_source/tripod_runs_comparison.ipynb`, section 6) has the details.
  * *Fixed upstream.* TriPoDPy commit `65d5eea` ("Minor fixes (#9)", 2026-10-12) sets `dt_pred = 1e100` where
    s_max ≤ 1.1 s_lim. Checked on 2026-12-14 with `7b056ef`, uncapped, same restart states: no collapses (2015
    steps instead of 4865 at 30–31 kyr) and no stall (reaches 75.6 kyr). Putting the old `dt_Sigma` back brings both
    failures back. The `.venv` still has the June version (`1ffeaaf`), and all reference runs above used it. After
    updating TriPoDPy in the `.venv`, the cap should no longer be needed.

    The new version also changes `dt_smax` from `min(|sdot|, |sdot + sdot_hyd|)` to `max(…)`, which is more
    conservative. tripod.f90 `calc_dt_smax` still uses `min`. The mask threshold also differs: TriPoDPy uses
    1.1 s_lim and keeps the edge cells, the Fortran uses a_lim and skips them. These are step-control differences
    only.
* **Mode 2 couples gas and dust more coarsely.** It subcycles TriPoD inside long gas substeps on gas that is frozen
  for each outer step. Compared with TriPoDPy on its own gas, expect a few 0.1 % in the inner disk.
* **No dust backreaction** on the gas in either code. In the trap the dust-to-gas ratio reaches ~0.5 by 100 kyr.
* **Constants not read automatically.** The script reads the constants listed above. If other TriPoDPy physics is
  changed in the Fortran (kernels, relative velocities, Brownian motion), the mirror does not know about it. The t0
  check catches most such changes.

## When to rerun

After changes to `tripod.f90`, `dust.f90`, `gas.f90`, the coupling in `disk_evo.f90`, the TriPoD-related parameters
or input, or a TriPoDPy update. A 30 kyr check with `--dt_cap_yr 1` takes a few minutes in total.
