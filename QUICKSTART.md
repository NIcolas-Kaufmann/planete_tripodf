# TriPoD in planete: quick start

planete can evolve its dust with **TriPoD** (Pfeil et al. 2024) instead of the two-population model (two-pop). The code is a
Fortran port of TriPoDPy (Kaufmann et al. 2025) in `planete_tripodf/tripod.f90`. Per radial cell it evolves:
* the mass of small grains Σ₀, from a_min to √(a_min·s_max);
* the mass of large grains Σ₁, from √(a_min·s_max) to s_max;
* the largest grain size s_max.

Within each cell the sizes follow a power law n(a) ∝ a^q, with q set from Σ₁/Σ₀. The dust is advected with planete's gas
velocity and diffuses, grows, fragments and drifts. It is evolved inside planete's gas step, so it always sees the current
gas.

This guide covers what you need to install, building, the input file, running, reading the output, planets with pebble
accretion, checking results, and the known limitations. For where every TriPoD parameter is defined, see `PARAMETERS.md` in this folder.

Cite Pfeil et al. (2024, A&A 691, A45) for the method and Kaufmann et al. (2025) for TriPoDPy. If you use pebble
accretion, also cite Lyra et al. (2023) and Eriksson et al. (2026, arXiv:2603.22550).

---

## 0. Requirements

Versions in brackets are the ones this setup was tested with (macOS on Apple silicon, Homebrew, December 2026).

**To build and run planete with TriPoD:**

| what | why | notes |
|---|---|---|
| Fortran compiler: gfortran [GNU Fortran 15.2, Homebrew GCC] | planete, completo, Mercury, TriPoD | the Makefile also supports `ifort` (`make compiler=ifort`); not tried with TriPoD |
| C compiler: clang or gcc [Apple clang 21] | SuperLU | |
| GNU make [3.81, the one macOS ships] | build | |
| LAPACK and BLAS: OpenBLAS [0.3.33, `brew install openblas`] | TriPoD solves its implicit step with LAPACK's banded solver `dgbsv` | the path is fixed in the Makefile: `LIBS_TRI = ... /opt/homebrew/opt/openblas/lib/libopenblas.dylib`. On another system edit that line, e.g. to `-lopenblas` or `-llapack -lblas` |
| SuperLU [7.0.1] | the sparse solver `c_fortran_dgssv` called from `tripod.f90` | expected in `tri_growth_test/superlu/`: `superlu/build/SRC/libsuperlu.a` and `superlu/FORTRAN/c_fortran_dgssv.o`; build steps below |
| CMake [4.2.1] | to build SuperLU | |
| Subversion [1.14] | the planete checkout; `completo/` comes in as an svn external | the Makefile names the binary from `svn info`. Outside an svn checkout pass `make codename=NAME` |
| planete's data folder | opacities, equation of state, composition tables, etc. | set with `path` in `input`; subfolders `DG`, `EOS`, `FRIED`, `composition`, `disc`, `magnitudes`, `opacity` |

The following are not needed:
* OpenMP: nothing is compiled with `-fopenmp`; the `libomp` path in the link flags is unused.
* `collresolve`: only for the optional Mercury collision model (`coll := true` in the Makefile).

Building SuperLU (tested from a fresh copy of the sources in `tri_growth_test/superlu/`):

```bash
cd tri_growth_test/superlu
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -Denable_internal_blaslib=OFF -Denable_fortran=OFF -DBUILD_SHARED_LIBS=OFF
make -j8 superlu                                   # -> build/SRC/libsuperlu.a
cd ../FORTRAN
cc -O3 -I../SRC -I../build/SRC -c c_fortran_dgssv.c -o c_fortran_dgssv.o
```

CMake picks a system BLAS for SuperLU (Accelerate on macOS). planete itself links OpenBLAS; both work.

**For the TriPoDPy check and the analysis scripts (optional):**
* Python ≥ 3.11 [3.14];
* `tripodpy` [TriPoDPy commit 7b056ef], which needs `dustpy` [1.0.9], `simframe` [1.0.6] and a Fortran compiler when built
  from source;
* `numpy`, `scipy`, `matplotlib`, `h5py`, `pandas`;
* Jupyter (`ipykernel`) for the notebooks;
* `ffmpeg` [8.0] for the movies.

## 1. Build

Switches in `tri_growth_test/parameters.h` (compile time):

| switch | value for TriPoD | meaning |
|---|---|---|
| `use_tripod` | `.true.` | TriPoD instead of two-pop. One binary runs one dust model; for two-pop build a second copy with `.false.` |
| `tripod_substepping` | `.true.` | evolve TriPoD inside the gas step (`MP_EVOLUTION_DISQUE`) |
| `tripod_coupling_mode` | `2` | 2: TriPoD subcycles with its own time step inside each gas substep (default). 1: the gas substep is limited by TriPoD's time step |
| `tripod_refresh_gas_substep` | `.true.` | TriPoD gets fresh gas at every gas substep (only without a gap model) |

TriPoD's own settings are compile-time constants in the header of `tripod.f90`, among them:
* `v_frag` = 1 m/s;
* `use_gas_velocity` = `.true.` (dust moves with the gas velocity);
* `use_growth_fudge` = `.true.`.

Then build:

```bash
cd tri_growth_test
make -j8                      # writes planete_tri_growth_test_<svn revision>
```

A build from scratch works with `make -j8` or plain `make`. Since 2026-12-15 the Makefile has explicit rules for the TriPoD
files, so module files are built in the right order. Before that, a build with no `.o`/`.mod` files left failed with
"Cannot open module file 'interpolation.mod'".

Build pitfalls:
* **`nrad_max` must agree in two places.** It must be the same in `tri_growth_test/parameters.h` and
  `planete_tripodf/parameters.h`. `tripod.f90` includes the copy in its own folder, not the main file.
* **Every rule depends on the `Makefile`.** Editing it rebuilds everything.
* **`make` only rebuilds what changed.** After editing a source file, plain `make` is enough.

Copy the binary into the run folder before a long run: relinking replaces the file under a running job.

## 2. Input file

Start from a normal planete `input` (disk, star, output). Lines that matter for TriPoD:

```text
! dust (TriPoD reads these at the start)
fpg       0.02      ! initial dust-to-gas ratio
alpha_tp  1.e-4     ! dust turbulence: radial diffusion, settling and fragmentation (all three)
!twopop   true      ! leave two-pop OFF in a TriPoD binary

! output
write_disk  true
disk_dt     1d4     ! every 1e4 yr: structure_disk and one TriPoD file gap_NNNN.outputdat
time_end    1e6
```

* **Always set `alpha_tp`**, or `alpha_diff`, `alpha_vert` and `alpha_frag` separately. Their default, −1, means
  "use the gas α" for two-pop, but TriPoD has no such fallback.
  * The values are read once and stay constant in radius and time.
  * planete prints "alpha_twopop… unused when twopop is disabled". The warning is wrong for TriPoD: TriPoD uses them.
* **The fragmentation velocity is not an input.** `v_frag_tp`, `v_frag_rock_tp` and `v_frag_ice_tp` only affect two-pop.
  To change TriPoD's, edit `v_frag` in `tripod.f90` and rebuild.
* **Material constants:** the bulk density ρ_s = 1.675 g/cm³ and the monomer size a_min = 1e-5 cm come from
  `variables_tp.f90`. Two-pop uses the same ones.

## 3. Run

planete reads `input` (and `donnees_MP` for planets) from the current folder:

```bash
mkdir myrun && cp input planete_tri_growth_test_7280 myrun/ && cd myrun
nohup ./planete_tri_growth_test_7280 > stdout.log 2> stderr.log &
```

Orientation for the run time (one core of a laptop, standard disk with 500 cells, M_gas = 0.1 M☉, 1 Myr):

| run | wall time |
|---|---|
| disk only, TriPoD | ~20 min |
| disk only, two-pop | seconds |
| one planet, pebble-accretion phase | fast |
| one planet, giant-planet phase (> 1000 M⊕) | hours, getting slower |

planete cannot restart a TriPoD run from a dump: `dump.f90` does not store the TriPoD state. A run always starts at
t = 0, and output files in the run folder are overwritten.

## 4. Output

| file | content |
|---|---|
| `gap_NNNN.outputdat` | TriPoD dust, one file per disk output. Columns: 1 cell, 2 R [cm], 3 Σ₀, 4 Σ₁ [g/cm²], 5 s_max [cm], 6 q, 7 t [yr], 8 St(s_max), 9 relative velocity [cm/s] |
| `structure_disk.outputdat` | gas, blocks of `nrad` rows per output. Columns: 2 R [AU], 3 Σ_gas = max(SIGMA, Sigmin), 4 H/R, 5 P, 6 T, 10 t [yr], 13 −v_gas [AU/yr], 26 η |
| `structure_disk_gsd.outputdat` | only with a gap model: the gas the dust sees (`*_sd` arrays), same columns |
| `tripod_pebacc.outputdat` | only with pebble accretion: t [yr], planet, R of its cell [AU], mass accreted, removed from the dust, still owed (Σ₀, Σ₁) [M⊕] |

The gas the dust sees is `sigma_gas_sd`. Without a gap model it equals column 3 of `structure_disk`.

Minimal Python to read one TriPoD output and rebuild the size distribution:

```python
import glob
import numpy as np

AU, A_MIN = 1.495978707e13, 1e-5
d = np.loadtxt(sorted(glob.glob("gap_*.outputdat"))[-1])
r_au, S0, S1, smax, q, t = d[:, 1] / AU, d[:, 2], d[:, 3], d[:, 4], d[:, 5], d[0, 6]
sigma_dust = S0 + S1                              # floor: 1e-10 g/cm² per population
s_int = np.sqrt(A_MIN * smax)                     # boundary between the two populations
# mass per ln(a) ~ a^(q+4): Sigma_0 spread over [A_MIN, s_int], Sigma_1 over [s_int, smax]
```

If an output time is written twice, keep the last file with that time (column 7). Ready-made readers for all of these
files are in `plenete_source/tripod_pebble_accretion/nb_tools.py`: `gap_series`, `gas_series`, `twopop_series`, `tracks`
and `ledger`.

## 5. Planets and pebble accretion

Planets are set up as usual (`nplanetes`, `type_input_mp 0`, `donnees_MP`). Example `donnees_MP` for one embryo:

```text
1
5.0 0.001 0.0005 0.0 0.0 0.0 0.1 0.0 3.2 1.0e5
```

The second line is: a [AU], e, i, three orbital angles, M_core [M⊕], M_envelope [M⊕], core density [g/cm³], start time [yr].

With TriPoD, use pebble accretion mode 11 or 12. The two-pop modes 1–10 are refused with `use_tripod`.

```text
pebble_accretion_mode  12     ! 11: no stop; 12: stop at the pebble isolation mass
peb_iso_mass_mode      1      ! isolation mass prescription (default 1, Lambrechts et al. 2014)
imethod                0      ! no planetesimal accretion
```

What it does:
* **Rate.** The polydisperse rate of Lyra et al. (2023), as used by Eriksson et al. (2026). It is evaluated per size bin
  of the TriPoD distribution (21 bins per decade, the largest 0.1 % of the mass dropped) and summed.
  * Each bin is limited by its own inflow of dust into the planet's cell.
  * Almost all of the rate comes from the top size decade.
* **Sink.** The accreted mass is removed from Σ₀ and Σ₁ of the planet's cell, in the proportion it was accreted, during the
  next disk step.
  * At most half of a cell's dust is removed per step; the rest stays owed and is taken later.
  * The bookkeeping in `tripod_pebacc.outputdat` shows removed + owed = accreted.
* **Isolation.** `peb_iso_mass_mode` with the Stokes number of s_max.

Not implemented with TriPoD:
* composition species of the pebbles; the rock/volatile split uses `fract_rocks`;
* the ice-line split;
* deposition of solids in the envelope;
* embryo formation from pebbles (SAPEC, direct collapse).

## 6. Checking a run against TriPoDPy

`tripodpy_validation/` reruns the dust of a finished planete run with TriPoDPy on exactly the same gas, and compares Σ_d
and s_max at every output (PASS/FAIL). Commands and options are in `tripodpy_validation/README.md`. Use it after changing
anything in `tripod.f90` or in the coupling. With outputs every 100 yr, a correct build agrees to ≲ 1 % in Σ_d and s_max.

## 7. Known limitations

* **α.** TriPoD's α is three constants from the input. Radially varying or time-dependent α (`alpha_vis_mode`, dead zones,
  infall) reaches the gas but not TriPoD's turbulence.
* **Fragmentation velocity.** v_frag is a single compile-time value, with no change at the ice line.
* **No restart from a dump, and no composition tracking** in TriPoD.
* **Giant planets without a gap model.** planete's gas accretion removes gas within ±1 Roche radius of the planet. Gas
  then flows into the planet from both sides, carries dust with it, and the planet takes only the gas.
  * The dust piles up just inside the planet, with dust-to-gas ratios ≫ 1, instead of at a pressure maximum outside.
  * This is a property of the setup, not of TriPoD; two-pop does the same.
  * The giant-planet phase is also very slow.
* **Gap model** (`type_gap_sd kanag`):
  * the dust sees Σ_gas·gap_depth and v_gas/gap_depth, while the gas evolution still contains the planet's accretion
    inflow;
  * the per-substep gas refresh is switched off;
  * this combination is still being tested.

## 8. Further reading

* `PARAMETERS.md`: every TriPoD parameter, the gas quantities TriPoD receives, the coupling switches.
* `tripodpy_validation/README.md`: the comparison with TriPoDPy and its results.
* `plenete_source/tripod_pebble_accretion/DESIGN.md`: design of the pebble accretion.
