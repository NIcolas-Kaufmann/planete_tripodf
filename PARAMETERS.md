http://arxiv.org/abs/2612.20569√# Where TriPoD's parameters are set (planete coupling)

Reference for changing TriPoD settings in planete. Line numbers are as of 2026-12-14.
* All values marked *compile time* need a rebuild of planete (`make` in `tri_growth_test/`).
* After any change, rerun the TriPoDPy check (`tripodpy_validation/README.md`).

## 1. Dust material, sizes and fragmentation

| quantity | value | defined in | how it reaches TriPoD | notes |
|---|---|---|---|---|
| bulk (solid) density ρ_s | 1.675 g/cm³ | `variables_tp.f90:24` (`rho_s`, compile time) | `initialize_dust(…, rho_s, …)` (`initial_disque_p.f90:227`) → `rhos_tri` (`tripod.f90:162`) | shared with two-pop; changing it changes both |
| monomer / minimum size s_min | 1e-5 cm | `variables_tp.f90:25` (`a_0_tp`, compile time) | first argument of `initialize_dust` → `a_min_tri` (`tripod.f90:158`) | shared with two-pop |
| initial s_max | 10·a_0_tp = 1e-4 cm | `initial_disque_p.f90:227` (second argument) | `a_max_initial` (`tripod.f90:182`) caps it by a drift limit (factor `5d-3`, `tripod.f90:206`) | |
| minimum shrinkage size s_lim | 1e-4 cm | `tripod.f90:15` (`a_lim`, compile time) | module constant | also the clamp value of `enforce_f` |
| fragmentation velocity | 100 cm/s | `tripod.f90:9` (`v_frag`, compile-time array) | module constant | **not read from the input**: `v_frag_tp`, `v_frag_rock_tp` and `v_frag_ice_tp` (`variables_tp.f90:6–7`, `input.f90:1430–1460`) only affect two-pop, which also switches between rock and ice at the ice line (`Pebble_Dust_Evolution.f90:1106`) |

## 2. Turbulence α (three separate values)

| TriPoD variable | used for | planete variable | input keys (`input.f90:1476–1505`) |
|---|---|---|---|
| `alpha_rad_tri` | radial dust diffusion D | `alpha_twopop_diff` | `alpha_diff`, `alpha_r`, or `alpha_tp` (sets all three) |
| `alpha_vert_tri` | settling, dust scale height | `alpha_twopop_vert` | `alpha_vert`, `alpha_z`, or `alpha_tp` |
| `alpha_turb_tri` | turbulent relative velocities, Reynolds number, fragmentation regime | `alpha_twopop_frag` | `alpha_frag`, `alpha_f`, or `alpha_tp` |

The three numbers are passed **once**, by `initialize_dust` (`initial_disque_p.f90:227` → `tripod.f90:159–161`), and stay constant in radius and time.
* Their default is **−1** (`variables_tp.f90:9–11`), which for two-pop means "use the gas α". TriPoD has no such fallback, so with `use_tripod` always set `alpha_tp`, or all three values, in the input.
* Two-pop gets per-cell arrays `alpha_diff/vert/frag` every gas substep from `get_alpha_vis` (`disk_alpha.f90:554–574`). These include radially varying or time-dependent α (`alpha_vis_mode`, dead zones, infall). TriPoD does not see any of that.
* The gas viscosity `alpha_vis` (input `alpha_vis`) is separate. TriPoD only feels it through the gas (Σ, v_gas).

## 3. Dust-to-gas ratio

`fpg` (input) → `rapport_poussiere_gaz` → `initialize_dust(…, fd2g, …)`. The initial Σ_d is fd2g·Σ_g, split into Σ₀/Σ₁ by `Sigma_initial` (`tripod.f90:216`). With `reduce_disk_opacity_fpg` the value is reduced by `reduction_fpg` (`input.f90:993–996`).

## 4. TriPoD model constants (`tripod.f90` header, compile time)

| constant | value | line | meaning |
|---|---|---|---|
| `f_fudge` | 0.4 | 8 | TriPoDPy `f.dv`: characteristic sizes f·a for relative velocities |
| `f_crit` | 0.425 | 14 | minimum Σ₁/Σ kept by `enforce_f` |
| `f_drift` | 0.8 | 16 | TriPoDPy `f.drift`: transport uses St·f_drift. **Not** the planete input `f_drift`/`fudge_drift`, which is two-pop's drift prefactor |
| `q_turb1`, `q_turb2`, `q_drfr`, `q_sweep_tri` | −3.5, −3.75, −3.75, −3 | 10–13 | power-law indices of the regimes |
| `Sig_floor_tri` | 1e-10 g/cm² | 17 | dust floor per population |
| `cfl_tri` | 0.1 | 18 | time-step factor |
| `inner_bc`, `inner_s_bc` | 1e-11 g/cm², 1e-4 cm | 81, 85 | fixed inner boundary values (Σ, s_max·Σ₁) |
| `outer_bc`, `outer_s_bc` | Σ of cell nrad−1 at t = 0 (`tripod.f90:177`), 7.84e-5 | 82, 86 | outer boundary |
| `use_growth_fudge` | .true. | 23 | growth fudge inside 1 AU (`growth_fudge`, `tripod.f90:1386`; band ±5 % of v_frag, reference radius 1 AU) |
| `use_gas_velocity` | .true. | 28 | dust moves with planete's gas velocity (`v_gas_in`) |
| `Nm_s`, `Nm_l` | 2, 5 | 6–7 | number of populations and characteristic sizes (structure of the method, do not change) |

Physical constants inside TriPoD are in `constants.f90`:
* `k_B` = 1.380649e-16, used for Brownian motion;
* `σ_H2` = 2e-15, used for the Reynolds number;
* plus G, m_p and others.

planete's own `kb` is 1.38064852e-16 (`modules.f90:75`); the 6e-7 difference is irrelevant. The mean free path is computed in planete with a literal `2.d-15` at each call site.

## 5. Gas quantities passed at every call

Call sites:
* `disk_evo.f90:401` (mode 1) and `:563` (mode 2, both in `MP_EVOLUTION_DISQUE`);
* `planete.f90:1161` (without substepping);
* `initial_disque_p.f90:227` (start).

| argument | planete source | definition |
|---|---|---|
| `Sigma` | `sigma_gas_sd` | gas surface density, floor `Sigmin` |
| `T` | `T_mid_sd` | midplane temperature |
| `cs` | √`cs2_mid_sd` | isothermal midplane sound speed, c_s² = k_B T/(μ m_u) |
| `H_gas` | `H_sd` | gas scale height (= c_s/Ω for the default vertically isothermal structure) |
| `eta` | `eta_sd` | −½ (c_s/v_K)² dlnP/dlnr, with dlnP/dlnr smoothed over ≥ ±10 cells (`PRESSURE_GRADIENT`, `drag.f90:304–378`) |
| `mump` | `kb·T_mid_sd/cs2_mid_sd` | mean molecular mass, consistent with c_s and T. This is planete's `mean_mol_weight()`, 2.2792 by default, composition-dependent with `track_composition`. Before 2026-12-14 it was a fixed 2.27 u |
| `mfp` | from `rho_mid_sd` and `mump` | 1/(√2·σ_H2·ρ/μ) |
| `OmegaK` | √(G M*/R³) | Keplerian frequency |
| `v_gas_in` | `vrad_gas_sd` | gas radial velocity (cell centres, < 0 inward); same array as two-pop |

The `*_sd` arrays are refreshed at every gas substep when `tripod_refresh_gas_substep` is on and there is no gap model; otherwise once per outer step (`MODIFY_GAS_DISK`, `drag.f90:21`). At the start (`initialize_dust`) the main arrays are used; no gas velocity exists yet.

## 5b. Pebble accretion by planets (pebble_accretion_mode 11/12, added 2026-12-14)

| setting | value | defined in |
|---|---|---|
| mode | input `pebble_accretion_mode 11` (no isolation stop) or `12` (stop at M_iso); only with `use_tripod` | `input.f90:806–820`, `pebble_acc.f90` |
| isolation mass prescription | input `peb_iso_mass_mode` (default 1, Lambrechts+14); St of s_max where needed | `pebble_acc.f90` (`PEBBLE_ISOLATION_MASS`) |
| bins per size decade | 21 | `tripod.f90` `pebacc_nbin_dec` |
| mass cut | top 0.1 % dropped | `pebacc_mass_cut` |
| 2D limit | ξ > 10 | `pebacc_xi_2d` |
| drag correction of R_acc | χ = 0.4, γ = 0.65 | `pebacc_chi`, `pebacc_gamma` |
| largest share of a cell's dust removed per disk step | 0.5 (the rest stays owed) | `pebacc_sink_frac_max` |
| maximum number of planets in the bookkeeping | 100 | `pebacc_np_max` |

Design and status: `plenete_source/tripod_pebble_accretion/DESIGN.md`.

## 6. Coupling switches (`tri_growth_test/parameters.h`, compile time)

| switch | line | meaning |
|---|---|---|
| `use_tripod` | 1361 | TriPoD instead of two-pop. The two cannot run together: `initial_disque_p.f90:221` initialises one or the other |
| `tripod_substepping` | 1363 | TriPoD inside `MP_EVOLUTION_DISQUE` (needed in practice; the other path is limited by `dt_min`) |
| `tripod_coupling_mode` | 1371 | 1: gas substep limited by TriPoD; 2: TriPoD subcycles in each gas substep |
| `tripod_refresh_gas_substep` | 1378 | refresh TriPoD's gas inputs every gas substep |
| `nrad_max` | 650 | grid size; must be the same in `planete_tripodf/parameters.h` (see below) |

## 7. Pitfalls

* `tripod.f90` does `include 'parameters.h'`, and gfortran takes **`planete_tripodf/parameters.h`** (an untracked copy) before `tri_growth_test/parameters.h`. TriPoD only needs `nrad_max` from it, and it must match the main file. The copy's other values (e.g. `tripod_substepping = .false.`) are not used by TriPoD.
* The standalone test drivers hard-code their grid: `main_static_disk.f90` uses 100 cells, `main_gap_test.f90` 399. They only compile with `nrad_max` set to that number.
* The validation kit reads the constants of sections 1 and 4 from `tripod.f90` and `variables_tp.f90`, and `Mstar`/`alpha_tp` from the run's `input`. If α, v_frag, ρ_s or a_0 are moved elsewhere, update `fortran_parameters()` in `tripodpy_validation/run_tripodpy_mirror.py`.
