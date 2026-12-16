"""Run TriPoDPy on the gas of a planete run, as a reference for the Fortran TriPoD inside planete.

TriPoDPy does not evolve the gas here. The gas is prescribed from the planete run's
`structure_disk.outputdat`, linearly interpolated in time between its snapshots. It uses the same quantities
the Fortran TriPoD receives in MP_EVOLUTION_DISQUE:

* Sigma, T, H, eta (planete's smoothed pressure gradient);
* c_s^2 = P / rho_mid with rho_mid = Sigma / (sqrt(2 pi) H);
* mu = 2.27 u.

Grid, initial dust state (first gap_NNNN.outputdat), floors, boundaries and dust parameters are read from the
Fortran sources and from the run's `input`, so that both codes solve the same problem:

* planete_tripodf/tripod.f90: v_frag, f_crit, f_drift, f_fudge (= TriPoDPy f.dv), a_lim (= s.lim), q_*, floors,
  cfl, boundary values, use_growth_fudge, use_gas_velocity (absent in sources before 2026-12-14 = v_gas 0);
* variables_tp.f90: rho_s, a_0_tp (= s.min);
* <planete run>/input: Mstar, alpha_tp.

Variants
--------
mirror (default): also reproduces the deliberate deviations of the Fortran port from TriPoDPy:
    D = 0 in the two cells at each edge, growth_fudge inside 1 AU (if enabled, see --growth_fudge), and, if
    use_gas_velocity is .false. (or absent, older sources), a zero gas radial velocity in the dust drift (see
    --gas_velocity). With use_gas_velocity = .true. the dust moves with planete's gas velocity, as in TriPoDPy.
ref: standard TriPoDPy dust physics with planete's gas radial velocity (shows the effect of those choices).

Usage (see README.md):
    python run_tripodpy_mirror.py --planete_dir RUN --out RUN/tripodpy_mirror [--t_end_yr 3e4] [--dt_cap_yr 1]
"""
import argparse
import glob
import json
import os
import re
import sys
import time

import numpy as np
import tripodpy
from tripodpy import Simulation
import tripodpy.constants as c
import tripodpy.std.dust as tdust
import tripodpy.std.sim as tsim

HERE = os.path.dirname(os.path.abspath(__file__))
TRIPOD_F90 = os.path.join(HERE, "..", "tripod.f90")
VARIABLES_TP_F90 = os.path.join(HERE, "..", "..", "variables_tp.f90")

# planete constants (tri_growth_test/modules.f90, unitsPL); equal to tripodpy.constants where it matters
AU_PL = 1.495978707e13
YR_PL = 365.25 * 86400.0
UMA_PL = 1.660539040e-24
MU = 2.27 * UMA_PL          # mump in disk_evo.f90 before 2026-12-14
KB_PL = 1.38064852e-16      # planete unitsPL kb (CODATA 2014); since 2026-12-14 TriPoD gets mump = kb T / cs2_mid
DISK_EVO_F90 = os.path.join(HERE, "..", "..", "disk_evo.f90")


# ------------------------------------------------------------------------------------------------------------
# Parameters from the Fortran sources and the planete input
# ------------------------------------------------------------------------------------------------------------
def _f90_number(text, name):
    """Value of `name = <number>` in a Fortran declaration (first match, comments ignored)."""
    for line in text.splitlines():
        code = line.split("!")[0]
        m = re.search(rf"\b{name}\s*=\s*([-+0-9.eEdD]+)", code, flags=re.IGNORECASE)
        if m:
            return float(m.group(1).lower().replace("d", "e"))
    raise KeyError(name)


def _f90_logical(text, name):
    for line in text.splitlines():
        code = line.split("!")[0]
        m = re.search(rf"\b{name}\s*=\s*\.(true|false)\.", code, flags=re.IGNORECASE)
        if m:
            return m.group(1).lower() == "true"
    raise KeyError(name)


def _f90_logical_or(text, name, default):
    try:
        return _f90_logical(text, name)
    except KeyError:
        return default


def _input_value(path, key):
    """Last uncommented `key value` line of a planete input file."""
    val = None
    with open(path) as f:
        for line in f:
            code = line.split("!")[0].split()
            if len(code) >= 2 and code[0].lower() == key.lower():
                val = float(code[1].lower().replace("d", "e"))
    return val


def fortran_parameters(planete_dir, mstar=None, alpha=None):
    tri = open(TRIPOD_F90).read()
    main_h = os.path.join(os.path.dirname(os.path.dirname(os.path.normpath(TRIPOD_F90))), "parameters.h")
    main = open(main_h).read() if os.path.exists(main_h) else ""
    vtp = open(VARIABLES_TP_F90).read()
    p = dict(
        v_frag=_f90_number(tri, "v_frag"), f_fudge=_f90_number(tri, "f_fudge"), f_crit=_f90_number(tri, "f_crit"),
        f_drift=_f90_number(tri, "f_drift"), a_lim=_f90_number(tri, "a_lim"), cfl=_f90_number(tri, "cfl_tri"),
        q_turb1=_f90_number(tri, "q_turb1"), q_turb2=_f90_number(tri, "q_turb2"), q_drfr=_f90_number(tri, "q_drfr"),
        q_sweep=_f90_number(tri, "q_sweep_tri"), sig_floor=_f90_number(tri, "Sig_floor_tri"),
        inner_bc=float(re.search(r"inner_bc\s*=\s*\[\s*([-+0-9.eEdD]+)", tri).group(1).lower().replace("d", "e")),
        inner_s_bc=_f90_number(tri, "inner_s_bc"), outer_s_bc=_f90_number(tri, "outer_s_bc"),
        use_growth_fudge=_f90_logical(tri, "use_growth_fudge"),
        use_gas_velocity=_f90_logical_or(tri, "use_gas_velocity", False),
        tripod_refresh_gas_substep=_f90_logical_or(main, "tripod_refresh_gas_substep", False),
        rho_s=_f90_number(vtp, "rho_s"), a_min=_f90_number(vtp, "a_0_tp"),
    )
    inp = os.path.join(planete_dir, "input")
    have_input = os.path.exists(inp)
    p["Mstar"] = mstar if mstar is not None else (_input_value(inp, "Mstar") if have_input else None)
    p["alpha_tp"] = alpha if alpha is not None else (_input_value(inp, "alpha_tp") if have_input else None)
    if p["Mstar"] is None or p["alpha_tp"] is None:
        raise RuntimeError(f"could not read Mstar / alpha_tp from {inp}; pass --mstar / --alpha")
    return p


# ------------------------------------------------------------------------------------------------------------
# planete output
# ------------------------------------------------------------------------------------------------------------
def read_gaps(planete_dir):
    """All gap_NNNN.outputdat (cols: i, R [cm], Sig0, Sig1, a_max, q, t [yr], St(a_max), v_rel(4,5)/...)."""
    files = sorted(glob.glob(os.path.join(planete_dir, "gap_*.outputdat")))
    if not files:
        raise RuntimeError(f"no gap_*.outputdat in {planete_dir}")
    first = np.loadtxt(files[0])
    times = np.array([float(np.loadtxt(f, max_rows=1)[6]) for f in files])
    return dict(r=first[:, 1], Sig0=first[:, 2], Sig1=first[:, 3], smax=first[:, 4], q=first[:, 5],
                St5=first[:, 7], vrel45=first[:, 8], t0=first[0, 6]), times


def read_structure(path, nr):
    """planete structure_disk.outputdat -> times [s] and gas fields (Nt, Nr) in CGS (columns: ecriture.f90)."""
    d = np.loadtxt(path)
    if d.shape[0] % nr != 0:
        raise RuntimeError(f"{path}: {d.shape[0]} rows is not a multiple of Nr={nr}")
    d = d.reshape(-1, nr, d.shape[1])
    t = d[:, 0, 9] * YR_PL
    _, keep = np.unique(t[::-1], return_index=True)          # keep the last block of repeated times
    keep = np.sort(len(t) - 1 - keep)
    d, t = d[keep], t[keep]
    R = d[0, :, 1] * AU_PL
    sig, H, P, T = d[:, :, 2], d[:, :, 3] * d[:, :, 1] * AU_PL, d[:, :, 4], d[:, :, 5]
    rho = sig / (np.sqrt(2.0 * np.pi) * H)
    return t, dict(Sigma=sig, T=T, Hp=H, cs=np.sqrt(P / rho), eta=d[:, :, 25],
                   vrad=-d[:, :, 12] * AU_PL / YR_PL), R


class GasTable:
    """Linear interpolation in time of the planete gas fields, cached per time."""

    def __init__(self, t, fields):
        self.t, self.f = t, fields
        self._tc, self._cache = None, {}

    def get(self, name, tnow):
        tnow = float(tnow)
        if tnow != self._tc:
            self._tc, self._cache = tnow, {}
        if name not in self._cache:
            t = self.t
            if tnow <= t[0]:
                v = self.f[name][0]
            elif tnow >= t[-1]:
                v = self.f[name][-1]
            else:
                i = np.searchsorted(t, tnow) - 1
                w = (tnow - t[i]) / (t[i + 1] - t[i])
                v = (1.0 - w) * self.f[name][i] + w * self.f[name][i + 1]
            self._cache[name] = v
        return self._cache[name]


# ------------------------------------------------------------------------------------------------------------
def use_fortran_step_control():
    """Replace TriPoDPy's dt_Sigma and dt_smax (in this process) by the rules of tripod.f90 calc_dt_Sigma/calc_dt_smax:
    dt_pred only where a_max > a_lim and not in the edge cells; dt_smax with min(|sdot|, |sdot + sdot_hyd|).
    TriPoDPy itself is not modified. Since 7b056ef TriPoDPy uses max(...) in dt_smax, which gives up to ~70x shorter
    steps in the inner disk once the dust moves with the gas."""
    import tripodpy.std.dust as tdust

    def dt_Sigma_f(sim):
        d = sim.dust
        if not np.any(d.S.tot[1:-1, ...] < 0.):
            return 1e100
        mask = np.logical_and(d.Sigma > d.SigmaFloor, d.S.tot < 0.)
        mask[0, :] = False
        mask[-1, :] = False
        mask2 = (d.S.tot[:, 1] * d.Sigma[:, 0] - d.S.tot[:, 0] * d.Sigma[:, 1] < 0.) & \
                (d.Sigma[:, 1] / d.Sigma.sum(-1) < 0.43) & (d.s.max > d.s.lim)
        mask2[0] = mask2[-1] = False
        dsda = tdust.dsigda(sim)
        num = 10 * (-0.1 * d.s.max[mask2] * dsda[mask2] + d.Sigma[mask2, 1] - d.f.crit * d.Sigma[mask2, :].sum(-1))
        den = d.S.tot[mask2, 1] * (d.f.crit - 1.) + d.f.crit * d.S.tot[mask2, 0] + dsda[mask2] * d.s.sdot_coag[mask2] \
            + d.S.smax_hyd[mask2] * dsda[mask2]
        with np.errstate(divide="ignore", invalid="ignore"):
            pred = np.abs(num / den)
        pred = np.where(np.isfinite(pred), pred, 1e100)
        dt = np.full(d.Sigma.shape, 1e100)
        dt[mask] = np.abs(d.Sigma[mask] / d.S.tot[mask])
        dt[mask2, 1] = np.minimum(dt[mask2, 1], pred)
        return dt.min(initial=1e100)

    def dt_smax_f(sim):
        d = sim.dust
        mask2 = (d.S.tot[:, 1] * d.Sigma[:, 0] - d.S.tot[:, 0] * d.Sigma[:, 1] < 0.) & (d.Sigma[:, 1] / d.Sigma.sum(-1) < 0.43)
        sdot = np.minimum(np.abs(d.s.sdot_coag[1:-1]), np.abs(d.s.sdot_coag[1:-1] + d.S.smax_hyd[1:-1]))
        dt = d.s.max[1:-1] / (sdot + 1e-100)
        dt[mask2[1:-1]] = 1e100
        return dt.min(initial=1e100)

    tdust.dt_Sigma, tdust.dt_smax = dt_Sigma_f, dt_smax_f


def build(planete_dir, variant, growth_fudge, dt_cap_yr, mstar=None, alpha=None, quiet=False, gas_velocity="auto",
          step_control="tripodpy", gas_refresh="auto", mu="auto"):
    par = fortran_parameters(planete_dir, mstar, alpha)
    fudge =par["use_growth_fudge"] if growth_fudge == "auto" else (growth_fudge == "on")
    # gas advection of the dust: always in ref; in mirror as the Fortran (use_gas_velocity), unless overridden
    gas_v = True if variant == "ref" else (par["use_gas_velocity"] if gas_velocity == "auto" else (gas_velocity == "on"))

    gap0, gap_times = read_gaps(planete_dir)
    R = gap0["r"]                                   # cell centres [cm] = sqrt(Ri(i) Ri(i+1)) as in tripod.f90
    nr = R.size
    tg, gas, R_struct = read_structure(os.path.join(planete_dir, "structure_disk.outputdat"), nr)
    assert np.allclose(R_struct, R, rtol=1e-6), "grid mismatch between gap and structure files"
    # planete writes vrad_gas = 0 at t = 0 (no gas step has been taken yet); the first gas step sets up the inflow.
    # How planete's TriPoD sees that start depends on tripod_refresh_gas_substep (parameters.h, 2026-12-14):
    #  * off (older binaries): the gas is frozen per outer step, and the first outer step is the first output interval
    #    (0 -> 100 yr); TriPoD sees the t = 0 gas with vrad_gas = 0 throughout it -> hold the t = 0 gas over it.
    #  * on: the gas is refreshed every gas substep; only the first substep (1e-4 yr) sees vrad_gas = 0 -> use the first
    #    computed gas velocity from t = 0 and interpolate the rest linearly.
    # (Interpolating vrad linearly from the zero would ramp the inflow up over 100 yr: 1-3 % in the inner disk.)
    refresh = par["tripod_refresh_gas_substep"] if gas_refresh == "auto" else (gas_refresh == "on")
    if len(tg) > 1:
        if refresh:
            if not np.any(gas["vrad"][0]):
                gas["vrad"][0] = gas["vrad"][1]
        else:
            tg = np.insert(tg, 1, tg[1] * (1.0 - 1e-9))
            gas = {k: np.insert(v, 1, v[0], axis=0) for k, v in gas.items()}
    tab = GasTable(tg, gas)

    ri = np.empty(nr + 1)                           # interfaces as tripod.f90 log_grid_interfaces
    ri[1:-1] = np.sqrt(R[:-1] * R[1:])
    ri[0], ri[-1] = R[0] ** 2 / ri[1], R[-1] ** 2 / ri[-2]

    sim = Simulation()
    sim.ini.star.M = par["Mstar"] * c.M_sun        # G*M_sun is identical in planete and tripodpy
    sim.ini.gas.alpha = par["alpha_tp"]
    sim.ini.dust.vFrag = par["v_frag"]
    sim.ini.dust.rhoMonomer = par["rho_s"]
    sim.ini.grid.mmin = 4.0 / 3.0 * np.pi * par["rho_s"] * par["a_min"] ** 3
    sim.grid.ri = ri
    sim.makegrids()
    sim.grid.r[...] = R                             # geometric centres as in planete
    sim.initialize()
    sim.verbosity = 0 if quiet else 1

    # ---- prescribed gas: TriPoDPy only integrates the dust ----
    sim.gas.nu[...] = 0.0
    sim.gas.nu.updater = None
    # mean molecular mass: as the Fortran gets it. Since 2026-12-14 disk_evo.f90 passes mump = kb T / cs2_mid
    # (planete's mean_mol_weight, 2.2792 for the default composition); before, a fixed 2.27 u.
    if mu == "auto":
        mu = "2.27" if "2.27d0 * uma" in open(DISK_EVO_F90).read() else "planete"
    if mu == "planete":
        sim.gas.mu.updater = lambda s: KB_PL * tab.get("T", s.t) / tab.get("cs", s.t) ** 2
        sim.gas.mu.update()
    else:
        sim.gas.mu[...] = MU
        sim.gas.mu.updater = None
    sim.gas.Sigma.updater = lambda s: tab.get("Sigma", s.t)
    sim.gas.T.updater = lambda s: tab.get("T", s.t)
    sim.gas.cs.updater = lambda s: tab.get("cs", s.t)
    sim.gas.Hp.updater = lambda s: tab.get("Hp", s.t)
    sim.gas.eta.updater = lambda s: tab.get("eta", s.t)
    if not gas_v:
        zeros = np.zeros(nr)
        sim.gas.v.visc.updater = lambda s: zeros
        sim.gas.v.rad.updater = lambda s: zeros
    else:
        sim.gas.v.visc.updater = lambda s: tab.get("vrad", s.t)
        sim.gas.v.rad.updater = lambda s: tab.get("vrad", s.t)
    sim.integrator.instructions = [ins for ins in sim.integrator.instructions
                                   if "Dust" in ins.description or "after dust step" in ins.description]

    # ---- dust parameters as in tripod.f90 ----
    sim.dust.s.min[...] = par["a_min"]
    sim.dust.s.lim = par["a_lim"]
    sim.dust.f.crit = par["f_crit"]
    sim.dust.f.drift = par["f_drift"]
    sim.dust.f.dv = par["f_fudge"]
    sim.dust.q.turb1, sim.dust.q.turb2 = par["q_turb1"], par["q_turb2"]
    sim.dust.q.drfrag, sim.dust.q.sweep = par["q_drfr"], par["q_sweep"]
    sim.t.cfl = par["cfl"]
    sim.dust.SigmaFloor[...] = par["sig_floor"]
    sim.dust.SigmaFloor.updater = None
    for f in (sim.dust.delta.rad, sim.dust.delta.turb, sim.dust.delta.vert):
        f[...] = par["alpha_tp"]
    sim.dust.v.frag[...] = par["v_frag"]

    outer_bc = np.array([gap0["Sig0"][-2], gap0["Sig1"][-2]])     # tripod.f90: outer_bc = Sig_tri(nrad_max-1,:)
    sim.dust.boundary.inner.setcondition("val", np.array([par["inner_bc"], par["inner_bc"]]))
    sim.dust.boundary.outer.setcondition("val", outer_bc)
    sim.dust.s.boundary.inner.setcondition("val", par["inner_s_bc"] * par["inner_bc"])     # s_max * Sigma_1
    sim.dust.s.boundary.outer.setcondition("val", par["outer_s_bc"] * outer_bc[1])

    if variant == "mirror":
        def D_fortran(s):
            D = tdust.D_mod(s)
            D[:2, ...] = 0.0
            D[-2:, ...] = 0.0
            return D
        sim.dust.D.updater = D_fortran

        if fudge:
            # tripod.f90 growth_fudge: inside 1 AU, if |v_rel(4,5) - v_frag| / v_frag < 0.05,
            # scale sdot_coag and smax_dot_hyd by OmegaK(i_min) / OmegaK(i), i_min = argmin |Ri - 1 AU|
            imin = int(np.argmin(np.abs(ri - 1.0 * AU_PL)))

            def fudge_factor(s):
                fac = np.ones(nr)
                mask = np.abs(s.dust.v.rel.tot[:, 3, 4] - s.dust.v.frag) / s.dust.v.frag < 0.05
                mask[imin + 1:] = False
                fac[mask] = s.grid.OmegaK[imin] / s.grid.OmegaK[mask]
                return fac

            def smax_deriv_fudge(s, t, smax):
                ds = tdust.smax_deriv(s, t, smax) * fudge_factor(s)
                s.dust.s.sdot_coag = ds
                return ds
            sim.dust.s.max.differentiator = smax_deriv_fudge
            sim.dust.S.smax_hyd.updater = lambda s: tdust.S_smax_hyd(s) * fudge_factor(s)

    if step_control == "fortran":
        use_fortran_step_control()

    if dt_cap_yr and dt_cap_yr > 0:
        cap = dt_cap_yr * YR_PL
        sim.t.updater = lambda s: min(tsim.dt(s), cap)

    # ---- initial dust state from planete ----
    sim.dust.Sigma[:, 0] = gap0["Sig0"]
    sim.dust.Sigma[:, 1] = gap0["Sig1"]
    sim.dust.s.max[...] = gap0["smax"]
    sim.t = gap0["t0"] * YR_PL
    sim.update()
    return sim, par, dict(gap0=gap0, gap_times=gap_times, gas_t_end_yr=tg[-1] / YR_PL, growth_fudge=fudge, gas_velocity=gas_v, gas_refresh=refresh, mu=mu)


def check_t0(sim, gap0, sig_floor):
    """Derived quantities right after setup vs what planete wrote for the same state."""
    m = (gap0["Sig0"] + gap0["Sig1"]) > 2 * sig_floor
    dSt = np.abs(sim.dust.St[m, 4] / gap0["St5"][m] - 1)
    dv = np.abs(sim.dust.v.rel.tot[m, 3, 4] / gap0["vrel45"][m] - 1)
    dq = np.abs(sim.dust.qrec[m] - gap0["q"][m])
    print(f"t0 check vs planete (dusty cells): St(s_max) rel. diff median {np.median(dSt):.1e} max {dSt.max():.1e};"
          f" v_rel(4,5) median {np.median(dv):.1e} max {dv.max():.1e}; q max diff {dq.max():.1e}")
    ok = np.median(dSt) < 1e-4 and np.median(dv) < 1e-2 and dq.max() < 1e-6
    if not ok:
        print("WARNING: the TriPoDPy setup does not reproduce planete's initial dust state. Check Mstar, alpha_tp,"
              " v_frag, rho_s, a_0_tp and whether the binary was built from the current sources.")
    return ok


def main():
    sys.stdout.reconfigure(line_buffering=True)          # progress is visible when the output goes to a log file
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--planete_dir", required=True, help="planete run directory (gap_*.outputdat, structure_disk.outputdat, input)")
    ap.add_argument("--out", required=True, help="output directory (HDF5 files go to OUT/data)")
    ap.add_argument("--variant", choices=["mirror", "ref"], default="mirror")
    ap.add_argument("--growth_fudge", choices=["auto", "on", "off"], default="auto",
                    help="mirror only; auto = use_growth_fudge from tripod.f90 (must match the binary that made the run)")
    ap.add_argument("--gas_velocity", choices=["auto", "on", "off"], default="auto",
                    help="mirror only; auto = use_gas_velocity from tripod.f90 (absent = off; must match the binary that made the run)")
    ap.add_argument("--mu", choices=["auto", "planete", "2.27"], default="auto",
                    help="mean molecular mass: planete = kb T / c_s^2 from the planete gas (Fortran since 2026-12-14); 2.27 = fixed 2.27 u (older binaries); auto reads disk_evo.f90")
    ap.add_argument("--gas_refresh", choices=["auto", "on", "off"], default="auto",
                    help="auto = tripod_refresh_gas_substep from tri_growth_test/parameters.h (absent = off); must match the binary")
    ap.add_argument("--step_control", choices=["tripodpy", "fortran"], default="tripodpy",
                    help="tripodpy = TriPoDPy's own dt rules; fortran = the dt rules of tripod.f90 (calc_dt_Sigma, calc_dt_smax)")
    ap.add_argument("--t_end_yr", type=float, default=None, help="default: last planete output time")
    ap.add_argument("--dt_cap_yr", type=float, default=0.0,
                    help="cap the TriPoDPy step [yr]; 0 = off. Only needed with TriPoDPy older than 65d5eea (dt_Sigma bug)")
    ap.add_argument("--mstar", type=float, default=None, help="override Mstar [M_sun] (default: from input)")
    ap.add_argument("--alpha", type=float, default=None, help="override alpha_tp (default: from input)")
    ap.add_argument("--check_only", action="store_true", help="set up and check t0 against planete, do not run")
    args = ap.parse_args()

    sim, par, info =build(args.planete_dir, args.variant, args.growth_fudge, args.dt_cap_yr, args.mstar, args.alpha,
                          gas_velocity=args.gas_velocity, step_control=args.step_control,
                          gas_refresh=args.gas_refresh, mu=args.mu)
    print("parameters:", json.dumps({k: par[k] for k in sorted(par)}))
    print(f"variant {args.variant}, growth_fudge {'on' if info['growth_fudge'] and args.variant == 'mirror' else 'off'},"
          f" gas velocity {'on' if info['gas_velocity'] else 'off'}, gas refresh {'on' if info['gas_refresh'] else 'off'}, mu {info['mu']}, step control {args.step_control}, dt cap {args.dt_cap_yr or 'off'} yr, tripodpy {tripodpy.__version__}")
    ok = check_t0(sim, info["gap0"], par["sig_floor"])
    if args.check_only:
        sys.exit(0 if ok else 1)

    t_end = args.t_end_yr if args.t_end_yr is not None else info["gap_times"][-1]
    if t_end > info["gas_t_end_yr"] * (1 + 1e-9):
        sys.exit(f"t_end {t_end:g} yr is beyond the last planete gas snapshot ({info['gas_t_end_yr']:g} yr)")
    # snapshots exactly at the planete output times, so the comparison needs no interpolation
    tsnap = info["gap_times"][(info["gap_times"] >= info["gap0"]["t0"]) & (info["gap_times"] <= t_end * (1 + 1e-12))]
    if tsnap[-1] < t_end:
        tsnap = np.append(tsnap, t_end)
    os.makedirs(args.out, exist_ok=True)
    sim.writer.datadir = os.path.join(args.out, "data")
    sim.writer.overwrite = False
    sim.writer.dumping = False
    sim.t.snapshots = tsnap * YR_PL
    with open(os.path.join(args.out, "run_info.json"), "w") as f:
        json.dump(dict(planete_dir=os.path.abspath(args.planete_dir), variant=args.variant,
                       growth_fudge=bool(info["growth_fudge"] and args.variant == "mirror"),
                       gas_velocity=bool(info["gas_velocity"]), gas_refresh=bool(info["gas_refresh"]), mu=info["mu"],
                       step_control=args.step_control, dt_cap_yr=args.dt_cap_yr,
                       t_end_yr=t_end, tripodpy=tripodpy.__version__, parameters=par, t0_check_ok=bool(ok)), f, indent=1)

    nstep = {"n": 0}
    t0 = time.time()
    last = {"t": t0}

    def progress(s):
        nstep["n"] += 1
        if time.time() - last["t"] > 60:
            last["t"] = time.time()
            print(f"  t = {s.t / YR_PL:10.1f} yr  steps = {nstep['n']}  wall = {time.time() - t0:7.0f} s", flush=True)
    sim.updater.systole = progress
    sim.run()
    print(f"DONE steps={nstep['n']} wall_s={time.time() - t0:.1f}", flush=True)


if __name__ == "__main__":
    main()
