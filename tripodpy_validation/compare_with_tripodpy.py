"""Compare the dust of a planete run (Fortran TriPoD) with the TriPoDPy run made from it by run_tripodpy_mirror.py.

For every output time present in both runs it computes:
* the total dust mass and the dust mass inside 0.3 AU;
* per radial zone, the median |relative difference| of Sigma_d and of s_max, relative to TriPoDPy, in cells with
  Sigma_d > 1e-8 g/cm^2.

Medians are used because single cells in the inner dust trap can be mid-way through an s_max collapse in one code
at an output time.

PASS if, at all common times, every zone median and the total dust mass agree within the tolerances.
Prints a table at selected times, writes plots, and exits with 0 (PASS) or 1 (FAIL).

Usage: python compare_with_tripodpy.py --planete_dir RUN --tripodpy_dir RUN/tripodpy_mirror [--tol_sigma 0.01] [--tol_smax 0.02]
"""
import argparse
import glob
import json
import os
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

AU = 1.495978707e13
YR = 365.25 * 86400.0
M_EARTH = 5.9722e27
ZONES = [(0.1, 0.3), (0.3, 1.0), (1.0, 10.0), (10.0, 100.0), (100.0, 1000.0)]
DUSTY = 1e-8                                     # g/cm^2
PLANETE = dict(color="#257de0", ls="-", label="planete (Fortran TriPoD)")
TRIPODPY = dict(color="#f47230", ls="--", label="TriPoDPy")
ZONE_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
TEXT2, GRID = "#6b6b6b", "#e6e6e6"


def load_planete(d):
    out = []
    for f in sorted(glob.glob(os.path.join(d, "gap_*.outputdat"))):
        a = np.loadtxt(f)
        out.append(dict(t=a[0, 6], r=a[:, 1], Sd=a[:, 2] + a[:, 3], smax=a[:, 4]))
    if not out:
        sys.exit(f"no gap_*.outputdat in {d}")
    return out


def load_tripodpy(d):
    files = sorted(glob.glob(os.path.join(d, "data", "data*.hdf5"))) or sorted(glob.glob(os.path.join(d, "data*.hdf5")))
    if not files:
        sys.exit(f"no data*.hdf5 in {d}/data")
    out = []
    for f in files:
        with h5py.File(f, "r") as h:
            out.append(dict(t=h["t"][()] / YR, r=h["grid/r"][:], ri=h["grid/ri"][:], Sd=h["dust/Sigma"][:].sum(1),
                            smax=h["dust/s/max"][:]))
    return out


def compare(pl, py):
    """Pair outputs at equal times and compute the statistics."""
    tpl = np.array([s["t"] for s in pl])
    ri = py[0]["ri"]
    area = np.pi * (ri[1:] ** 2 - ri[:-1] ** 2)
    R = py[0]["r"] / AU
    assert np.allclose(pl[0]["r"], py[0]["r"], rtol=1e-6), "radial grids differ"
    rows = []
    for s in py:
        j = int(np.argmin(np.abs(tpl - s["t"])))
        if abs(tpl[j] - s["t"]) > 1e-6 * max(s["t"], 1.0):
            continue
        p = pl[j]
        row = dict(t=s["t"], M_pl=np.sum(p["Sd"] * area) / M_EARTH, M_py=np.sum(s["Sd"] * area) / M_EARTH,
                   Min_pl=np.sum((p["Sd"] * area)[R < 0.3]) / M_EARTH, Min_py=np.sum((s["Sd"] * area)[R < 0.3]) / M_EARTH)
        for lo, hi in ZONES:
            m = (R >= lo) & (R < hi) & (s["Sd"] > DUSTY)
            row[f"dS_{lo:g}-{hi:g}"] = np.median(np.abs(p["Sd"][m] / s["Sd"][m] - 1)) if m.any() else np.nan
            row[f"da_{lo:g}-{hi:g}"] = np.median(np.abs(p["smax"][m] / s["smax"][m] - 1)) if m.any() else np.nan
        rows.append((row, p, s))
    return rows, R


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--planete_dir", required=True)
    ap.add_argument("--tripodpy_dir", required=True)
    ap.add_argument("--tol_sigma", type=float, default=0.01, help="max zone median |dSigma_d/Sigma_d| and |dM/M| (default 1 %%)")
    ap.add_argument("--tol_smax", type=float, default=0.02, help="max zone median |ds_max/s_max| (default 2 %%)")
    ap.add_argument("--plots", default=None, help="plot directory (default: TRIPODPY_DIR/plots)")
    args = ap.parse_args()

    info_f = os.path.join(args.tripodpy_dir, "run_info.json")
    if os.path.exists(info_f):
        info = json.load(open(info_f))
        print(f"TriPoDPy run: variant {info['variant']}, growth_fudge {info['growth_fudge']}, dt cap {info['dt_cap_yr']} yr,"
              f" t0 check {'ok' if info['t0_check_ok'] else 'FAILED'}, made from {info['planete_dir']}")
    rows, R = compare(load_planete(args.planete_dir), load_tripodpy(args.tripodpy_dir))
    if not rows:
        sys.exit("no common output times")

    # ---------------- table ----------------
    tl = [r[0]["t"] for r in rows]
    picks = sorted({min(tl, key=lambda x: abs(x - t)) for t in (1e3, 1e4, 3e4, 1e5, 3e5, 1e6) if t <= tl[-1] * 1.001} | {tl[-1]})
    zone_hdr = " | ".join(f"{lo:g}-{hi:g} AU dSig  ds_max" for lo, hi in ZONES)
    print(f"\nmedian |relative difference| planete vs TriPoDPy per zone (cells with Sigma_d > {DUSTY:g} g/cm^2)")
    print(f"{'t [yr]':>10s} {'M_d pl/py [M_E]':>22s} {'M_d<0.3AU pl/py':>18s} | {zone_hdr}")
    for row, _, _ in rows:
        if row["t"] in picks:
            cells = " | ".join(f"{100 * row[f'dS_{lo:g}-{hi:g}']:12.3f}% {100 * row[f'da_{lo:g}-{hi:g}']:6.2f}%" for lo, hi in ZONES)
            print(f"{row['t']:10.0f} {row['M_pl']:10.3f}/{row['M_py']:<10.3f} {row['Min_pl']:8.4f}/{row['Min_py']:<8.4f} | {cells}")

    # ---------------- verdict ----------------
    worst_S = max(((row[f"dS_{lo:g}-{hi:g}"], row["t"], f"{lo:g}-{hi:g} AU") for row, _, _ in rows for lo, hi in ZONES
                   if np.isfinite(row[f"dS_{lo:g}-{hi:g}"])), default=(0.0, 0.0, "-"))
    worst_a = max(((row[f"da_{lo:g}-{hi:g}"], row["t"], f"{lo:g}-{hi:g} AU") for row, _, _ in rows for lo, hi in ZONES
                   if np.isfinite(row[f"da_{lo:g}-{hi:g}"])), default=(0.0, 0.0, "-"))
    worst_M = max((abs(row["M_pl"] / row["M_py"] - 1), row["t"]) for row, _, _ in rows)
    ok = worst_S[0] <= args.tol_sigma and worst_a[0] <= args.tol_smax and worst_M[0] <= args.tol_sigma
    print(f"\nover {len(rows)} common output times (0 .. {tl[-1]:.0f} yr):")
    print(f"  worst zone median |dSigma_d| {100 * worst_S[0]:.3f} % (t = {worst_S[1]:.0f} yr, {worst_S[2]}), tolerance {100 * args.tol_sigma:g} %")
    print(f"  worst zone median |ds_max|   {100 * worst_a[0]:.3f} % (t = {worst_a[1]:.0f} yr, {worst_a[2]}), tolerance {100 * args.tol_smax:g} %")
    print(f"  worst |dM_dust|/M_dust       {100 * worst_M[0]:.4f} % (t = {worst_M[1]:.0f} yr), tolerance {100 * args.tol_sigma:g} %")

    # ---------------- plots ----------------
    pdir = args.plots or os.path.join(args.tripodpy_dir, "plots")
    os.makedirs(pdir, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": TEXT2, "xtick.color": TEXT2, "ytick.color": TEXT2,
                         "legend.frameon": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6})
    sel = [r for r in rows if r[0]["t"] in picks]
    fig, ax = plt.subplots(4, len(sel), figsize=(3.2 * len(sel), 9.5), sharex=True, squeeze=False,
                           gridspec_kw=dict(height_ratios=[2.2, 1, 2.2, 1]))
    for j, (row, p, s) in enumerate(sel):
        dusty = s["Sd"] > DUSTY
        for d, st in ((p, PLANETE), (s, TRIPODPY)):
            ax[0, j].loglog(R, np.where(d["Sd"] > DUSTY, d["Sd"], np.nan), lw=1.6, **st)
            ax[2, j].loglog(R, np.where(dusty, d["smax"], np.nan), lw=1.6, color=st["color"], ls=st["ls"])
        ax[1, j].semilogx(R, np.where(dusty, p["Sd"] / s["Sd"], np.nan), lw=1.2, color=PLANETE["color"])
        ax[3, j].semilogx(R, np.where(dusty, p["smax"] / s["smax"], np.nan), lw=1.2, color=PLANETE["color"])
        ax[0, j].set_title(f"t = {row['t']:,.0f} yr")
        for k, tol in ((1, args.tol_sigma), (3, args.tol_smax)):
            ax[k, j].axhline(1.0, color=TEXT2, lw=0.8)
            ax[k, j].set_ylim(1 - 10 * tol, 1 + 10 * tol)
        ax[3, j].set_xlabel("r [AU]")
        for a in ax[:, j]:
            a.set_xlim(R[0], R[-1])
    ax[0, 0].set_ylabel("Σ_dust [g/cm²]")
    ax[1, 0].set_ylabel("Σ_dust planete / TriPoDPy")
    ax[2, 0].set_ylabel("s_max [cm]")
    ax[3, 0].set_ylabel("s_max planete / TriPoDPy")
    ax[0, 0].legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    f1 = os.path.join(pdir, "profiles.png")
    fig.savefig(f1, dpi=130)

    t = np.array([r[0]["t"] for r in rows]) / 1e3
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for (lo, hi), col in zip(ZONES, ZONE_COLORS):
        ax[0].semilogy(t, [max(r[0][f"dS_{lo:g}-{hi:g}"], 1e-7) for r in rows], color=col, lw=1.4, label=f"{lo:g}–{hi:g} AU")
        ax[1].semilogy(t, [max(r[0][f"da_{lo:g}-{hi:g}"], 1e-7) for r in rows], color=col, lw=1.4)
    ax[0].axhline(args.tol_sigma, color=TEXT2, ls=":", lw=1)
    ax[1].axhline(args.tol_smax, color=TEXT2, ls=":", lw=1)
    ax[0].set_ylabel("zone median |ΔΣ_d / Σ_d|")
    ax[1].set_ylabel("zone median |Δs_max / s_max|")
    ax[0].legend(fontsize=8, ncol=2)
    ax[2].plot(t, [r[0]["M_pl"] for r in rows], lw=1.6, **PLANETE)
    ax[2].plot(t, [r[0]["M_py"] for r in rows], lw=1.6, **TRIPODPY)
    ax[2].set_ylabel("total dust mass [M_E]")
    ax[2].ticklabel_format(axis="y", useOffset=False)
    ax[2].legend(fontsize=8)
    for a in ax:
        a.set_xlabel("t [kyr]")
    fig.tight_layout()
    f2 = os.path.join(pdir, "differences_vs_time.png")
    fig.savefig(f2, dpi=130)
    print(f"\nplots: {f1}\n       {f2}")
    print("RESULT: PASS" if ok else "RESULT: FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
