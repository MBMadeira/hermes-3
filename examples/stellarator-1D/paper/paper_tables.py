#!/usr/bin/env python3
"""Print the numbers in the paper's tables from the runs of run_paper.sh.

    python3 paper_tables.py OUT_DIR [--json results.json]

Each table is printed with the value in the paper next to the value computed
from the runs. Runs that are missing are skipped. Section numbers refer to the
paper ("Binormal ExB drift in a 1D model of the W7-X island scrape-off layer").
"""

import argparse
import glob
import importlib.util
import json
import os
import sys

import numpy as np
from netCDF4 import Dataset

HERE = os.path.dirname(os.path.abspath(__file__))
EX = os.path.dirname(HERE)
QE = 1.602176634e-19
MP = 1.67262192595e-27


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(EX, path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sys.path.insert(0, os.path.join(EX, "kriete-exb-drift"))  # compare.py imports analytic
analytic = module("analytic", "kriete-exb-drift/analytic.py")
compare = module("compare", "kriete-exb-drift/compare.py")
pressure = module("pressure_analyse", "kriete-exb-drift-pressure/analyse.py")
recycling = module("recycling_analyse", "kriete-exb-drift-recycling/analyse.py")
momentum = module("check_momentum_flux", "kriete-exb-drift-pressure/check_momentum_flux.py")

OUT = None
RESULTS = {}


def path(name):
    return os.path.join(OUT, name)


def have(name):
    """True if run_paper.sh finished this run"""
    return os.path.exists(os.path.join(path(name), "finished"))


def heading(text):
    print(f"\n{'=' * 78}\n{text}\n{'=' * 78}")


def table(header, rows):
    widths = [max(len(str(x)) for x in col) for col in zip(header, *rows)]
    line = lambda row: "  ".join(str(x).rjust(w) for x, w in zip(row, widths))
    print(line(header))
    print("  ".join("-" * w for w in widths))
    for row in rows:
        print(line(row))


def last(run, name):
    """Last output of a scalar diagnostic"""
    files = sorted(glob.glob(os.path.join(path(run), "BOUT.dmp.*.nc")))
    with Dataset(files[0]) as ds:
        var = ds.variables[name]
        value = np.array(var[:], dtype=float).ravel()[-1]
        return float(value * float(getattr(var, "conversion", 1.0)))


def steady(run):
    """Largest relative change of the ion density over the last output"""
    files = sorted(glob.glob(os.path.join(path(run), "BOUT.dmp.*.nc")))
    with Dataset(files[0]) as ds:
        name = next(f"N{s}" for s in ["d+", "i"] if f"N{s}" in ds.variables)
        n = np.array(ds.variables[name][-2:, 0, :, 0], dtype=float)
        myg = int(ds.variables["MYG"][:])
        n = n[:, myg:-myg]
        return float(np.max(np.abs(n[1] - n[0]) / n[1]))


def fmt(x, digits=3):
    return f"{x:.{digits}f}"


# ---------------------------------------------------------------- section 5.1
def isothermal():
    heading("Section 5.1: isothermal benchmark")

    print("\nConvergence at gamma = 0.25 (paper table 'Cells / n_up/n_lo / stagnation / zero flux')")
    paper = {100: (1.6175, 0.6635, -0.2439), 200: (1.6342, 0.6745, -0.2467),
             400: (1.6452, 0.6803, -0.2482), 800: (1.6525, 0.6835, -0.2490)}
    rows = []
    for ny in [100, 200, 400, 800]:
        name = "I_g025" if ny == 200 else f"iso_g0.25_ny{ny}"
        if not have(name):
            continue
        res = compare.analyse(compare.load(path(name)))
        p = paper[ny]
        rows.append([ny, fmt(res["ratio"], 4), p[0], fmt(res["y_stag"], 4), p[1],
                     fmt(res["y_vy0"], 4), p[2], f"{steady(name):.0e}"])
        if ny == 800:
            inner = np.abs(res["ystar"]) < 0.95
            dev = np.max(np.abs(res["nstar"] - res["n_an"])[inner])
            dev_all = np.max(np.abs(res["nstar"] - res["n_an"]))
    rows.append(["analytic", fmt(analytic.target_density_ratio(0.25), 4), "",
                 fmt(analytic.stagnation_point(0.25), 4), "",
                 fmt(analytic.zero_poloidal_flux_point(0.25), 4), "", ""])
    table(["cells", "n_up/n_lo", "paper", "stagnation", "paper", "zero flux", "paper",
           "last change"], rows)
    if have("iso_g0.25_ny800"):
        print(f"800 cells: max |n/n_max - analytic| = {dev:.4f} for |y*| < 0.95 (paper 0.011), "
              f"{dev_all:.4f} everywhere (paper 0.026)")

    print("\nDrift scan, 200 cells (figure 3 and text)")
    paper = {0.25: (-0.2, -1.9), 0.5: (-0.6, -4.4), 0.6: (-0.9, -5.8), 0.75: (-1.7, -9.0),
             0.9: (-4.7, -17.1)}
    rows = []
    for g in [0.25, 0.5, 0.6, 0.75, 0.9, "0.9 (400 cells)"]:
        name = {0.25: "I_g025", "0.9 (400 cells)": "iso_g0.9_ny400"}.get(g, f"iso_g{g}")
        if not have(name):
            continue
        run = compare.load(path(name))
        gamma = float(np.mean(run["w"])) / (2 * run["cs"])
        exact = (1 + gamma) / (1 - gamma)
        u = run["v"] + run["w"]
        flux_lo, flux_up = abs(run["n"][0] * u[0]), run["n"][-1] * u[-1]
        flux_dev = 100 * (flux_up / flux_lo / exact - 1)
        dens_dev = 100 * (run["n"][-1] / run["n"][0] / exact - 1)
        share = flux_lo / (flux_lo + flux_up)
        v_up = run["v"][-1] / run["cs"]
        p = paper.get(g, (-2.6, -11.6))
        rows.append([g, fmt(gamma, 3), fmt(flux_dev, 1), p[0], fmt(dens_dev, 1), p[1],
                     fmt(share, 4), fmt((1 - gamma) / 2, 4), fmt(v_up, 3), fmt(1 - 2 * gamma, 3),
                     f"{steady(name):.0e}"])
    table(["gamma", "actual", "flux dev %", "paper", "density dev %", "paper",
           "lower share", "(1-g)/2", "v/c upper", "1-2g", "last change"], rows)

    print("\nDrift parameter >= 1, 200 cells (section 5.1 text; analytic M = g + sqrt(g^2 - 1))")
    rows = []
    paper = {1.0: (1.06, -0.96), 1.5: (2.61, -0.39), 2.0: (3.72, -0.27)}
    for g in [1.0, 1.5, 2.0]:
        name = f"iso_g{g}"
        if not have(name):
            continue
        run = compare.load(path(name))
        gamma = float(np.mean(run["w"])) / (2 * run["cs"])
        M = (run["v"] + run["w"]) / run["cs"]
        mid = len(M) // 2
        u = run["v"] + run["w"]
        flux_lo = abs(run["n"][0] * u[0])
        flux_up = run["n"][-1] * u[-1]
        rows.append([g, fmt(M[mid], 2), paper[g][0], fmt(gamma + np.sqrt(gamma**2 - 1), 2),
                     fmt(run["v"][-1] / run["cs"], 2), paper[g][1],
                     fmt(-(gamma - np.sqrt(gamma**2 - 1)), 2),
                     f"{100 * run['n'][0] / run['n'].max():.2f}",
                     f"{100 * flux_lo / (flux_lo + flux_up):.2f}", f"{steady(name):.0e}"])
    table(["gamma", "M mid", "paper", "analytic", "v/c upper", "paper", "analytic",
           "n_lo/n_max %", "lower flux %", "last change"], rows)


# ---------------------------------------------------------------- section 5.2
def pressure_runs():
    heading("Section 5.2: evolving pressure")
    print("\nTable 'v_E / gamma / T_e / T_i / n_up/n_lo / u/c / ExB work'")
    paper = {0: ("74.9/74.9", 1.000, 0.0), 66: ("77.0/75.4", 1.616, 3.8),
             132: ("83.2/75.3", 2.554, 12.2)}
    rows = []
    for v in [0, 66, 132]:
        name = f"P_vE{v}"
        if not have(name):
            continue
        res = pressure.analyse(pressure.load(path(name)))
        rows.append([v, fmt(res["gamma"], 2), f"{res['Te_lower']:.1f}/{res['Te_upper']:.1f}",
                     paper[v][0], f"{res['Ti_lower']:.1f}/{res['Ti_upper']:.1f}",
                     fmt(res["ratio"], 3), paper[v][1],
                     f"{res['u_lower']:+.2f}, {res['u_upper']:+.2f}",
                     fmt(100 * res["work_exb"] / res["power_in"], 1), paper[v][2],
                     fmt(res["energy_balance"], 3), f"{res['rel_change']:.0e}"])
    table(["v_E", "gamma", "T_e lo/up", "paper", "T_i lo/up", "n_up/n_lo", "paper",
           "u/c lo, up", "ExB work %", "paper", "energy bal.", "last change"], rows)

    print("\nFlux relation (section 3.4), values in the cells next to the targets")
    runs = [("P_vE66", "v_E = 66 m/s", 1.679, 1.693),
            ("P_vE132", "v_E = 132 m/s", 3.081, 3.115),
            ("P_half_const", "half power, 66 m/s", 2.067, 2.045),
            ("P_half_sheath", "half power, sheath drift", 1.400, 1.384),
            ("P_double_const", "double power, 66 m/s", 1.459, 1.464),
            ("P_double_sheath", "double power, sheath drift", 2.186, 2.202),
            ("F_vE66_ny400", "full sheath, 400 cells", 1.707, 1.718)]
    rows = []
    sonic = []
    for name, label, p_run, p_rel in runs:
        if not have(name):
            continue
        res = momentum.analyse(momentum.load(path(name)))
        RESULTS[name] = res
        rows.append([label, fmt(res["gamma_up"], 2), fmt(res["M_up"], 2),
                     fmt(res["flux_ratio"], 3), p_run, fmt(res["relation"], 3), p_rel,
                     f"{100 * res['Pi_spread']:.1f}", f"{100 * res['mach_residual_median']:.3f}"])
        for q in res["sonic_upper"]:
            if q["distance_to_target"] > 10:
                sonic.append([label, f"{q['distance_to_target']:.0f}",
                              f"{1e3 * q['minus_dlnc_ds']:.3f}", f"{1e3 * q['criterion']:.3f}",
                              f"{1e3 * q['no_drift_criterion']:.3f}"])
    table(["run", "gamma_up", "M_up", "flux ratio", "paper", "relation (Pi const.)", "paper",
           "Pi spread %", "Mach eq. resid. %"], rows)
    print("\nSonic points more than 10 m from the upper target (section 3.5) [1e-3 /m]")
    print("paper: v_E = 132: 46 m, 0.658, 0.666, 1.336; half power: 56 m, 1.098, 1.110, 1.697;"
          " full sheath: 25 m, 1.269, 1.278, 1.744")
    table(["run", "distance [m]", "-dln c/ds", "(1-gamma) S/Gamma", "S/Gamma"], sonic)


# ---------------------------------------------------------------- section 5.3
def recycling_runs():
    heading("Section 5.3: recycling")
    print("\nTarget density ratio (figure 4) and upper target temperature")
    paper = {"0": [1.0] * 4, "6.6": [1.34, 1.48, 1.66, 1.98], "66": [11.0, 20.8, 33.3, 54.1]}
    rows = []
    for v in ["0", "6.6", "66"]:
        for i, r in enumerate(["090", "095", "097", "098"]):
            name = f"R_vE{v}_R{r}"
            if not have(name):
                continue
            res = recycling.analyse(recycling.load(path(name)))
            rows.append([v, f"0.{r[1:]}", f"{res['Te_lower']:.1f}/{res['Te_upper']:.1f}",
                         fmt(res["ratio"], 2), paper[v][i], fmt(res["energy_balance"], 3),
                         fmt(100 * res["work_exb"] / res["power_in"], 1),
                         f"{res['rel_change']:.0e}"])
    if have("R_vE0_R099"):
        res = recycling.analyse(recycling.load(path("R_vE0_R099")))
        rows.append(["0", "0.99", f"{res['Te_lower']:.1f}/{res['Te_upper']:.1f} (paper 3.8)",
                     fmt(res["ratio"], 2), 1.0, fmt(res["energy_balance"], 3), "0.0",
                     f"{res['rel_change']:.0e}"])
    table(["v_E", "R", "T_e lo/up [eV]", "n_up/n_lo", "paper", "energy bal.",
           "ExB work %", "last change"], rows)

    print("\nFlux relation with neutrals, v_E = 66 m/s (paper table in section 5.3)")
    paper = {"090": (0.51, 0.98, 1.23, 4.8, 5.9), "095": (0.79, 1.64, 1.18, 10.6, 12.5),
             "097": (1.14, 2.42, 1.13, 18.3, 20.7), "098": (1.68, 3.50, 0.93, 35.5, 32.9)}
    rows = []
    for r in ["090", "095", "097", "098"]:
        name = f"R_vE66_R{r}"
        if not have(name):
            continue
        res = momentum.analyse(momentum.load(path(name)))
        RESULTS[name] = res
        p = paper[r]
        rows.append([f"0.{r[1:]}", f"{fmt(res['gamma_up'], 2)} ({p[0]})",
                     f"{fmt(res['M_up'], 2)} ({p[1]})",
                     f"{fmt(res['momentum_factor'], 2)} ({p[2]})",
                     f"{fmt(res['kinematic_factor'], 1)} ({p[3]})",
                     f"{fmt(res['flux_ratio'], 1)} ({p[4]})"])
    table(["R", "gamma_up (paper)", "M_up (paper)", "Pi_up/Pi_lo (paper)",
           "kinematic (paper)", "flux ratio (paper)"], rows)


# ---------------------------------------------------------------- section 5.4
def sheath_runs():
    heading("Section 5.4: drift from the sheath potential")
    print("\nPower scan (paper: v_E 29.7 / 66 / 133 m/s; flux ratio 1.40 / 1.68 / 2.19 with the"
          " sheath drift, 2.07 / 1.68 / 1.46 with constant v_E)")
    rows = []
    for label, const, sheath in [("half", "P_half_const", "P_half_sheath"),
                                 ("reference", "P_vE66", "P_ref_sheath"),
                                 ("double", "P_double_const", "P_double_sheath")]:
        if not (have(const) and have(sheath)):
            continue
        rc = momentum.analyse(momentum.load(path(const)))
        rs = momentum.analyse(momentum.load(path(sheath)))
        vE = last(sheath, "vE_binormal_exb_drift")
        rows.append([label, fmt(vE, 1), fmt(rs["flux_ratio"], 2), fmt(rc["flux_ratio"], 2)])
    table(["power", "v_E sheath [m/s]", "flux ratio sheath", "flux ratio constant"], rows)

    print("\nRecycling with the mean sheath potential (paper table in section 5.4)")
    paper = {"090": "66.0, 348/127, 126.5/44.5, 0.98", "095": "36.5, 207/55, 72.2/19.4, 0.95",
             "097": "14.0, 69/33, 24.1/11.5, 0.90", "098": "8.0, 36/21, 13.0/7.5, 0.88"}
    paper_ratio = {"090": 11.0, "095": 8.45, "097": 2.89, "098": 2.26}
    rows = []
    for r in ["090", "095", "097", "098"]:
        name = f"S_R{r}"
        if not have(name):
            continue
        res = recycling.analyse(recycling.load(path(name)))
        vE = last(name, "vE_binormal_exb_drift")
        phi_lo = last(name, "phi_sheath_lower_binormal_exb_drift")
        phi_up = last(name, "phi_sheath_upper_binormal_exb_drift")
        rows.append([f"0.{r[1:]}", fmt(vE, 1), f"{phi_lo:.0f}/{phi_up:.0f}",
                     f"{res['Te_lower']:.1f}/{res['Te_upper']:.1f}", fmt(res["u_upper"], 2),
                     paper[r], fmt(res["ratio"], 2), paper_ratio[r], f"{res['rel_change']:.0e}"])
    table(["R", "v_E", "phi lo/up [V]", "T_e lo/up", "u/c up", "paper", "n_up/n_lo", "paper",
           "last change"], rows)

    print("\nLower and upper target potential (paper: lower 62.2/53.3/6.4 m/s, ratio"
          " 19.4/23.6/1.95; upper 29.5/16.5/10.4 m/s, ratio 5.77/3.44/2.86)")
    rows = []
    for tag in ["SL", "SU"]:
        for r in ["090", "095", "097", "098"]:
            name = f"{tag}_R{r}"
            if not have(name):
                continue
            res = recycling.analyse(recycling.load(path(name)))
            rows.append([tag, f"0.{r[1:]}", fmt(last(name, "vE_binormal_exb_drift"), 1),
                         fmt(res["ratio"], 2), f"{res['Te_lower']:.1f}/{res['Te_upper']:.1f}"])
    table(["potential", "R", "v_E [m/s]", "n_up/n_lo", "T_e lo/up"], rows)


# ---------------------------------------------------------------- section 5.5
def cold_length(run):
    """Length of the region with T_e < 5 eV at the upper target [m]"""
    r = momentum.load(path(run))
    te, s, length = r["Te"], r["s"], r["length"]
    # The region can extend past the mid-point, so search from the hot lower
    # target towards the upper target for the first crossing of 5 eV
    for i in range(len(te) - 1):
        if te[i] >= 5 > te[i + 1]:
            f = (te[i] - 5) / (te[i] - te[i + 1])
            return length - (s[i] + f * (s[i + 1] - s[i]))
    return 0.0 if te[-1] >= 5 else length


def detachment():
    heading("Section 5.5: detachment")
    print("\nOpen loop: region with T_e < 5 eV at the upper target"
          " (paper: 73, 130, 215, 338, 478, 637, 880 m for 1, 2, 3, 4, 5, 6, 8 x source)")
    rows = []
    for k in [1, 2, 3, 4, 5, 6, 8]:
        name = f"D_x{k}"
        if have(name):
            rows.append([k, f"{cold_length(name):.0f}", f"{steady(name):.0e}"])
    table(["source x", "cold region [m]", "last change"], rows)
    print("\nController (paper: 298 m at x3.68 for 300 m; 148 m at x2.17 for 150 m)")
    rows = []
    for setpoint in [300, 150]:
        name = f"D_ctrl{setpoint}"
        if have(name):
            rows.append([setpoint, f"{last(name, 'detachment_front_location'):.0f}",
                         f"{last(name, 'detachment_control_src_mult'):.2f}"])
    table(["setpoint [m]", "front [m]", "source multiplier"], rows)


# ---------------------------------------------------------------- section 6
def other():
    heading("Sections 6.1 and 6.2")
    if have("R_vE66_R090_visc"):
        res = recycling.analyse(recycling.load(path("R_vE66_R090_visc")))
        print(f"Ion viscosity at R = 0.9, v_E = 66 m/s: n_up/n_lo = {res['ratio']:.2f} (paper 7.4)")
    for v in ["0.66", "2"]:
        name = f"R_vE{v}_R098"
        if have(name):
            res = recycling.analyse(recycling.load(path(name)))
            print(f"R = 0.98, v_E = {v} m/s: n_up/n_lo = {res['ratio']:.2f}"
                  f" (synthetic-diagnostic table: {'1.07' if v == '0.66' else '1.23'})")
    print("The synthetic diagnostic tables: python3 ../synthetic-cis/analyse_runs.py OUT_DIR CIS_DIR")

    print("\nWall-clock time of each run [s]")
    rows = []
    for f in sorted(glob.glob(os.path.join(OUT, "*", "finished"))):
        with open(f) as fh:
            rows.append([os.path.basename(os.path.dirname(f)), fh.read().split()[0]])
    table(["run", "time [s]"], rows)


def main():
    global OUT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out")
    parser.add_argument("--json", default=None)
    args = parser.parse_args()
    OUT = args.out
    for step in [isothermal, pressure_runs, recycling_runs, sheath_runs, detachment, other]:
        step()
    if args.json:
        with open(args.json, "w") as f:
            json.dump(RESULTS, f, indent=1)


if __name__ == "__main__":
    main()
