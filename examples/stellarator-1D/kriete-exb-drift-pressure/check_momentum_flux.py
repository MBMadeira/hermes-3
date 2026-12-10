#!/usr/bin/env python3
"""Momentum flux, target-flux relation and sonic transition in drift runs.

In steady state the momentum flux along the field line is

    Pi = m n v u + p,      u = v + w,  w = v_E / Theta,  p = p_e + p_i

and with Gamma = n u, c^2 = (T_e + T_i) / m and M = u / c it can be written

    Pi = m Gamma [c (M + 1/M) - w].

Without neutrals or viscosity Pi is constant, and evaluating this at the two
targets gives the ratio of the target fluxes for any temperature profile:

    Gamma_up / |Gamma_lo| = (Pi_up / Pi_lo)
                            * [c_lo (M_lo + 1/M_lo) + w] / [c_up (M_up + 1/M_up) - w]

with M_up, M_lo the magnitudes of the target Mach numbers. The first factor
(momentum loss) is 1 without neutrals; the second is the kinematic factor,
(2 c_lo + w) / (2 c_up - w) for sonic targets.

Differentiating Pi with dGamma/ds = S gives the Mach-number equation

    (1 - M^2) dM/ds = (S/Gamma) M (M^2 + 1 - 2 gamma M) + (d ln c/ds) M (M^2 + 1)

with gamma = w / (2c). A smooth sonic transition inside the domain needs the
right-hand side to vanish there: -d ln c/ds = (1 - gamma) S/Gamma at M = +1 and
d ln c/ds = (1 + gamma) S/|Gamma| at M = -1.

For each run this prints the target values (from the cells next to the
targets), the variation of Pi along the field line, the flux ratio against the
relation with Pi constant (the kinematic factor; their ratio is Pi_up/Pi_lo),
any sonic point inside the domain against the criterion, and the residual of
the Mach-number equation.

Usage:
    python3 check_momentum_flux.py RUN_DIR [RUN_DIR ...] [--json OUT.json]

Works for one-processor runs of ../kriete-exb-drift-pressure and
../kriete-exb-drift-recycling (ion species i or d+), on uniform or packed grids,
with constant v_E or v_E from the sheath potential, and with
sheath_boundary_simple or sheath_boundary. Needs binormal_exb_drift:diagnose =
true (for w).
"""

import argparse
import glob
import json
import os

import numpy as np
from netCDF4 import Dataset

QE = 1.602176634e-19
MP = 1.67262192595e-27


def conv(ds, name, it=-1):
    var = ds.variables[name]
    data = np.array(var[it] if "t" in var.dimensions else var[:], dtype=float)
    return data * float(getattr(var, "conversion", 1.0))


def read_settings(run_dir):
    """Evaluated options from BOUT.settings, as {section: {key: value}}"""
    options = {"": {}}
    current = ""
    path = os.path.join(run_dir, "BOUT.settings")
    if not os.path.exists(path):
        return options
    with open(path) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if line.startswith("[") and line.endswith("]"):
                current = line[1:-1]
                options.setdefault(current, {})
            elif "=" in line:
                key, value = (s.strip() for s in line.split("=", 1))
                options.setdefault(current, {})[key] = value
    return options


def load(run_dir, it=-1):
    """Profiles of one run at output it (default: the last)"""
    files = sorted(glob.glob(os.path.join(run_dir, "BOUT.dmp.*.nc")))
    if len(files) != 1:
        raise RuntimeError(f"{run_dir}: expected one dump file, found {len(files)}")
    settings = read_settings(run_dir)
    r = {"run": run_dir}
    with Dataset(files[0]) as ds:
        names = ds.variables.keys()
        ion = next((s for s in ["d+", "i"] if f"N{s}" in names), None)
        if ion is None:
            raise RuntimeError(f"{run_dir}: no ion species d+ or i found")
        aa = float(settings.get(ion, {}).get("AA", 2.0 if ion == "d+" else 1.0))
        r["ion"] = ion
        r["m"] = aa * MP

        myg = int(ds.variables["MYG"][:])
        ny = ds.variables[f"N{ion}"].shape[2] - 2 * myg
        sl = slice(myg, myg + ny)

        def prof(name):
            return conv(ds, name, it)[0, sl, 0]

        rho_s0 = float(ds.variables["rho_s0"][:])
        dy = np.array(ds.variables["dy"][:])[0, sl]
        g_22 = np.array(ds.variables["g_22"][:])[0, sl] * rho_s0**2
        ds_par = dy * np.sqrt(g_22)  # Parallel cell length [m]
        r["ds"] = ds_par
        r["s"] = np.cumsum(ds_par) - 0.5 * ds_par
        r["length"] = float(np.sum(ds_par))

        r["n"] = prof(f"N{ion}")
        r["v"] = prof(f"NV{ion}") / (r["m"] * r["n"])
        r["p"] = prof(f"P{ion}") + prof("Pe")
        r["Te"] = prof("Te")
        w = conv(ds, "w_binormal_exb_drift", it)
        r["w"] = (w[0, sl, 0] if w.ndim == 3 else w[sl]) * np.ones(ny)
        r["nt"] = ds.variables[f"N{ion}"].shape[0]
    return r


def sonic_points(r, x, sign):
    """Interpolated values at crossings of M = sign inside the domain,
    at least two cells from either target"""
    m = r["M"]
    out = []
    for i in range(2, len(m) - 3):
        a, b = m[i] - sign, m[i + 1] - sign
        if a == 0 or a * b < 0:
            f = a / (a - b)
            out.append({key: float(x[key][i] + f * (x[key][i + 1] - x[key][i])) for key in x})
    return out


def analyse(r):
    m, n, v, w, p = r["m"], r["n"], r["v"], r["w"], r["p"]
    u = v + w
    c = np.sqrt(p / (m * n))
    M = u / c
    G = n * u
    Pi = m * n * v * u + p
    r["M"] = M

    res = {"run": r["run"], "ion": r["ion"], "outputs": r["nt"]}
    res["vE_theta"] = float(np.mean(w))  # w = v_E / Theta [m/s]
    res["gamma_mid"] = float(np.mean(w) / (2 * c[len(c) // 2]))
    res["gamma_lo"] = float(w[0] / (2 * c[0]))
    res["gamma_up"] = float(w[-1] / (2 * c[-1]))
    res["M_lo"] = float(M[0])
    res["M_up"] = float(M[-1])
    res["Te_lo"] = float(r["Te"][0])
    res["Te_up"] = float(r["Te"][-1])
    res["density_ratio"] = float(n[-1] / n[0])
    res["flux_ratio"] = float(G[-1] / abs(G[0]))

    # Momentum flux along the field line
    res["Pi_lo"] = float(Pi[0])
    res["Pi_up"] = float(Pi[-1])
    res["Pi_spread"] = float((Pi.max() - Pi.min()) / Pi.mean())
    res["momentum_factor"] = float(Pi[-1] / Pi[0])

    # Relation for the target fluxes, using the cells next to the targets
    m_lo, m_up = abs(M[0]), abs(M[-1])
    kinematic = (c[0] * (m_lo + 1 / m_lo) + w[0]) / (c[-1] * (m_up + 1 / m_up) - w[-1])
    res["kinematic_factor"] = float(kinematic)
    # With Pi constant (no neutrals, no viscosity) the flux ratio equals the
    # kinematic factor. In general flux ratio = momentum factor * kinematic
    # factor holds exactly, so the test is whether Pi_up = Pi_lo.
    res["relation"] = float(kinematic)
    res["sonic_relation"] = float((2 * c[0] + w[0]) / (2 * c[-1] - w[-1]))

    # Mach-number equation in the interior, with S = dGamma/ds
    s = r["s"]
    S = np.gradient(G, s)
    dlnc = np.gradient(np.log(c), s)
    dM = np.gradient(M, s)
    gam = w / (2 * c)
    lhs = (1 - M**2) * dM
    rhs = (S / G) * M * (M**2 + 1 - 2 * gam * M) + dlnc * M * (M**2 + 1)
    inner = slice(3, -3)
    keep = np.abs(G[inner]) > 0.05 * np.abs(G).max()  # Away from the zero-flux point
    scale = (np.abs(lhs) + np.abs(rhs))[inner][keep]
    err = np.abs(lhs - rhs)[inner][keep]
    res["mach_residual_median"] = float(np.median(err / scale))

    # Sonic points inside the domain and the transition criterion
    fields = {"s": s, "dlnc": dlnc, "S_over_G": S / G, "gamma": gam}
    res["sonic_upper"] = [
        {
            "distance_to_target": r["length"] - q["s"],
            "minus_dlnc_ds": -q["dlnc"],
            "criterion": (1 - q["gamma"]) * q["S_over_G"],
            "no_drift_criterion": q["S_over_G"],
            "gamma": q["gamma"],
        }
        for q in sonic_points(r, fields, +1.0)
    ]
    res["sonic_lower"] = [
        {
            "distance_to_target": q["s"],
            "dlnc_ds": q["dlnc"],
            "criterion": (1 + q["gamma"]) * abs(q["S_over_G"]),
            "no_drift_criterion": abs(q["S_over_G"]),
            "gamma": q["gamma"],
        }
        for q in sonic_points(r, fields, -1.0)
    ]
    return res


def report(res):
    print(f"\n{res['run']}  (ion {res['ion']}, {res['outputs']} outputs)")
    print(
        f"  w = v_E/Theta = {res['vE_theta'] / 1e3:.1f} km/s, gamma mid-point {res['gamma_mid']:.3f}, "
        f"lower {res['gamma_lo']:.3f}, upper {res['gamma_up']:.3f}"
    )
    print(
        f"  T_e lower / upper {res['Te_lo']:.1f} / {res['Te_up']:.1f} eV, "
        f"M lower {res['M_lo']:+.3f}, upper {res['M_up']:+.3f}"
    )
    print(
        f"  Pi varies by {100 * res['Pi_spread']:.1f}% along the field line; "
        f"Pi_up / Pi_lo = {res['momentum_factor']:.3f}"
    )
    print(
        f"  flux ratio {res['flux_ratio']:.3f}; relation with Pi constant {res['relation']:.3f} "
        f"(sonic form (2c_lo + w)/(2c_up - w) = {res['sonic_relation']:.3f}); "
        f"flux ratio / relation = Pi_up/Pi_lo"
    )
    print(f"  density ratio {res['density_ratio']:.3f}")
    print(f"  Mach equation (no neutral force): median residual {100 * res['mach_residual_median']:.3f}% of its terms")
    for q in res["sonic_upper"]:
        print(
            f"  sonic point M = +1, {q['distance_to_target']:.1f} m from the upper target: "
            f"-dln c/ds = {q['minus_dlnc_ds']:.4e}, (1 - gamma) S/Gamma = {q['criterion']:.4e} "
            f"(ratio {q['minus_dlnc_ds'] / q['criterion']:.3f}); S/Gamma = {q['no_drift_criterion']:.4e} /m"
        )
    for q in res["sonic_lower"]:
        print(
            f"  sonic point M = -1, {q['distance_to_target']:.1f} m from the lower target: "
            f"dln c/ds = {q['dlnc_ds']:.4e}, (1 + gamma) S/|Gamma| = {q['criterion']:.4e} "
            f"(ratio {q['dlnc_ds'] / q['criterion']:.3f})"
        )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--json", default=None, help="Write the results to this file")
    args = parser.parse_args()
    results = []
    for run in args.runs:
        res = analyse(load(run))
        report(res)
        results.append(res)
    if args.json:
        with open(args.json, "w") as f:
            json.dump(results, f, indent=1)


if __name__ == "__main__":
    main()
