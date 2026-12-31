"""Electron cooling rate of carbon that is lost before it reaches ionisation equilibrium.

    python3 carbon_rate.py ntau [ne]       prints the table for ntau [s m^-3], ne [m^-3]

Steady state of the six ionisation stages with ADAS 96 rates (json_database): atoms enter,
and every ion is lost after a time tau. Radiation plus ionisation energy, per electron and
per carbon ion. For ntau above about 1e18 s m^-3 it is the equilibrium value. In an island
of W7-X, tau is a few milliseconds: ntau of about 2e15 at 1e18 m^-3, 5e16 at 2e19 m^-3. At 2e15 and
25 to 75 eV the rate is 10 to 20 times that of fixed_fraction_carbon.
"""
import json, os, sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

database = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../json_database")
IONISATION = np.array([11.26, 24.38, 47.89, 64.49, 392.1, 490.0])  # [eV]
RANGE, POINTS = (1.0, 1000.0), 31


def adas(name):
    with open(f"{database}/{name}96_c.json") as f:
        d = json.load(f)
    axes = (np.arange(6), np.array(d["log_temperature"]), np.array(d["log_density"]))
    f = RegularGridInterpolator(axes, np.array(d["log_coeff"]), bounds_error=False, fill_value=None)
    return lambda T, n: 10 ** f(np.c_[np.arange(6), np.full(6, np.log10(T)), np.full(6, np.log10(n))])


def cooling(ntau, ne=1e18, temperatures=np.geomspace(*RANGE, POINTS)):
    """[W m^3] at the given temperatures [eV]"""
    rates = [adas(k) for k in ("scd", "acd", "plt", "prb")]
    result = []
    for T in temperatures:
        S, A, line, recombination = (f(T, ne) for f in rates)
        M = np.diag(np.r_[-S, 0]) + np.diag(S, -1) + np.diag(A, 1) - np.diag(np.r_[0, A])
        M[range(1, 7), range(1, 7)] -= 1 / ntau
        n = np.linalg.solve(M, -np.eye(7)[0])
        n /= n[1:].sum()
        result.append((n[:6] * line + n[1:] * recombination
                       + 1.602e-19 * IONISATION * (n[:6] * S - n[1:] * A)).sum())
    return np.array(result)


if __name__ == "__main__":
    T = np.geomspace(*RANGE, POINTS)
    for row in zip(T, cooling(float(sys.argv[1]), *map(float, sys.argv[2:]), T) if len(sys.argv) > 2
                   else cooling(float(sys.argv[1]), temperatures=T)):
        print("%8.1f eV  %.2e W m^3" % row)
