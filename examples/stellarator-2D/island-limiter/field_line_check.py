"""The closure of include/field_line_targets.hxx against solutions along a field line.

    python3 field_line_check.py

A line of length L between two targets, symmetric: heat and a fraction f of the particles come in evenly along it,
the rest of the particles are ionised within 1 m of the target at a cost of 30 eV each. Constant total pressure,
sound speed at the target, Spitzer conduction, Ti = Te, no current. The profiles are integrated from the target; the
closure then gets their averages, as the 2D model does, and has to give back the temperature at the target, the flux
and the average potential. The last column is 2.8 Te, the potential of a sheath at the average temperature.
"""
import numpy as np
from scipy.optimize import brentq

qe, mi, me, KAPPA = 1.602e-19, 2.014 * 1.6605e-27, 9.109e-31, 2000.0
COST, NEAR = 30.0, 1.0
FLOATING = np.log(np.sqrt(mi / me / (4 * np.pi)))  # Sheath potential / Te without current


def sound(T):
    return np.sqrt(2 * T * qe / mi)


def line(Tt, flux, f, L, cells=20000):
    """Averages of n, T and phi (relative to the edge of the sheath), and the ionisation per volume"""
    s = np.linspace(0, L / 2, cells + 1)
    near = (np.exp((s - L / 2) / NEAR) - np.exp(-L / 2 / NEAR)) / (1 - np.exp(-L / 2 / NEAR))
    gamma = flux * (f * 2 * s / L + (1 - f) * near)
    pressure = 4 * flux / sound(Tt) * Tt  # Static and dynamic
    ionising = (1 - f) * flux * COST
    heat = ((2 + FLOATING + 3.5) * Tt * flux + ionising) * 2 * s / L - ionising * near

    def mach(i, t):
        a = np.minimum(gamma[i] * 2 * t / (pressure * sound(t)), 0.5)
        return (1 - np.sqrt(1 - 4 * a * a)) / np.maximum(2 * a, 1e-30)

    def slope(i, t):
        return -(heat[i] - (5 + mach(i, t) ** 2) * gamma[i] * t) * qe / (KAPPA * t**2.5)

    T = np.empty(cells + 1)
    T[-1] = Tt
    for i in range(cells, 0, -1):
        k = slope(i, T[i])
        T[i - 1] = T[i] - s[1] / 2 * (k + slope(i - 1, T[i] - s[1] * k))
    p = pressure / (1 + mach(np.arange(cells + 1), T) ** 2) / 2
    n = p / T
    phi = np.r_[0, np.cumsum(np.diff(p) * (1 / n[1:] + 1 / n[:-1]) / 2 + 0.71 * np.diff(T))]
    average = lambda q: np.trapezoid(q, s) / (L / 2)
    return average(n), average(p) / average(n), average(phi - phi[-1]) + FLOATING * Tt, ionising / COST / (L / 2)


def closure(n, T, ionised, L):
    """Temperature at the target, flux and potential, for Ti = Te and without current or secondary electrons"""

    def at(x):
        t = x * T
        flux = n * sound(T) / 2 / np.sqrt(x) * (1 - np.exp(-t / 0.8)) ** 2.1
        f = max(1 - ionised * L / 2 / flux, 0)
        flux *= 1 + 0.12 * f * f
        needed = (5.5 + FLOATING) * t * flux + ionised * COST * L / 2
        convection = 5 * f * flux * T * (7 + 2 * x**2.5) / 9
        conduction = 4 / 7 * KAPPA / qe * T**3.5 * (1 - x**3.5) / L * (3.1 + 3 * (1 - x))
        return needed - convection - conduction, flux, 0.71 * (T - t) + (0.69 - 0.12 * f * f) * t + FLOATING * t

    x = np.linspace(1, 0.05, 96)
    k = np.argmax([at(q)[0] < 0 for q in x])  # The highest temperature that fits
    x = brentq(lambda q: at(q)[0], x[k], x[k - 1])
    return x * T, *at(x)[1:]


if __name__ == "__main__":
    print("  L    f |  <n>      <T> | T target, closure | flux ratio | <phi>, closure, 2.8 <T>")
    for L in (30, 100):
        for f in (1.0, 0.7, 0.3):
            for Tt, flux in ((50, 3e22), (20, 3e22), (20, 3e23), (10, 1e23), (10, 3e23), (5, 1e23)):
                n, T, phi, S = line(Tt, flux, f, L)
                t, g, p = closure(n, T, S, L)
                print(f"{L:4d} {f:4.1f} | {n:.1e} {T:5.1f} | {Tt:5.1f} {t:5.1f} | {g / flux:5.2f} | {phi:6.1f} {p:6.1f} {FLOATING * T:6.1f}")
