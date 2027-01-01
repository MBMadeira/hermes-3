"""Helium beam profiles through the O-point of the W7-X island, standard configuration.

Flom et al., arXiv:2312.01240, Fig. 3 and Table 1, read from the figure. Error bars there: fit
of the line radiation and statistics of repeated measurements; systematic errors from the
atomic data (> 30%) are not included.

R_BEAM: r - r_sep [cm]. For each density: W7-X programs, line-averaged density [1e19 m^-3], heating
power [MW], and Te [eV] and n [1e18 m^-3] as (value, lower end, upper end of the error bar).
nan: not visible. In high density Te the bars overlap with those of 5e19 m^-3, so their upper ends
are uncertain by a few eV; density bars above 50 are cut by the axis of the figure (CUT). In low
density n they are no longer than the line is thick (+-0.15).
"""
import numpy as np

nan = np.nan
CUT = 50.0
R_BEAM = np.array([2.05, 2.34, 2.63, 2.93, 3.22, 3.51, 3.81, 4.10, 4.40, 4.69, 4.98, 5.28, 5.57, 5.87, 6.16, 6.46,
                   6.75, 7.05, 7.34, 7.63])
MEASURED = {
    "low": dict(
        programs="20230117.51-52", density=0.7, power=1.0,
        Te=np.array([
            [74, 68, 62, 57, 52.5, 48.5, 44, 40, 36, 32, 28, 25.3, 25, 26.7, 30, 35, 41, 45, 49, 52.5],
            [70.6, 63.8, 58.7, 54.8, 51.1, 46.7, 40.8, 37.3, 34.4, 30.3, 25.8, 23.5, 23.8, 26, 28.1, 32.7, 37.2, 42.1,
             46.2, 47.1],
            [79.5, 70.7, 62.9, 60.8, 55.2, 50.5, 44.5, 42.8, 38.2, 32.6, 29.1, 27.1, 25.5, 28.3, 32.7, 37.3, 43.8, 50.2,
             53.9, 55.6]]),
        n=np.array([
            [1.7, 1.65, 1.55, 1.5, 1.4, 1.3, 1.25, 1.2, 1.15, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.05, 1.0, 0.9, 0.8, 0.7],
            [1.4, 1.4, 1.4, 1.3, 1.1, 1.1, 1.0, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.7, 0.6, 0.5],
            [1.8, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3, 1.3, 1.2, 1.2, 1.3, 1.2, 1.3, 1.2, 1.3, 1.1, 1.1, 1.1, 0.9, 0.8]])),
    # Bars of Te at r - r_sep = 2.6 to 6.8 cm: partly hidden behind those of other densities, uncertain by 2 eV
    "medium": dict(
        programs="20230117.63-66", density=3.0, power=3.0,
        Te=np.array([
            [36, 33.5, 31.4, 29.5, 27.5, 25.6, 24.1, 22.6, 21.4, 20.7, 20, 20.3, 21.3, 22.9, 25, 27.3, 29.6, 30.6, 30.9, 30.6],
            [30, 31, 29.3, 27.6, 25.6, 23, 22.5, 20.8, 19.5, 19.2, 18.5, 18.5, 19.8, 22, 23.6, 25.7, 26.8, 29.4, 29.5, 28.8],
            [41.8, 36.6, 33.5, 31.9, 29.5, 28.5, 25.6, 25.2, 23.5, 22.4, 21.5, 23.3, 22.8, 27.9, 27.3, 30, 31, 34.2, 33.5,
             31.4]]),
        n=np.array([
            [10.5, 10.2, 9.9, 9.3, 8.8, 8.3, 7.7, 7.25, 7.05, 6.9, 7, 7, 7.15, 7.3, 7.5, 7.6, 7.85, 7.65, 7.4, 7.15],
            [7.6, 9.3, 7.6, 9.1, 7.7, 7, 5.9, 5.5, 6.1, 5.6, 5.9, 6, 6.9, 5.7, 7, 6.9, 7.6, 7.4, 7.3, 6.2],
            [12.6, 12.6, 10.8, 10.1, 10.6, 9.2, 9.5, 8.3, 7.2, 7.9, 8.6, 8, 7.8, 7.5, 8.2, 8.5, 8.6, 8.3, 8.2, 7.3]])),
    "high": dict(
        programs="20230117.69-70", density=6.0, power=4.0,
        Te=np.array([
            [29, 28, 27, 26, 24, 23, 21.5, 20.5, 19.5, 18.5, 17.3, 17, 16.5, 16.7, 16.8, 17, 17, 17.3, 17.6, 18],
            [nan, 20.6, 19.0, 20.2, 18.1, 22.0, 19.9, 11.1, 10.6, 12.9, 15.1, 14.1, 12.9, 14.0, 12.2, 10.6, 12.8, 14.4,
             14.5, 14.4],
            [nan, 33.0, 31.9, 32.0, 30.5, 26.9, 26.3, 24.3, 23.3, 20.8, 20.3, 20.9, 20.8, 20.4, 19.7, 19.5, 22.9, 22.4,
             20.6, 21.0]]),
        n=np.array([
            [49, 43, 38, 33, 29, 25.5, 23.5, 22, 21, 20.3, 19, 18, 17.2, 17, 16.8, 17.3, 18.2, 18.6, 18.8, 18.9],
            [35.7, 19.6, 16.0, 25.2, 22.3, 21.2, 15.7, 17.9, 16.2, 17.9, 17.7, 15.3, 13.3, 12.0, 11.2, 16.9, 13.9, 17.8,
             18.5, 16.1],
            [50, 50, 50, 37.7, 31.7, 29.1, 25.4, 28.0, 26.6, 21.3, 23.9, 18.8, 20.0, 21.0, 19.1, 21.9, 18.4, 20.4, 23.1,
             19.2]]))}


def label(density):
    """For the legend of a plot"""
    m = MEASURED[density]
    return f"helium beam, {m['programs']}\n({m['density']:g}e19 m$^{{-3}}$, {m['power']:g} MW)"


def errorbar(ax, density, quantity, **style):
    """Plot Te or n with error bars. An arrow: the bar continues beyond the axis of the figure"""
    v, low, high = MEASURED[density][quantity]
    e = np.nan_to_num(np.clip([v - low, high - v], 0, None))
    style = {**dict(fmt="o", ms=5, capsize=0, elinewidth=1.3, mec="w", mew=0.7, label=label(density)), **style}
    ax.errorbar(R_BEAM, v, yerr=e, lolims=False, **style)
    cut = high >= CUT if quantity == "n" else np.zeros(len(v), bool)
    if cut.any():
        ax.plot(R_BEAM[cut], high[cut], "^", ms=5, color=style.get("color"), lw=0)


def inside(density, quantity, model):
    """How many points of a model profile are inside the error bars, and how many bars there are"""
    _, low, high = MEASURED[density][quantity]
    ok = np.isfinite(low)
    open_end = (high >= CUT) & (quantity == "n")
    return int(((model >= low) & ((model <= high) | open_end))[ok].sum()), int(ok.sum())
