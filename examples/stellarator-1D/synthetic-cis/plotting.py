"""Plotting helpers for the synthetic CIS diagnostic."""

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

# Diverging blue <-> red with a neutral gray midpoint (red = positive =
# counter-clockwise, as in Kriete et al. 2023)
DIVERGING = LinearSegmentedColormap.from_list(
    "flow",
    ["#0d366b", "#2a78d6", "#9ec5f4", "#f0efec", "#f2b1ab", "#e34948", "#8a1c1b"],
)
DIVERGING.set_bad("#fcfcfb")
SERIES = [
    "#2a78d6",
    "#eb6834",
    "#1baf7a",
    "#eda100",
    "#e87ba4",
    "#008300",
    "#6250d6",
    "#e34948",
]
INK = "#2b2b29"
MUTED = "#8a8985"


def style(ax):
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=INK, labelsize=8)


def island_plane(ax, geom, prof, vmax, scale=1e-3, nu=361, nx=121, cmap=DIVERGING):
    """v_par(s*) on one island cross-section (helical frame)."""
    u = np.linspace(-np.pi, np.pi, nu)
    x = np.linspace(-0.6 * geom.W, 0.6 * geom.W, nx)
    U, Xg = np.meshgrid(u, x)
    c = geom.coords(geom.point(Xg, U, 0.0))
    v = np.where(c["sol"], prof.interp("vpar", c["sstar"]), np.nan) * scale
    arc = geom.rs * u / geom.m
    im = ax.pcolormesh(
        arc,
        x * 100,
        v,
        cmap=cmap,
        vmin=-vmax,
        vmax=vmax,
        shading="auto",
        rasterized=True,
    )
    Om = 8 * Xg**2 / geom.W**2 - np.cos(U)
    ax.contour(arc, x * 100, Om, levels=[1.0], colors=MUTED, linewidths=0.8)
    ax.contour(
        arc,
        x * 100,
        np.where(c["sol"], prof.interp("vpar", c["sstar"]), np.nan),
        levels=[0.0],
        colors=INK,
        linewidths=1.0,
        linestyles="--",
    )
    ax.axhline(geom.xt * 100, color=INK, lw=2.5)
    ax.plot([0], [0], "o", ms=4, color=INK)
    ax.plot(
        geom.rs * np.pi / geom.m * np.array([-1, 1]),
        [0, 0],
        "x",
        ms=6,
        color=INK,
        mew=1.5,
    )
    ax.text(
        0.98,
        0.97,
        "upper target",
        ha="right",
        va="top",
        transform=ax.transAxes,
        fontsize=7,
        color=INK,
    )
    ax.text(
        0.02,
        0.97,
        "lower target",
        ha="left",
        va="top",
        transform=ax.transAxes,
        fontsize=7,
        color=INK,
    )
    ax.set_xlabel("island-poloidal distance [m]", fontsize=8, color=INK)
    ax.set_ylabel("x = r − r_s [cm]", fontsize=8, color=INK)
    style(ax)
    return im


def camera_image(
    ax,
    img,
    cam,
    geom,
    samples,
    vmax,
    key="v",
    scale=1e-3,
    overlay=True,
    cmap=DIVERGING,
    threshold=0.05,
):
    I = img["intensity"]
    v = np.where(I > threshold * np.nanmax(I), img[key], np.nan) * scale
    im = ax.imshow(
        v,
        cmap=cmap,
        vmin=-vmax,
        vmax=vmax,
        extent=cam.extent,
        origin="upper",
        interpolation="nearest",
    )
    if overlay:
        stop = samples.extra["stop_depth"]
        ny, nx = stop.shape
        phic = np.arctan2(cam.position[1], cam.position[0])
        phi = np.linspace(phic - 0.2, phic + 1.4, 1600)
        for kind, u0, ls in [("O", 0.0, "-"), ("X", np.pi, ":")]:
            for j in range(geom.m):
                u = u0 + 2 * np.pi * j
                P = geom.point(np.zeros_like(phi), np.full_like(phi, u), phi)
                a, b, depth = cam.project(P)
                ix = np.round(
                    (a - cam.extent[0]) / (cam.extent[1] - cam.extent[0]) * (nx - 1)
                ).astype(int)
                iy = np.round(
                    (cam.extent[3] - b) / (cam.extent[3] - cam.extent[2]) * (ny - 1)
                ).astype(int)
                ok = (depth > 0) & (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
                vis = np.zeros_like(ok)
                vis[ok] = depth[ok] < stop[iy[ok], ix[ok]]
                a = np.where(vis, a, np.nan)
                ax.plot(a, np.where(vis, b, np.nan), ls, color=INK, lw=0.7, alpha=0.8)
    ax.set_xlim(cam.extent[0], cam.extent[1])
    ax.set_ylim(cam.extent[2], cam.extent[3])
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(MUTED)
    return im
