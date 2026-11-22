#!/usr/bin/env python3
"""Apply the synthetic CIS and Langmuir-probe diagnostics to Hermes-3 runs.

    python3 analyse_runs.py RUNS_DIR OUT_DIR

RUNS_DIR holds the runs listed in CASES (see README.md for how they were
made). Writes metrics.json, metrics.md and the figures to OUT_DIR.
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plotting as pl
import synthetic_cis as sc
from validate_analytic import get_samples

# group, run directory, label
CASES = (
    [("isothermal", "I_g025", "isothermal, γ = 0.25")]
    + [("pressure", f"P_vE{v}", f"v_E = {v} m/s") for v in [0, 33, 66, 99, 132, 165]]
    + [
        ("recycling, v_E = 0", f"R_vE0_R{r}", f"R = 0.{r[1:]}")
        for r in ["090", "095", "097", "098"]
    ]
    + [
        ("recycling, v_E = 6.6 m/s", f"R_vE6.6_R{r}", f"R = 0.{r[1:]}")
        for r in ["090", "095", "097", "098"]
    ]
    + [
        ("recycling, v_E = 66 m/s", f"R_vE66_R{r}", f"R = 0.{r[1:]}")
        for r in ["090", "095", "097", "098"]
    ]
    + [
        ("recycling, v_E from sheath φ", f"S_R{r}", f"R = 0.{r[1:]}")
        for r in ["090", "095", "097", "098"]
    ]
    + [
        ("R = 0.98, weak drift", f"R_vE{v}_R098", f"v_E = {v} m/s")
        for v in ["0.66", "2"]
    ]
)

# W7-X, Kriete et al. 2023 (OP1.2b, low iota, n_e <= 2e19 m^-3)
EXPERIMENT = {
    "lp_ratio_forward": 2 / 3,  # n_upper / n_lower, island SOL probes
    "lp_ratio_reverse": 2.0,
    "cis_mean_forward_kms": 7.0,
    "cis_mean_reverse_kms": -4.0,
    "vE_lp": (50, 80),  # from the divertor asymmetry, low density high power
    "vE_cis_min": 130,  # from the stagnation point at the X-point (gamma = 0.5)
}


def analyse_case(samples, prof):
    lp = sc.langmuir_and_flows(prof)
    out = {
        k: (float(v) if isinstance(v, (float, np.floating, int)) else v)
        for k, v in lp.items()
        if k not in ("stagnation", "vy_zero")
    }
    out["stagnation"] = [float(x) for x in lp["stagnation"]]
    out["vy_zero"] = [float(x) for x in lp["vy_zero"]]
    for field, p in [("reverse", prof), ("forward", prof.mirrored())]:
        for emission in ["uniform", "ne2"]:
            img = sc.synthesize(samples, p, emission=emission)
            m = sc.image_metrics(img)
            mp = sc.image_metrics(img, key="v_par_only")
            out[f"img_{field}_{emission}"] = m
            out[f"img_{field}_{emission}"]["binormal_shift"] = m["mean"] - mp["mean"]
    out["sol_frac_to_lower"] = sc.sol_fraction_metrics(samples, prof)[
        "frac_vpar_to_lower"
    ]
    out["rel_change"] = prof.meta.get("rel_change", float("nan"))
    return out


def main(runs, out):
    os.makedirs(out, exist_ok=True)
    geom = sc.IslandTorus()
    cam = sc.Camera()
    samples = get_samples(geom, cam, os.path.join(out, "samples.npz"))
    sx = (float(geom.sstar_xpoint.min()), float(geom.sstar_xpoint.max()))

    profiles, results = {}, {}
    for group, name, label in CASES:
        d = os.path.join(runs, name)
        if not os.path.exists(os.path.join(d, "BOUT.dmp.0.nc")):
            print("missing", name)
            continue
        try:
            p = sc.profile_from_hermes(d, label=label)
        except Exception as e:  # noqa: BLE001
            print("failed", name, e)
            continue
        profiles[name] = p
        r = analyse_case(samples, p)
        r.update(group=group, label=label)
        results[name] = r
        print(
            f"{name:14s} ratio {r['n_ratio']:6.2f}  Te lo/up {r['Te_lower']:6.1f}/{r['Te_upper']:5.1f}"
            f"  stag {r['ystag']:+.3f} {r['stag_note']:16s} vE true {r['vE_true']:5.1f}"
            f"  LP {r['vE_lp']:6.1f}  stag {r['vE_stag']:6.1f}"
            f"  CIS rev {r['img_reverse_uniform']['mean'] / 1e3:+6.1f} km/s"
            f" ({100 * r['img_reverse_uniform']['frac_majority']:.0f}%)"
            f"  fwd {r['img_forward_uniform']['mean'] / 1e3:+6.1f}  change {r['rel_change']:.1e}"
        )

    results["_geometry"] = {"sstar_xpoint": sx, "Lc_range": list(geom.Lc_range())}
    results["_experiment"] = EXPERIMENT
    with open(os.path.join(out, "metrics.json"), "w") as f:
        json.dump(results, f, indent=1)
    write_table(results, os.path.join(out, "metrics.md"))

    fig_tension(results, sx, os.path.join(out, "fig_tension.png"))
    fig_profiles(profiles, results, sx, os.path.join(out, "fig_profiles.png"))
    fig_images(
        geom,
        cam,
        samples,
        profiles,
        os.path.join(out, "fig_images_pressure.png"),
        [
            ("P_vE0", "reverse"),
            ("P_vE66", "reverse"),
            ("P_vE99", "reverse"),
            ("P_vE99", "forward"),
        ],
        "Evolving pressure, no neutrals (sheath-limited, T_e ≈ 75 eV)",
    )
    fig_images(
        geom,
        cam,
        samples,
        profiles,
        os.path.join(out, "fig_images_sheath_scan.png"),
        [
            ("S_R090", "reverse"),
            ("S_R095", "reverse"),
            ("S_R097", "reverse"),
            ("S_R098", "reverse"),
        ],
        "v_E from the sheath potential, recycling scan (reverse field)",
        per_panel=True,
    )
    fig_images(
        geom,
        cam,
        samples,
        profiles,
        os.path.join(out, "fig_images_constant66.png"),
        [
            ("R_vE6.6_R090", "reverse"),
            ("R_vE6.6_R095", "reverse"),
            ("R_vE6.6_R097", "reverse"),
            ("R_vE6.6_R098", "reverse"),
        ],
        "Constant v_E = 6.6 m/s with recycling (reverse field)",
        per_panel=True,
    )
    fig_images(
        geom,
        cam,
        samples,
        profiles,
        os.path.join(out, "fig_images_weak_drift_R098.png"),
        [
            ("R_vE0_R098", "reverse", "uniform", "v_E = 0"),
            ("R_vE0.66_R098", "reverse", "uniform", "v_E = 0.66 m/s"),
            ("R_vE2_R098", "reverse", "uniform", "v_E = 2 m/s"),
            ("R_vE6.6_R098", "reverse", "uniform", "v_E = 6.6 m/s"),
        ],
        "R = 0.98 (T_e,target ≈ 8–12 eV) with weak drifts (reverse field)",
        per_panel=True,
    )
    fig_images(
        geom,
        cam,
        samples,
        profiles,
        os.path.join(out, "fig_images_emission.png"),
        [
            ("P_vE99", "reverse", "uniform"),
            ("P_vE99", "reverse", "ne2"),
            ("S_R098", "reverse", "uniform", "sheath φ, R = 0.98"),
            ("S_R098", "reverse", "ne2", "sheath φ, R = 0.98"),
        ],
        "Sensitivity to the C III emission distribution: uniform (Kriete) vs ε ∝ n_e²",
        per_panel=True,
    )
    fig_scan(results, os.path.join(out, "fig_scan.png"))


def write_table(results, path):
    rows = [
        (
            "| Run | n_up/n_lo | T_e lo/up [eV] | stagnation s* | true v_E | v_E from LP | v_E from stagnation | "
            "CIS mean rev / fwd [km/s] | one-sign pixels rev |"
        ),
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for name, r in results.items():
        if name.startswith("_"):
            continue
        st = f"{r['ystag']:+.3f}" + (
            " (none)" if r["stag_note"].startswith("none") else ""
        )
        rows.append(
            f"| {r['group']}: {r['label']} | {r['n_ratio']:.2f} | {r['Te_lower']:.1f} / {r['Te_upper']:.1f} | {st} | "
            f"{r['vE_true']:.1f} | {r['vE_lp']:.1f} | {r['vE_stag']:.1f} | "
            f"{r['img_reverse_uniform']['mean'] / 1e3:+.1f} / {r['img_forward_uniform']['mean'] / 1e3:+.1f} | "
            f"{100 * r['img_reverse_uniform']['frac_majority']:.0f}% |"
        )
    with open(path, "w") as f:
        f.write("\n".join(rows) + "\n")


GROUP_STYLE = {
    "isothermal": (pl.SERIES[6], "D"),
    "pressure": (pl.SERIES[0], "o"),
    "recycling, v_E = 0": (pl.MUTED, "v"),
    "recycling, v_E = 6.6 m/s": (pl.SERIES[2], "^"),
    "recycling, v_E = 66 m/s": (pl.SERIES[1], "s"),
    "recycling, v_E from sheath φ": (pl.SERIES[3], "P"),
    "R = 0.98, weak drift": (pl.SERIES[4], "X"),
}


def fig_tension(results, sx, path):
    """Target density ratio (LP) against stagnation point (CIS)."""
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    g = np.linspace(0, 0.5, 200)
    ratio = (1 + g) / (1 - g)
    ax.plot(
        ratio,
        3 * g - 4 * g**3,
        color=pl.INK,
        lw=1.5,
        label="Kriete isothermal, source up to the targets",
    )
    for xs, ls in [(sx[0], ":"), (sx[1], "--")]:
        ax.plot(
            ratio,
            xs * (3 * g - 4 * g**3),
            color=pl.INK,
            lw=1,
            ls=ls,
            label=f"Kriete, source-free legs, X-point at s* = {xs:.2f}",
        )
    ax.axhspan(sx[0], sx[1], color="#e3e1db", zorder=0)
    ax.text(
        57,
        (sx[0] + sx[1]) / 2,
        "s* of the X-points\nin the model island",
        fontsize=7,
        color=pl.INK,
        va="center",
        ha="right",
    )
    ax.add_patch(
        plt.Rectangle(
            (1.5, sx[0]),
            0.5,
            1.0 - sx[0],
            fill=False,
            ec=pl.SERIES[7],
            lw=1.5,
            ls="-",
            zorder=3,
        )
    )
    ax.text(
        1.52,
        1.02,
        "W7-X low density:\nLP ratio 1.5–2, stagnation\nat/near the X-point",
        fontsize=7,
        color=pl.INK,
        va="bottom",
    )
    seen = set()
    for name, r in results.items():
        if name.startswith("_") or r["n_ratio"] < 1.0:
            continue
        c, mk = GROUP_STYLE[r["group"]]
        y = r["ystag"]
        ax.plot(
            r["n_ratio"],
            y,
            mk,
            color=c,
            ms=7,
            mec="#fcfcfb",
            mew=1,
            label=r["group"] if r["group"] not in seen else None,
            zorder=4,
        )
        seen.add(r["group"])
    ax.set_xscale("log")
    ax.set_xlim(0.95, 60)
    ax.set_ylim(-0.05, 1.12)
    ax.set_xticks([1, 1.5, 2, 3, 5, 10, 20, 50])
    ax.set_xticklabels(["1", "1.5", "2", "3", "5", "10", "20", "50"])
    ax.set_xlabel(
        "target density ratio n_up / n_lo (synthetic Langmuir probes)", fontsize=8
    )
    ax.set_ylabel("stagnation point s* (v∥ = 0); 1 = no stagnation point", fontsize=8)
    pl.style(ax)
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    fig.savefig(path, dpi=150, bbox_inches="tight")


def fig_profiles(profiles, results, sx, path):
    groups = [
        ("pressure", "Evolving pressure (H)"),
        ("recycling, v_E = 66 m/s", "Recycling, constant v_E = 66 m/s (D)"),
        ("recycling, v_E from sheath φ", "Recycling, v_E from sheath potential (D)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=False)
    for ax, (grp, title) in zip(axes, groups):
        names = [
            n for n, r in results.items() if not n.startswith("_") and r["group"] == grp
        ]
        for i, n in enumerate(names):
            p = profiles[n]
            ax.plot(
                p.sstar,
                p.vpar / 1e3,
                color=pl.SERIES[i % 8],
                lw=2,
                label=results[n]["label"],
            )
        ax.axhline(0, color=pl.MUTED, lw=0.8)
        ax.axvspan(sx[0], sx[1], color="#e3e1db", zorder=0)
        ax.axvspan(-sx[1], -sx[0], color="#e3e1db", zorder=0)
        ax.set_title(title, fontsize=9, color=pl.INK)
        ax.set_xlabel("s* (−1 lower target, +1 upper target)", fontsize=8)
        ax.set_ylabel("v∥ [km/s] (+ towards upper target)", fontsize=8)
        pl.style(ax)
        ax.legend(fontsize=7, frameon=False)
    fig.text(
        0.5,
        -0.03,
        "Gray bands: s* of the X-points in the model island geometry. "
        "Runs as made (drift towards the upper target = reversed field).",
        ha="center",
        fontsize=8,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")


def nice_ceiling(x):
    for v in [2, 5, 10, 20, 30, 50, 75, 100, 150, 200, 300]:
        if x <= v:
            return v
    return x


def fig_images(geom, cam, samples, profiles, path, panels, title, per_panel=False):
    """panels: list of (run name, 'reverse'|'forward', emission model)."""
    from dataclasses import replace

    panels = [p if len(p) >= 3 else (*p, "uniform") for p in panels]
    panels = [p for p in panels if p[0] in profiles]
    if not panels:
        return
    profs = [
        profiles[p[0]] if p[1] == "reverse" else profiles[p[0]].mirrored()
        for p in panels
    ]
    profs = [
        replace(pr, label=p[3]) if len(p) == 4 else pr for pr, p in zip(profs, panels)
    ]
    panels = [p[:3] for p in panels]
    imgs = [
        sc.synthesize(samples, p, emission=e) for p, (_, _, e) in zip(profs, panels)
    ]
    k = len(panels)
    fig, axes = plt.subplots(
        2,
        k,
        figsize=(3.7 * k, 7.0 if per_panel else 6.6),
        gridspec_kw={"height_ratios": [1, 1.7]},
    )
    axes = np.atleast_2d(axes).reshape(2, k)
    vcommon = nice_ceiling(max(np.max(np.abs(p.vpar)) for p in profs) / 1e3)
    for j, ((n, f, e), p, img) in enumerate(zip(panels, profs, imgs)):
        if per_panel:
            I = img["intensity"]
            vals = np.abs(img["v"][I > 0.05 * np.nanmax(I)]) / 1e3
            vmax = nice_ceiling(np.percentile(vals, 98))
        else:
            vmax = vcommon
        im = pl.island_plane(axes[0, j], geom, p, vmax)
        imc = pl.camera_image(axes[1, j], img, cam, geom, samples, vmax)
        m = sc.image_metrics(img)
        lp = sc.langmuir_and_flows(p)
        extra = "" if e == "uniform" else ", ε ∝ n_e²"
        axes[0, j].set_title(
            f"{p.label}, {f} field{extra}\nLP n_up/n_lo = {lp['n_ratio']:.2f}",
            fontsize=8.5,
            color=pl.INK,
        )
        axes[1, j].text(
            0.03,
            0.02,
            f"mean {m['mean'] / 1e3:+.1f} km/s\n"
            f"{100 * m['frac_majority']:.0f}% of pixels one sign",
            transform=axes[1, j].transAxes,
            fontsize=8,
            color=pl.INK,
        )
        if per_panel:
            cb = fig.colorbar(
                imc, ax=axes[:, j], orientation="horizontal", fraction=0.04, pad=0.03
            )
            cb.set_label("km/s", fontsize=7)
            cb.ax.tick_params(labelsize=7)
    if not per_panel:
        cb = fig.colorbar(im, ax=axes, shrink=0.6, pad=0.02)
        cb.set_label(
            "v∥ (top) / line-integrated CIS velocity (bottom) [km/s]\n"
            "red: counter-clockwise",
            fontsize=8,
        )
    fig.suptitle(
        title
        + "\ndashed: v∥ = 0, ○ O-point, × X-points; camera: O (solid) and X (dotted) lines"
        + ("; colour scale per panel" if per_panel else ""),
        fontsize=9,
        color=pl.INK,
    )
    fig.savefig(path, dpi=150, bbox_inches="tight")


def fig_scan(results, path):
    """Asymmetry and flow pattern along the recycling scans."""
    groups = [
        "recycling, v_E = 66 m/s",
        "recycling, v_E from sheath φ",
        "recycling, v_E = 6.6 m/s",
        "recycling, v_E = 0",
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.5))
    for grp in groups:
        names = [
            n for n, r in results.items() if not n.startswith("_") and r["group"] == grp
        ]
        if not names:
            continue
        R = [float(results[n]["label"].split("=")[1]) for n in names]
        c, mk = GROUP_STYLE[grp]
        axes[0].plot(
            R,
            [results[n]["n_ratio"] for n in names],
            marker=mk,
            color=c,
            lw=2,
            ms=6,
            label=grp,
        )
        axes[1].plot(
            R,
            [100 * results[n]["img_reverse_uniform"]["frac_majority"] for n in names],
            marker=mk,
            color=c,
            lw=2,
            ms=6,
            label=grp,
        )
        axes[2].plot(
            R,
            [results[n]["img_reverse_uniform"]["mean"] / 1e3 for n in names],
            marker=mk,
            color=c,
            lw=2,
            ms=6,
            label=grp,
        )
    axes[0].set_yscale("log")
    axes[0].set_yticks([1, 2, 5, 10, 20, 50])
    axes[0].set_yticklabels(["1", "2", "5", "10", "20", "50"])
    axes[0].minorticks_off()
    axes[0].axhspan(1.5, 2.0, color="#f4d3cf", zorder=0)
    axes[0].set_ylabel("n_up / n_lo (synthetic LP)", fontsize=8)
    axes[1].set_ylabel("CIS pixels with the majority sign [%]", fontsize=8)
    axes[1].axhline(50, color=pl.MUTED, lw=0.8, ls=":")
    axes[2].set_ylabel("mean CIS velocity, reverse field [km/s]", fontsize=8)
    axes[2].axhspan(-4.5, -3.5, color="#f4d3cf", zorder=0)
    axes[2].axhline(0, color=pl.MUTED, lw=0.8)
    for ax in axes:
        ax.set_xlabel(
            "recycling coefficient R (higher = colder, denser targets)", fontsize=8
        )
        pl.style(ax)
    axes[0].legend(fontsize=7, frameon=False)
    fig.text(
        0.5,
        -0.03,
        "Shaded: W7-X low density (LP ratio 1.5–2; CIS mean −4 km/s in reverse field).",
        ha="center",
        fontsize=8,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
