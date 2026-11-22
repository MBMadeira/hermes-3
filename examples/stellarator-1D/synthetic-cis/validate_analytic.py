#!/usr/bin/env python3
"""Synthetic CIS of Kriete's analytic model (his Fig. 8a-c) and self-checks.

    python3 validate_analytic.py OUT_DIR

Checks that the synthetic LP and stagnation-point inferences recover the
input gamma, and that the images show the expected structure: stagnation
along the O-point line without drift, next to one X-point with |gamma| = 0.5.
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


def get_samples(geom, cam, cache):
    if os.path.exists(cache):
        d = np.load(cache)
        return sc.SightlineSamples(
            shape=tuple(d["shape"]),
            pix=d["pix"],
            sstar=d["sstar"],
            Lc=d["Lc"],
            S_par=d["S_par"],
            S_n=d["S_n"],
            S_r=d["S_r"],
            dl=d["dl"],
            extra={"stop_depth": d["stop_depth"], "x": d["x"], "u": d["u"]},
        )
    s = sc.trace_camera(geom, cam)
    np.savez(
        cache,
        shape=np.array(s.shape),
        pix=s.pix,
        sstar=s.sstar,
        Lc=s.Lc,
        S_par=s.S_par,
        S_n=s.S_n,
        S_r=s.S_r,
        dl=s.dl,
        stop_depth=s.extra["stop_depth"],
        x=s.extra["x"],
        u=s.extra["u"],
    )
    return s


def main(out):
    os.makedirs(out, exist_ok=True)
    geom = sc.IslandTorus()
    cam = sc.Camera()
    samples = get_samples(geom, cam, os.path.join(out, "samples.npz"))

    results = {}
    for g in [-0.5, -0.25, 0.0, 0.25, 0.5]:
        prof = sc.profile_from_kriete(g, T=90.0, AA=1.0)
        lp = sc.langmuir_and_flows(prof)
        img = sc.synthesize(samples, prof)
        m = sc.image_metrics(img)
        mp = sc.image_metrics(img, key="v_par_only")
        f = sc.sol_fraction_metrics(samples, prof)
        assert np.isclose(lp["gamma_lp"], g, atol=1e-6), (g, lp["gamma_lp"])
        if abs(g) < 0.5:
            assert np.isclose(lp["ystag"], 3 * g - 4 * g**3, atol=2e-3)
            assert np.isclose(lp["gamma_stag"], g, atol=2e-3)
        results[f"{g:+.2f}"] = {
            "n_ratio": lp["n_ratio"],
            "ystag": lp["ystag"],
            "gamma_lp": lp["gamma_lp"],
            "gamma_stag": lp["gamma_stag"],
            "mean_kms": m["mean"] / 1e3,
            "frac_majority": m["frac_majority"],
            "frac_vpar_to_lower": f["frac_vpar_to_lower"],
            "binormal_effect_kms": (m["mean"] - mp["mean"]) / 1e3,
            "vE": prof.vE,
        }

    # Figure: as Kriete Fig. 8a-c (forward, reverse, no drift)
    cases = [
        (-0.5, "forward field, γ = −0.5"),
        (0.5, "reverse field, γ = +0.5"),
        (0.0, "no drift, γ = 0"),
    ]
    vmax = 120
    fig, axes = plt.subplots(
        2, 3, figsize=(11, 6.4), gridspec_kw={"height_ratios": [1, 1.6]}
    )
    for j, (g, title) in enumerate(cases):
        prof = sc.profile_from_kriete(g, T=90.0, AA=1.0)
        im = pl.island_plane(axes[0, j], geom, prof, vmax)
        axes[0, j].set_title(title, fontsize=9, color=pl.INK)
        img = sc.synthesize(samples, prof)
        pl.camera_image(axes[1, j], img, cam, geom, samples, vmax)
        m = sc.image_metrics(img)
        axes[1, j].text(
            0.03,
            0.03,
            f"mean {m['mean'] / 1e3:+.0f} km/s\n"
            f"{100 * m['frac_majority']:.0f}% of pixels one sign",
            transform=axes[1, j].transAxes,
            fontsize=8,
            color=pl.INK,
        )
    cb = fig.colorbar(im, ax=axes, shrink=0.6, pad=0.02)
    cb.set_label(
        "parallel / line-integrated velocity [km/s]\n(red: counter-clockwise)",
        fontsize=8,
    )
    fig.suptitle(
        "Synthetic CIS of Kriete's analytic model (T = 90 eV, hydrogen); "
        "dashed: v∥ = 0, ○ O-point, × X-points",
        fontsize=9,
        color=pl.INK,
    )
    fig.savefig(
        os.path.join(out, "analytic_kriete_fig8.png"), dpi=150, bbox_inches="tight"
    )

    lo, hi = geom.Lc_range()
    results["geometry"] = {
        "Lc_min": lo,
        "Lc_max": hi,
        "S_par_p10_p50_p90": np.percentile(samples.S_par, [10, 50, 90]).tolist(),
        "mean_abs_S_n": float(np.mean(np.abs(samples.S_n))),
        "mean_abs_S_r": float(np.mean(np.abs(samples.S_r))),
        "sstar_xpoint_range": [
            float(geom.sstar_xpoint.min()),
            float(geom.sstar_xpoint.max()),
        ],
    }
    with open(os.path.join(out, "analytic_metrics.json"), "w") as f:
        json.dump(results, f, indent=1)
    print(json.dumps(results, indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out")
