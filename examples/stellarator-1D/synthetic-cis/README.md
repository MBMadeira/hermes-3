# Synthetic CIS and Langmuir probes for the 1D island SOL

A forward model of the coherence imaging spectroscopy (CIS) flow measurement
used by Kriete et al., Nucl. Fusion 63 (2023) 026022 (section 3), together
with synthetic divertor Langmuir probes, applied to the Hermes-3 runs of
`../kriete-exb-drift*`.

## The forward model

Each CIS pixel measures the emission-weighted C2+ velocity along its sightline
(Kriete eqs. 1–3):

    v_CIS = ∫ ε (v∥ S∥ + v_r S_r + v_n S_n) dℓ / ∫ ε dℓ,   S = (unit vector)·ℓ̂

Each sightline point is mapped onto the 1D run through its connection lengths
to the two targets, s* = (L_c,− − L_c,+)/(L_c,− + L_c,+) ∈ [−1, 1] (Kriete:
z = (L_c,− − L_c,+)/2; here normalised so one run applies to every flux tube).
Points outside the island SOL are dropped (Kriete: L_c < 365 m). As in the
paper, C2+ is taken as a proxy for the main ions. The binormal E×B term v_E S_n
is included (Kriete neglected it): it changes the image mean by ~2 m/s.

Emission: `uniform` in the island SOL (Kriete's assumption) or `ne2`
(ε ∝ n_e², fixed carbon concentration and C2+ fraction).

Synthetic Langmuir probes: n, T_e and particle flux at both targets, with
Kriete's two inferences of the drift: from the density ratio,
γ = (n_up/n_lo − 1)/(n_up/n_lo + 1) (eq. 13), and from the stagnation point,
s*_stag = 3γ − 4γ³ (eq. 11), with v_E = 2 c_s Θ γ and c_s from the mean target
T_e (T_i = T_e), i.e. what probes would give.

## Geometry

The W7-X geometry (field-line tracing in the vacuum field, CIS calibration) is
not available here, so `IslandTorus` is a model: a circular torus (R₀ = 5.5 m,
r_s = 0.58 m) with a 6/5 island chain (width 16 cm), helically continuous
targets cutting each island on its outer side (as in Kriete's 1D model), and a
tangential pinhole camera looking counter-clockwise (`Camera`). Island-SOL
connection lengths are 330–780 m (W7-X: 450–1700 m); S∥ is 0.77–0.99 (10–90%),
⟨|S_n|⟩ = 0.26, ⟨|S_r|⟩ = 0.24 (Kriete: S∥ > 0.9, 0.15, 0.2). The X-points of
the model island are at s* = ±(0.50–0.83), depending on the flux surface.

Two things are conventions, not results: the overall sign (lower → upper
target is counter-clockwise), and the image itself. A no-drift image is not
zero-mean in this view (−5 km/s at 75 eV), so forward/reverse magnitudes
differ by geometry alone.

Real geometry can be used instead: give per-pixel samples of L_c,+, L_c,−,
S∥ (b oriented towards the upper target), S_n and dℓ to
`SightlineSamples.from_connection_lengths`, then call `synthesize`.

## Files

| File | Purpose |
| --- | --- |
| `synthetic_cis.py` | Profiles (Hermes-3 or Kriete analytic), geometry, camera, forward model, LP and stagnation diagnostics |
| `plotting.py` | Island cross-section and camera images |
| `validate_analytic.py OUT` | Kriete's analytic model through the diagnostic (his Fig. 8a–c); checks that γ is recovered |
| `analyse_runs.py RUNS OUT` | All runs: `metrics.json`, `metrics.md`, figures |

## Runs

Made with the inputs in `../kriete-exb-drift*` (ny = 200), on one processor:

- `I_g025`: `../kriete-exb-drift`, isothermal, γ = 0.25.
- `P_vE{0,33,66,99,132,165}`: `../kriete-exb-drift-pressure` with `drift:vE=...`.
- `R_vE{0,6.6,66}_R{090,095,097,098}`: `../kriete-exb-drift-recycling`,
  each R restarted from the previous; CVODE, except Newton (`beuler`, settings
  in that README, plus `input:error_on_unused_options=false`) for R ≥ 0.97 at
  v_E = 0 and 6.6.
- `S_R{090,...}`: as R, with `binormal_exb_drift:vE_mode=sheath`,
  `potential_decay_length=1.439`, from `R_vE66_R090`; Newton from R = 0.95.
- `R_vE{0.66,2}_R098`: Newton, restarted from `R_vE0_R098`.

All reproduce the earlier results to the printed digits.

## Results

See `metrics.md` for every run. Main points (reverse field = drift towards the
upper target, as run; forward = mirrored):

| Case | n_up/n_lo | T_e,targets [eV] | s*_stag | one-sign pixels | CIS mean rev/fwd [km/s] | v_E true / LP / stag. [m/s] |
| --- | --- | --- | --- | --- | --- | --- |
| W7-X low density (Kriete) | 2 (rev), 2/3 (fwd) | ~90 | at the X-point | nearly all | −4 / +7 | – / 50–80 / ≥130 |
| Pressure, v_E = 66 | 1.62 | 77 / 75 | 0.55 | 71% | −48 / +38 | 66 / 57 / 46 |
| Pressure, v_E = 99 | 2.09 | 79 / 76 | 0.78 | 91% | −69 / +60 | 99 / 86 / 71 |
| Pressure, v_E = 132 | 2.55 | 83 / 75 | 0.91 | 99% | −88 / +77 | 132 / 108 / 92 |
| Recycling R = 0.98, v_E = 6.6 | 1.98 | 12 / 8 | 0.95 | 100% | −5.2 / +4.7 | 6.6 / 20 / 25 |
| Sheath φ, R = 0.98 (v_E = 8.0) | 2.26 | 13 / 7.5 | 0.97 | 100% | −6.3 / +5.7 | 8.0 / 24 / 27 |
| R = 0.98, v_E = 2 | 1.23 | 10 / 9 | 0.31 | 61% | −1.8 / +1.2 | 2 / 6 / 6 |

- **Sheath-limited (pressure) runs.** v_E ≈ 100 m/s gives the measured
  low-density picture: LP ratio 2 and near-unidirectional flow, with the
  stagnation point (s* = 0.78) inside the X-point band of the model island. If
  the image is read as Kriete did (stagnation at the X-point ⇒ γ = 0.5, which
  assumes no particle source beyond the X-points), it gives
  v_E ≈ c_s Θ ≈ 122 m/s, against 86 m/s from the probes. The ratio 1.4 is
  close to the measured ≥ 1.6. With the source reaching the targets, as in
  these runs, one drift accounts for both measurements. Whether this applies
  to W7-X depends on where the X-points lie in s* on the viewed field lines,
  which needs the real connection-length maps.
- **Flow magnitude.** The synthetic means are about 10× the measured ones in
  the sheath-limited runs (9–17× at v_E = 99 m/s; c_s ≈ 120 km/s). Kriete also
  noted that the model overestimates v∥.
- **Recycling amplifies the drift.** The probe and stagnation inferences then
  overestimate v_E, typically 3× (1.4–3.8×). The cold-target runs (R = 0.98) match the
  measured magnitudes, ratio and pattern, but at 8–13 eV targets, where W7-X
  shows counter-streaming flow and a small asymmetry.
- **Density trend.** With constant v_E, raising R makes the flow more
  unidirectional, the opposite of the measured trend. With v_E from the
  sheath potential the asymmetry falls (11 → 2.3), but the flow stays one-signed.
  The high-density counter-streaming pattern needs v_E ≲ 2 m/s at R = 0.98.
- **Emission distribution.** Irrelevant in the sheath-limited runs (91% →
  90% one-sign with ε ∝ n_e²), decisive with recycling: at R = 0.98 with
  ε ∝ n_e² the dense region next to the cold target dominates and the image
  looks counter-streaming (100% → 58%).

## Running

```bash
python3 validate_analytic.py out
python3 analyse_runs.py /path/to/runs out
```

Tracing the camera (161 × 209 pixels, 5 mm steps) takes ~15 s and is cached
in `out/samples.npz`.
