"""Synthetic CIS and Langmuir-probe diagnostics for the 1D island-divertor SOL

Follows the forward model of D.M. Kriete et al., Nucl. Fusion 63 (2023) 026022,
section 3. Coherence imaging spectroscopy (CIS) measures, in each pixel, the
emission-weighted average of the C2+ velocity along the sightline unit vector l:

    v_CIS = int eps (v . l) dl / int eps dl                            (eq. 1)
          = int eps (v_par S_par + v_r S_r + v_n S_n) dl / int eps dl  (eq. 3)

with S_par = b.l, S_r = r.l and S_n = n.l (b along B, r and n the island
radial and binormal directions). C2+ is taken as a proxy for the main ions:
friction ties its parallel velocity to theirs, and the ExB drift does not
depend on charge or mass.

Each point on a sightline is mapped onto the 1D model through its connection
lengths to the two targets, L_c+ and L_c- (Kriete: z = (L_c- - L_c+)/2). Here
the position is normalised,

    s* = (L_c- - L_c+) / (L_c- + L_c+)   in [-1, 1],

so that one 1D run (target to target) is applied to every flux tube, whatever
its connection length: s* = -1 at the lower target, +1 at the upper target.
Velocities are positive towards the upper target, as in the Hermes-3 runs.

Geometry. The real W7-X geometry needs field-line tracing in the W7-X vacuum
field and the CIS camera calibration. Neither is available here, so
``IslandTorus`` provides a model geometry instead: a circular torus
(R0 = 5.5 m) with an m/n = 6/5 island chain at the edge and helically
continuous targets that cut each island on its outer side (the same
assumption as Kriete's 1D model). ``Camera`` is a pinhole camera with a
tangential view. Real sightline samples (per pixel: L_c+, L_c-, S_par, S_n,
dl) can be passed to ``SightlineSamples.from_connection_lengths`` instead.

Langmuir probes: the target density, temperature and particle flux at both
targets, with Kriete's inferences gamma = (n_up/n_lo - 1)/(n_up/n_lo + 1)
(eq. 13) and gamma from the stagnation point, y*_stag = 3 gamma - 4 gamma^3
(eq. 11).
"""

import glob
import os
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq

QE = 1.602176634e-19
MP = 1.67262192595e-27


# ---------------------------------------------------------------------------
# 1D profiles
# ---------------------------------------------------------------------------


@dataclass
class Profile:
    """A 1D steady state between the lower (s* = -1) and upper (s* = +1) target.

    vpar and vE are positive towards the upper target. Target values (keys
    n_lower, n_upper, Te_lower, Te_upper, flux_lower, flux_upper) are the
    values a Langmuir probe at each target would see.
    """

    sstar: np.ndarray
    vpar: np.ndarray  # [m/s]
    n: np.ndarray  # [m^-3]
    Te: np.ndarray  # [eV]
    Ti: np.ndarray  # [eV]
    vE: float  # binormal ExB velocity [m/s]
    Theta: float
    AA: float
    label: str = ""
    targets: dict = field(default_factory=dict)
    meta: dict = field(default_factory=dict)

    def interp(self, name, s):
        return np.interp(s, self.sstar, getattr(self, name))

    def mirrored(self, label=None):
        """The same state with the drift reversed (s* -> -s*, v -> -v).

        Hermes-3 runs with v_E > 0 (drift towards the upper target, Kriete's
        gamma > 0) correspond to Kriete's reversed field; the mirrored profile
        is the forward-field case. The model is mirror symmetric (checked in
        the Hermes-3 runs to 3e-5).
        """
        t = self.targets
        swap = {}
        for a, b in [("lower", "upper"), ("upper", "lower")]:
            for q in ["n", "Te", "Ti", "flux", "cs"]:
                if f"{q}_{b}" in t:
                    swap[f"{q}_{a}"] = t[f"{q}_{b}"]
        return replace(
            self,
            sstar=-self.sstar[::-1],
            vpar=-self.vpar[::-1],
            n=self.n[::-1],
            Te=self.Te[::-1],
            Ti=self.Ti[::-1],
            vE=-self.vE,
            label=label or (self.label + " (mirrored)"),
            targets=swap,
        )

    def cs(self):
        return np.sqrt((self.Te + self.Ti) * QE / (self.AA * MP))


def _conv(ds, name, it=-1):
    var = ds.variables[name]
    data = np.array(var[it] if "t" in var.dimensions else var[:], dtype=float)
    return data * float(getattr(var, "conversion", 1.0))


def _read_option(run_dir, section, key):
    current = ""
    with open(os.path.join(run_dir, "BOUT.settings")) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if line.startswith("["):
                current = line.strip("[]")
            elif "=" in line and current == section:
                name, value = (s.strip() for s in line.split("=", 1))
                if name == key:
                    return value
    raise KeyError(f"{section}:{key}")


def profile_from_hermes(run_dir, ion=None, label=None, drift="binormal_exb_drift"):
    """Read the last output of a single-processor Hermes-3 1D run.

    The cell-centre profiles are extended to the targets with the face
    values (mean of the last cell and the guard cell). Target values for the
    synthetic Langmuir probes are those of the cells next to each target, as
    in the analyse.py scripts of the drift examples.
    """
    from netCDF4 import Dataset

    files = sorted(glob.glob(os.path.join(run_dir, "BOUT.dmp.*.nc")))
    if len(files) != 1:
        raise RuntimeError(f"{run_dir}: expected one dump file, found {len(files)}")
    with Dataset(files[0]) as ds:
        if ion is None:
            ion = "d+" if "Nd+" in ds.variables else "i"
        myg = int(ds.variables["MYG"][:])
        ny = ds.variables[f"N{ion}"].shape[2] - 2 * myg
        sl = slice(myg, myg + ny)

        nyg = ds.variables[f"N{ion}"].shape[2]

        def full(name):
            data = _conv(ds, name)
            if data.ndim == 0:  # isothermal species: constant temperature
                return np.full(nyg, float(data))
            return data[0, :, 0]

        rho_s0 = float(ds.variables["rho_s0"][:])
        dy = np.array(ds.variables["dy"][:])[0, sl]
        g_22 = np.array(ds.variables["g_22"][:])[0, sl] * rho_s0**2
        ds_par = dy * np.sqrt(g_22)
        s = np.cumsum(ds_par) - 0.5 * ds_par
        length = np.sum(ds_par)

        def with_faces(f):
            lo = 0.5 * (f[myg - 1] + f[myg])
            up = 0.5 * (f[myg + ny - 1] + f[myg + ny])
            return np.concatenate([[lo], f[sl], [up]])

        n = full(f"N{ion}")
        v = full(f"V{ion}")
        Ti = full(f"T{ion}")
        Te = full("Te")
        w = _conv(ds, f"w_{drift}")[0, sl, 0] if f"w_{drift}" in ds.variables else 0 * s
        sheath = f"S{ion}_sheath"
        flux = None
        if sheath in ds.variables:
            Ss = _conv(ds, sheath)[0, sl, 0]
            J = np.array(ds.variables["J"][:])[0, sl]
            dV = ds_par * (J / J.mean())
            flux = (abs(Ss[0]) * dV[0], abs(Ss[-1]) * dV[-1])
        nt = ds.variables[f"N{ion}"].shape[0]
        now = _conv(ds, f"N{ion}")[0, sl, 0]
        before = _conv(ds, f"N{ion}", -2)[0, sl, 0] if nt > 1 else now
        rel_change = float(np.max(np.abs(now - before) / np.abs(now)))

    try:
        Theta = float(_read_option(run_dir, drift, "Theta"))
    except (KeyError, ValueError):
        Theta = float(_read_option(run_dir, "mesh", "Theta"))
    AA = float(_read_option(run_dir, ion, "AA"))
    vE = float(np.mean(w)) * Theta
    sstar = np.concatenate([[-1.0], 2 * s / length - 1, [1.0]])
    prof = Profile(
        sstar=sstar,
        vpar=with_faces(v),
        n=with_faces(n),
        Te=with_faces(Te),
        Ti=with_faces(Ti),
        vE=vE,
        Theta=Theta,
        AA=AA,
        label=label or os.path.basename(os.path.normpath(run_dir)),
    )
    ni, Tei, Tii = n[sl], Te[sl], Ti[sl]
    t = {
        "n_lower": ni[0],
        "n_upper": ni[-1],
        "Te_lower": Tei[0],
        "Te_upper": Tei[-1],
        "Ti_lower": Tii[0],
        "Ti_upper": Tii[-1],
        "n_mid": ni[len(ni) // 2],
        "Te_mid": Tei[len(Tei) // 2],
    }
    if flux is None:
        u = v[sl] + w
        flux = (abs(ni[0] * u[0]), abs(ni[-1] * u[-1]))
    t["flux_lower"], t["flux_upper"] = flux
    prof.targets = t
    prof.meta = {"run_dir": run_dir, "length": length, "rel_change": rel_change}
    return prof


def profile_from_kriete(
    gamma, T=90.0, AA=2.0, Theta=1e-3, n_max=1e19, yx_over_yt=1.0, npts=2001, label=None
):
    """Kriete's isothermal analytic solution (Ti = Te = T) as a Profile.

    yx_over_yt is the position of the X-points as a fraction of the distance
    to the targets (1: X-points at the targets, as in the Hermes-3 inputs).
    """
    import importlib.util

    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location(
        "kriete_analytic", os.path.join(here, "..", "kriete-exb-drift", "analytic.py")
    )
    analytic = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analytic)

    sstar = np.linspace(-1, 1, npts)
    nstar, M = analytic.solution(sstar / yx_over_yt, gamma)
    cs = np.sqrt(2 * T * QE / (AA * MP))
    prof = Profile(
        sstar=sstar,
        vpar=M * cs,
        n=nstar * n_max,
        Te=np.full(npts, T),
        Ti=np.full(npts, T),
        vE=2 * gamma * cs * Theta,
        Theta=Theta,
        AA=AA,
        label=label or f"Kriete analytic, gamma = {gamma:+.2f}",
    )
    u = prof.vpar + prof.vE / Theta
    prof.targets = {
        "n_lower": prof.n[0],
        "n_upper": prof.n[-1],
        "Te_lower": T,
        "Te_upper": T,
        "Ti_lower": T,
        "Ti_upper": T,
        "n_mid": prof.n[npts // 2],
        "Te_mid": T,
        "flux_lower": abs(prof.n[0] * u[0]),
        "flux_upper": abs(prof.n[-1] * u[-1]),
    }
    return prof


# ---------------------------------------------------------------------------
# Model geometry: torus with a helical island chain and continuous targets
# ---------------------------------------------------------------------------


@dataclass
class IslandTorus:
    """Circular torus with an m/n island chain and helical targets.

    In the helical frame of the island chain (radial x = r - r_s, helical
    angle u = m theta - n phi) the island surfaces are the contours of

        Omega = 8 x^2 / W^2 - cos u,   separatrix Omega = 1,

    parametrised by k = sqrt((1 + Omega)/2) and t:
        x = (W/2) k cos t,   sin(u/2) = k sin t.

    A target at x = x_t on the outer side of every island cuts the surfaces
    with k > k_c = 2 x_t / W at t = +-t_c, cos t_c = k_c / k. These are the
    island SOL; k < k_c is the closed region around the O-point, and outside
    the separatrix (k > 1) are the confined plasma (inner side) and the
    target-shadowed region (outer side), both excluded as in Kriete's
    L_c > 365 m filter. Each SOL flux tube runs from the lower target
    (t = -t_c, u < 0), past the lower X-point, along the side facing the
    confined plasma (s* = 0 at u = 0, x < 0), past the upper X-point to the
    upper target (t = +t_c, u > 0). Its connection length is L_c = Y / Theta,
    with Y the island-poloidal path length.

    Field direction: b0 = (phi + iota r/R theta) / |...|. By convention the
    direction from the lower to the upper target is +b0 (counter-clockwise
    seen from above, away from a camera looking counter-clockwise). This
    choice fixes the overall sign of the synthetic images: it is not a
    prediction of the model geometry.
    """

    R0: float = 5.5
    rs: float = 0.58
    W: float = 0.16
    m: int = 6
    n: int = 5
    xt_frac: float = 0.4  # x_t / (W/2) = k_c
    Theta: float = 1e-3
    nk: int = 300
    nt: int = 4001

    def __post_init__(self):
        self.iota = self.n / self.m
        self.kc = self.xt_frac
        self.xt = self.kc * self.W / 2
        k = np.linspace(self.kc, 0.9995, self.nk)
        tau = np.linspace(0, 2 * np.pi, self.nt)
        K, T = np.meshgrid(k, tau, indexing="ij")
        t = -T
        dxdt = -(self.W / 2) * K * np.sin(t)
        dudt = 2 * K * np.cos(t) / np.sqrt(np.maximum(1 - (K * np.sin(t)) ** 2, 1e-12))
        dl = np.sqrt(dxdt**2 + (self.rs / self.m * dudt) ** 2)  # |d l / d tau|
        L = np.concatenate(
            [
                np.zeros((self.nk, 1)),
                np.cumsum(0.5 * (dl[:, 1:] + dl[:, :-1]) * np.diff(tau), axis=1),
            ],
            axis=1,
        )
        self._k = k
        self._tau = tau
        self._L = RegularGridInterpolator((k, tau), L)
        tc = np.arccos(self.kc / k)
        self._Llo = self._L(np.column_stack([k, tc]))
        self._Lup = self._L(np.column_stack([k, 2 * np.pi - tc]))
        self.Y = self._Lup - self._Llo  # poloidal path length per surface [m]
        # s* of the points nearest the X-points (turning points u = +-u_max)
        self.sstar_xpoint = (
            2
            * (self._L(np.column_stack([k, np.full_like(k, 1.5 * np.pi)])) - self._Llo)
            / self.Y
            - 1
        )

    def Lc_range(self):
        return self.Y.min() / self.Theta, self.Y.max() / self.Theta

    def coords(self, P):
        """Island coordinates of points P (..., 3). Returns a dict of arrays."""
        X, Yc, Z = P[..., 0], P[..., 1], P[..., 2]
        R = np.hypot(X, Yc)
        phi = np.arctan2(Yc, X)
        dR = R - self.R0
        r = np.hypot(dR, Z)
        theta = np.arctan2(Z, dR)
        x = r - self.rs
        u = np.angle(np.exp(1j * (self.m * theta - self.n * phi)))
        k2 = 4 * x**2 / self.W**2 + np.sin(u / 2) ** 2
        k = np.sqrt(k2)
        sol = (k > self.kc) & (k < self._k[-1]) & (x < self.xt)
        out = {
            "R": R,
            "phi": phi,
            "r": r,
            "theta": theta,
            "x": x,
            "u": u,
            "k": k,
            "sol": sol,
        }
        kk = np.where(sol, k, self.kc + 1e-6)
        cost = np.clip(2 * x / (self.W * kk), -1, 1)
        sint = np.clip(np.sin(u / 2) / kk, -1, 1)
        t = np.arctan2(sint, cost)
        tau = np.mod(-t, 2 * np.pi)
        pts = np.stack([np.clip(kk, self._k[0], self._k[-1]), tau], axis=-1)
        L = self._L(pts.reshape(-1, 2)).reshape(tau.shape)
        Llo = np.interp(kk, self._k, self._Llo)
        Ysurf = np.interp(kk, self._k, self.Y)
        out["sstar"] = np.clip(2 * (L - Llo) / Ysurf - 1, -1, 1)
        out["Lc"] = Ysurf / self.Theta
        out["Lc_plus"] = (Ysurf - (L - Llo)) / self.Theta  # to the upper target
        out["Lc_minus"] = (L - Llo) / self.Theta  # to the lower target

        # Unit vectors
        phihat = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], axis=-1)
        rhat = np.stack(
            [np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi), np.sin(theta)],
            axis=-1,
        )
        thhat = np.stack(
            [-np.sin(theta) * np.cos(phi), -np.sin(theta) * np.sin(phi), np.cos(theta)],
            axis=-1,
        )
        pitch = (self.iota * r / R)[..., None]
        b0 = phihat + pitch * thhat
        b0 /= np.linalg.norm(b0, axis=-1, keepdims=True)
        out["e_up"] = b0  # parallel direction towards the upper target
        # Island binormal (island-poloidal) direction towards the upper target:
        # tangent of the island surface in the poloidal plane, increasing tau
        dxdtau = (self.W / 2) * kk * np.sin(t)
        dudtau = (
            -2 * kk * np.cos(t) / np.sqrt(np.maximum(1 - (kk * np.sin(t)) ** 2, 1e-12))
        )
        en = dxdtau[..., None] * rhat + (self.rs / self.m * dudtau)[..., None] * thhat
        en /= np.maximum(np.linalg.norm(en, axis=-1, keepdims=True), 1e-30)
        out["e_n"] = en
        # Island radial direction (grad Omega in the poloidal plane, outwards)
        gx = 16 * x / self.W**2
        gu = np.sin(u) * self.m / self.rs
        er = gx[..., None] * rhat + gu[..., None] * thhat
        er /= np.maximum(np.linalg.norm(er, axis=-1, keepdims=True), 1e-30)
        out["e_r"] = er
        return out

    def point(self, x, u, phi):
        """Cartesian position of island coordinates (x, u) at toroidal angle phi."""
        theta = (u + self.n * phi) / self.m
        r = self.rs + x
        R = self.R0 + r * np.cos(theta)
        return np.stack([R * np.cos(phi), R * np.sin(phi), r * np.sin(theta)], axis=-1)


@dataclass
class Camera:
    """Pinhole camera. Image index [iy, ix]; iy = 0 is the top row."""

    position: tuple = (6.9, 0.0, 0.0)
    look_at: tuple = None
    fov_deg: tuple = (40.0, 52.0)
    npix: tuple = (161, 209)  # (nx, ny)
    up: tuple = (0.0, 0.0, 1.0)

    def __post_init__(self):
        p = np.array(self.position, float)
        if self.look_at is None:
            # Tangent to R = 6.12 m in the midplane, looking counter-clockwise
            Rt = 6.12
            Rc = np.hypot(p[0], p[1])
            phit = np.arctan2(p[1], p[0]) + np.arccos(Rt / Rc)
            self.look_at = (Rt * np.cos(phit), Rt * np.sin(phit), 0.0)
        f = np.array(self.look_at, float) - p
        f /= np.linalg.norm(f)
        right = np.cross(f, self.up)
        right /= np.linalg.norm(right)
        upv = np.cross(right, f)
        self._f, self._right, self._up = f, right, upv
        nx, ny = self.npix
        ax = np.tan(np.radians(self.fov_deg[0] / 2)) * np.linspace(-1, 1, nx)
        ay = np.tan(np.radians(self.fov_deg[1] / 2)) * np.linspace(1, -1, ny)
        AX, AY = np.meshgrid(ax, ay)
        d = f + AX[..., None] * right + AY[..., None] * upv
        self.dirs = d / np.linalg.norm(d, axis=-1, keepdims=True)
        self.extent = (ax[0], ax[-1], ay[-1], ay[0])

    def project(self, P):
        """Image-plane coordinates (tan angles) of points P (..., 3), and depth."""
        d = np.asarray(P) - np.array(self.position)
        depth = d @ self._f
        return (d @ self._right) / depth, (d @ self._up) / depth, depth


@dataclass
class SightlineSamples:
    """Island-SOL samples along every sightline (flattened over pixels)."""

    shape: tuple  # (ny, nx)
    pix: np.ndarray  # flat pixel index of each sample
    sstar: np.ndarray
    Lc: np.ndarray
    S_par: np.ndarray  # e_up . l (parallel direction towards the upper target)
    S_n: np.ndarray  # e_n . l (binormal, towards the upper target)
    S_r: np.ndarray
    dl: np.ndarray
    extra: dict = field(default_factory=dict)

    @classmethod
    def from_connection_lengths(
        cls,
        shape,
        pix,
        Lc_plus,
        Lc_minus,
        S_par,
        S_n=None,
        S_r=None,
        dl=None,
        Lc_min=365.0,
    ):
        """Samples from real geometry (e.g. W7-X field-line tracing).

        Lc_plus / Lc_minus: connection lengths to the upper / lower target [m];
        S_par: b.l with b oriented towards the upper target. Points with
        L_c < Lc_min are dropped (Kriete: 365 m, the shortest island-SOL L_c).
        """
        Lc_plus, Lc_minus = np.asarray(Lc_plus, float), np.asarray(Lc_minus, float)
        Lc = Lc_plus + Lc_minus
        keep = Lc > Lc_min
        zeros = np.zeros_like(Lc)
        S_n = zeros if S_n is None else np.asarray(S_n, float)
        S_r = zeros if S_r is None else np.asarray(S_r, float)
        dl = (
            np.ones_like(Lc)
            if dl is None
            else np.broadcast_to(np.asarray(dl, float), Lc.shape)
        )
        return cls(
            shape=shape,
            pix=np.asarray(pix)[keep],
            sstar=((Lc_minus - Lc_plus) / Lc)[keep],
            Lc=Lc[keep],
            S_par=np.asarray(S_par, float)[keep],
            S_n=S_n[keep],
            S_r=S_r[keep],
            dl=dl[keep],
        )


def trace_camera(geom, cam, ds=0.005, smax=7.0, chunk=1500):
    """Sample every sightline of cam through geom's island SOL.

    A sightline is stopped where it enters the confined plasma (taken as
    opaque, so that the far side of the torus is not seen).
    """
    ny, nx = cam.dirs.shape[:2]
    dirs = cam.dirs.reshape(-1, 3)
    steps = np.arange(ds / 2, smax, ds)
    p0 = np.array(cam.position)
    rcore = geom.rs - geom.W / 2 - 0.01
    out = {
        k: []
        for k in ["pix", "sstar", "Lc", "S_par", "S_n", "S_r", "x", "u", "k", "depth"]
    }
    stop_depth = np.full(dirs.shape[0], smax)
    for i0 in range(0, dirs.shape[0], chunk):
        d = dirs[i0 : i0 + chunk]
        P = p0 + steps[None, :, None] * d[:, None, :]
        c = geom.coords(P)
        core = c["r"] < rcore
        first = np.where(core.any(axis=1), core.argmax(axis=1), len(steps))
        stop_depth[i0 : i0 + chunk] = steps[np.minimum(first, len(steps) - 1)]
        visible = np.arange(len(steps))[None, :] < first[:, None]
        m = c["sol"] & visible
        ir, js = np.nonzero(m)
        out["pix"].append(i0 + ir)
        out["sstar"].append(c["sstar"][m])
        out["Lc"].append(c["Lc"][m])
        out["S_par"].append(np.einsum("ij,ij->i", c["e_up"][m], d[ir]))
        out["S_n"].append(np.einsum("ij,ij->i", c["e_n"][m], d[ir]))
        out["S_r"].append(np.einsum("ij,ij->i", c["e_r"][m], d[ir]))
        out["x"].append(c["x"][m])
        out["u"].append(c["u"][m])
        out["k"].append(c["k"][m])
        out["depth"].append(steps[js])
    cat = {k: np.concatenate(v) for k, v in out.items()}
    return SightlineSamples(
        shape=(ny, nx),
        pix=cat["pix"],
        sstar=cat["sstar"],
        Lc=cat["Lc"],
        S_par=cat["S_par"],
        S_n=cat["S_n"],
        S_r=cat["S_r"],
        dl=np.full(cat["pix"].shape, ds),
        extra={
            "x": cat["x"],
            "u": cat["u"],
            "k": cat["k"],
            "depth": cat["depth"],
            "stop_depth": stop_depth.reshape(ny, nx),
        },
    )


# ---------------------------------------------------------------------------
# Forward model
# ---------------------------------------------------------------------------


def emissivity(prof, s, model="uniform"):
    """C III emissivity along the field line (arbitrary units).

    uniform: constant in the island SOL (Kriete's assumption).
    ne2: proportional to n_e^2 (excitation of C2+ at a fixed carbon
         concentration and C2+ fraction).
    """
    if model == "uniform":
        return np.ones_like(s)
    if model == "ne2":
        return prof.interp("n", s) ** 2
    raise ValueError(model)


def synthesize(samples, prof, emission="uniform", binormal=True):
    """Synthetic CIS image of profile prof. Returns dict of 2D arrays.

    v: line-integrated velocity [m/s] (positive counter-clockwise);
    v_par_only: the same with the parallel term only (as in Kriete's Fig. 8);
    intensity: int eps dl.
    """
    s = samples.sstar
    eps = emissivity(prof, s, emission) * samples.dl
    vpar = prof.interp("vpar", s)
    term_par = vpar * samples.S_par
    term_n = prof.vE * samples.S_n if binormal else 0.0
    npix = samples.shape[0] * samples.shape[1]
    I = np.bincount(samples.pix, eps, npix)
    num_par = np.bincount(samples.pix, eps * term_par, npix)
    num = num_par + (np.bincount(samples.pix, eps * term_n, npix) if binormal else 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        v = num / I
        vp = num_par / I
    return {
        "v": v.reshape(samples.shape),
        "v_par_only": vp.reshape(samples.shape),
        "intensity": I.reshape(samples.shape),
    }


def image_metrics(img, threshold=0.05, key="v"):
    """Mean flow and unidirectionality over pixels with enough emission."""
    I = img["intensity"]
    valid = I > threshold * np.nanmax(I)
    v = img[key][valid]
    mean = float(np.mean(v))
    wmean = float(np.sum(v * I[valid]) / np.sum(I[valid]))
    sign = np.sign(mean) if mean != 0 else 1.0
    return {
        "mean": mean,
        "intensity_weighted_mean": wmean,
        "frac_majority": float(np.mean(np.sign(v) == sign)),
        "frac_positive": float(np.mean(v > 0)),
        "p10": float(np.percentile(v, 10)),
        "p90": float(np.percentile(v, 90)),
        "npix": int(valid.sum()),
    }


def sol_fraction_metrics(samples, prof, emission="uniform"):
    """Emission-weighted fraction of the island SOL volume with v_par towards
    the lower target (the 'unidirectionality' of the flow itself, before line
    integration)."""
    s = samples.sstar
    eps = emissivity(prof, s, emission) * samples.dl
    v = prof.interp("vpar", s)
    return {"frac_vpar_to_lower": float(np.sum(eps * (v < 0)) / np.sum(eps))}


# ---------------------------------------------------------------------------
# 1D diagnostics: stagnation points and synthetic Langmuir probes
# ---------------------------------------------------------------------------


def zero_crossings(s, f):
    idx = np.nonzero(np.sign(f[1:]) != np.sign(f[:-1]))[0]
    out = []
    for i in idx:
        if f[i] == f[i + 1]:
            continue
        out.append(s[i] - f[i] * (s[i + 1] - s[i]) / (f[i + 1] - f[i]))
    return out


def gamma_from_stagnation(ystag):
    """Invert Kriete eq. 11, y*_stag = 3 gamma - 4 gamma^3, for |gamma| <= 1/2."""
    if ystag >= 1:
        return 0.5
    if ystag <= -1:
        return -0.5
    return brentq(lambda g: 3 * g - 4 * g**3 - ystag, -0.5, 0.5)


def langmuir_and_flows(prof):
    """Synthetic LP values and stagnation points, with Kriete's inferences of
    the drift strength (eqs. 11 and 13). c_s for the inference uses the mean
    target T_e with T_i = T_e (what probes measure)."""
    t = prof.targets
    res = dict(t)
    ratio = t["n_upper"] / t["n_lower"]
    res["n_ratio"] = ratio
    res["Te_ratio"] = t["Te_upper"] / t["Te_lower"]
    res["flux_ratio"] = t["flux_upper"] / t["flux_lower"]
    Te_lp = 0.5 * (t["Te_lower"] + t["Te_upper"])
    cs_lp = np.sqrt(2 * Te_lp * QE / (prof.AA * MP))
    res["cs_lp"] = cs_lp
    g_lp = (ratio - 1) / (ratio + 1)
    res["gamma_lp"] = g_lp
    res["vE_lp"] = 2 * cs_lp * prof.Theta * g_lp
    stag = zero_crossings(prof.sstar[1:-1], prof.vpar[1:-1])
    u = prof.vpar + prof.vE / prof.Theta
    vy0 = zero_crossings(prof.sstar, u)
    res["stagnation"] = stag
    res["vy_zero"] = vy0
    if len(stag) == 1:
        ys = stag[0]
        res["stag_note"] = ""
    elif len(stag) == 0:
        # No stagnation point: v_par has one sign between the targets
        ys = 1.0 if np.mean(prof.vpar) < 0 else -1.0
        res["stag_note"] = "none (at target)"
    else:
        ys = stag[np.argmin(np.abs(stag))]
        res["stag_note"] = f"{len(stag)} crossings"
    res["ystag"] = ys
    g_st = gamma_from_stagnation(ys)
    res["gamma_stag"] = g_st
    res["vE_stag"] = 2 * cs_lp * prof.Theta * g_st
    res["vE_true"] = prof.vE
    cs = prof.cs()
    res["gamma_mid"] = prof.vE / (2 * cs[len(cs) // 2] * prof.Theta)
    res["mean_vpar"] = float(np.trapezoid(prof.vpar, prof.sstar) / 2)
    res["max_abs_vpar"] = float(np.max(np.abs(prof.vpar)))
    return res
