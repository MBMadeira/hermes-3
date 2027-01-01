"""Fit the island model to the helium beam profiles of Flom et al., arXiv:2312.01240.

    python3 fit_profiles.py low|medium|high --hermes path/to/hermes-3 --from run --vary name=start ...
                            [--no-drift] [--iterations 8] [--jobs 2] [--out fit] [-- fixed options]

Example, about 10 minutes on two cores:

    python3 fit_profiles.py low --hermes ../../../../build/hermes-3 --from standard-lowdens-recycling \\
        --vary n=0.2 T=100 D-centre=0.02 D=0.8 chi-centre=0.02 chi=1.8 carbon=0.015 carbon-centre=0.12 --no-drift \\
        -- --field reversed --two-point --secondary-yield 0.2 --gas 0.02 --carbon-ntau 2e15

--vary: n [1e19 m^-3] and T [eV] at the separatrix, and any option of make_case.py in LIMITS below.
--probes (high density): fit the reciprocating probes of probes.py too.
--power P: also fit the power through the outer boundary of the islands to P [MW]; a factor 2 counts as much as 48 points
at the end of their error bars, times --power-weight squared.
--separatrix n T: with --xpoint after the --, also fit n [1e19 m^-3] and T [eV] at the separatrix on the core side; 25% off counts as
four points at the end of their error bars. n and T of --vary are then the values at the outer boundary, inside the confined plasma.
--from: a directory with a restart file from a similar case, with the drift unless --no-drift.
Everything after -- goes to make_case.py as it is.

The model is taken along the real beam (beam_view.txt, from beam_view.py). Least squares in units of
the error bars (at least 4% of the value; misfits beyond 3 bars count less than quadratically), with
a prior around the starting values. The slopes come from one run per parameter, then Broyden's
updates; each iteration tries as many step lengths as there are jobs. Every run starts from
the best one so far. The last column is the largest change in n or pe in the last output: with more than
a few per cent the run is not steady.
"""
import argparse, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import probes
from join_halves import join
from measured import MEASURED, R_BEAM, inside
from model import on_beam, power, separatrix

here = os.path.dirname(os.path.abspath(__file__))
SHOW = [2.05, 3, 4, 4.8, 5.45, 6.1, 7, 7.65]
# Smallest and largest value, width of the prior in the logarithm, and step for the slope
LIMITS = {
    "n": (0.05, 20, 0.2, 0.12), "T": (10, 400, 0.15, 0.12), "D-centre": (0.003, 3, 1.5, 0.4), "D": (0.005, 30, 1.5, 0.4),
    "chi-centre": (0.002, 5, 1.5, 0.4), "chi": (0.005, 30, 1.5, 0.4), "shadow-length": (25, 400, 0.7, 0.4),
    "carbon": (3e-4, 0.1, 1.0, 0.4), "steepness": (0.5, 6, 0.5, 0.3),
    "carbon-centre": (3e-4, 0.3, 1.0, 0.4), "gas": (1e-3, 3, 1.5, 0.4), "drift": (0.02, 1, 2.0, 0.4),
    "exb-fraction": (3e-3, 1, 1.5, 0.4), "secondary-yield": (0.05, 1, 1.0, 0.4), "shadow-recycling": (0.02, 0.98, 1.0, 0.2)}

argv = sys.argv[1:]
split = argv.index("--") if "--" in argv else len(argv)
fixed = argv[split + 1:]
p = argparse.ArgumentParser()
p.add_argument("density", choices=MEASURED)
p.add_argument("--hermes", required=True)
p.add_argument("--from", dest="origin", required=True)
p.add_argument("--vary", nargs="+", required=True)
p.add_argument("--no-drift", action="store_true")
p.add_argument("--probes", action="store_true")
p.add_argument("--power", type=float)
p.add_argument("--power-weight", type=float, default=1.0)
p.add_argument("--separatrix", type=float, nargs=2)
p.add_argument("--iterations", type=int, default=8)
p.add_argument("--jobs", type=int, default=2)
p.add_argument("--limit", type=float, default=700, help="longest time for one run [s]")
p.add_argument("--out", default="fit")
o = p.parse_args(argv[:split])
hermes, origin = os.path.abspath(o.hermes), os.path.abspath(o.origin)
os.makedirs(o.out, exist_ok=True)
os.chdir(o.out)
kind, other = ("recycling", "exb") if o.no_drift else ("exb", "recycling")
xpoint = "--xpoint" in fixed  # On two processors
if o.separatrix and not xpoint:
    p.error("--separatrix needs --xpoint")
start = dict((k, float(v)) for k, v in (s.split("=") for s in o.vary))
if "n" not in start or "T" not in start:
    p.error("--vary needs n and T")
names = list(start)
low, high, width, slope_step = np.array([LIMITS[k] for k in names]).T
low, high, x0 = np.log(low), np.log(high), np.log(list(start.values()))


def misfit(q, model):
    """In units of the error bar on the side of the model, at least 4% of the value"""
    v, down, up = MEASURED[o.density][q]
    return weigh(model, v, down, up)


def weigh(model, v, down, up):
    bar = np.where(model > v, up - v, v - down)
    m = 0.1 * (model - v) / np.fmax(np.nan_to_num(bar, nan=0.2 * v), 0.04 * v)
    return np.sign(m) * np.where(np.abs(m) < 0.3, np.abs(m), np.sqrt(np.fmax(0.6 * np.abs(m) - 0.09, 0)))


def probe_misfit(run, grid):
    """Both triple probes. Value: geometric mean of the two profiles; error bar: to each of them, at least 15%"""
    r = []
    for probe, R in probes.R.items():
        got = probes.on_probe(run, grid, probe, mirror="reversed" not in fixed)
        ok = (R >= got[0][0]) & (R <= got[0][-1])
        for k in (0, 1):
            a = np.array([p[probe][k][ok] for p in probes.PROBES.values()])
            v = np.sqrt(a.prod(0))
            r.append(weigh(np.interp(R[ok], got[0], got[k + 1]), v, np.minimum(a.min(0), v / 1.15), np.maximum(a.max(0), v * 1.15)))
    return np.concatenate(r)


def residual(name, x, previous):
    """One run, started from the run `previous`. None if it failed"""
    value, begin = dict(zip(names, np.exp(x))), time.time()
    options = ["--core", f"{value['n']:.5g}", f"{value['T']:.5g}"]
    for k, v in value.items():
        if k not in ("n", "T"):
            options += [f"--{k}", f"{v:.5g}"]
    subprocess.run([sys.executable, f"{here}/../make_case.py", "standard", "--density", o.density, "--target", "traced",
                    "--neutrals", "leave", *options, *fixed, "--name", name], check=True, stdout=subprocess.DEVNULL)
    shutil.rmtree(f"{name}-{other}")
    d = f"{name}-{kind}"
    if xpoint:
        subprocess.run([sys.executable, f"{here}/../xpoint_restart.py", previous, d, "keep"], check=True, stdout=subprocess.DEVNULL)
    else:
        shutil.copy(f"{previous}/BOUT.restart.0.nc", d)
    t = open(f"{d}/BOUT.inp").read()  # 20 ms, and no small first steps
    t = re.sub(r"(?m)^nout = .*\ntimestep = .*", "nout = 4\ntimestep = 1.2e6", t, count=1)
    t = t.replace("timestep = 0.1\n", "timestep = 100\n")
    open(f"{d}/BOUT.inp", "w").write(t)
    note = ""
    with open(f"{d}.log", "w") as log:
        try:
            run = subprocess.run([*(["mpirun", "-np", "2"] if xpoint else []), hermes, "-d", d, "restart", "input:error_on_unused_options=false"], stdout=log,
                                 stderr=subprocess.STDOUT, timeout=o.limit)
            note = "FAILED" if run.returncode else ""
        except subprocess.TimeoutExpired:
            note = "NOT FINISHED"
    try:
        if xpoint:
            d = join(d)
        T, n = on_beam(d, f"{d}/grid.nc")
        with Dataset(f"{d}/BOUT.dmp.0.nc") as D:
            D.set_auto_mask(False)
            k = np.where(np.abs(D["t_array"][:]) < 1e20)[0][-1]
            change = max(np.abs(np.array(D[v][k]) / np.array(D[v][max(k - 1, 0)]) - 1)[2:-2, 2:-2].max() for v in ("Nd+", "Pe"))
    except Exception as error:
        print(name, "no result:", error, flush=True)
        return None
    extra = probe_misfit(d, f"{d}/grid.nc") if o.probes else []
    heat = power(d)
    if o.power:
        extra = np.r_[extra, o.power_weight * np.log(max(heat[0], 1e-3) / o.power)]
    edge = separatrix(d) if xpoint else None
    if o.separatrix:
        extra = np.r_[extra, 0.2 * np.log(np.array(edge) / [10 * o.separatrix[0], o.separatrix[1]]) / 0.25]
    r = np.r_[misfit("Te", T), misfit("n", n), extra, (x - x0) / width * 0.075 * np.sqrt(20 / len(x))]
    rms = [np.sqrt(np.mean(np.log(m / MEASURED[o.density][q][0]) ** 2)) for q, m in (("Te", T), ("n", n))]
    print(name, " ".join(f"{k} {v:.4g}" for k, v in value.items()), "| Te", np.interp(SHOW, R_BEAM, T).round(0), "n",
          np.interp(SHOW, R_BEAM, n).round(2), f"| rms {rms[0]:.3f} {rms[1]:.3f} | in the error bars",
          "%d of %d, %d of %d" % (*inside(o.density, "Te", T), *inside(o.density, "n", n)),
          *([f"| probes {np.dot(extra, extra):.3f}"] if o.probes else []), "| power %.2f MW, to the targets %.2f" % heat,
          *(["| separatrix %.2f %.0f" % tuple(edge)] if xpoint else []), f"| cost {r @ r:.4f} | {time.time() - begin:.0f} s, last change {100 * change:.1f}%", note, flush=True)
    return r


pool = ThreadPoolExecutor(o.jobs)
where = lambda name: os.path.abspath(f"{name}-{kind}")
x, best = x0, "start"
f = residual(best, x, origin)
assert f is not None, "the first run failed"
slopes = [pool.submit(residual, f"slope-{k}", x + slope_step * (np.arange(len(x)) == i), where(best)) for i, k in enumerate(names)]
J = np.array([np.zeros(len(f)) if s.result() is None else (s.result() - f) / h for s, h in zip(slopes, slope_step)]).T
damping = 0.05
for m in range(o.iterations):
    steps = []
    for j in range(o.jobs):  # Shorter and shorter
        dx = -np.linalg.solve(J.T @ J + damping * 6**j * np.eye(len(x)), J.T @ f)
        steps.append(np.clip(x + np.clip(dx, -0.8, 0.8), low, high) - x)
    runs = [f"step{m}{'abcdefgh'[j % 8]}" for j in range(o.jobs)]
    results = [r.result() for r in [pool.submit(residual, name, x + dx, where(best)) for name, dx in zip(runs, steps)]]
    chosen = None
    for j, (r, dx) in enumerate(zip(results, steps)):
        if r is None:
            continue
        J += np.outer(r - f - J @ dx, dx) / (dx @ dx)
        if r @ r < (f @ f if chosen is None else results[chosen] @ results[chosen]):
            chosen = j
    if chosen is None:
        damping *= 8
        if damping > 50:
            break
        continue
    gain = 1 - (results[chosen] @ results[chosen]) / (f @ f)
    damping *= 0.4 if chosen == 0 else 2
    x, f, best = x + steps[chosen], results[chosen], runs[chosen]
    if gain < 0.01:
        break
print("Best:", best, {k: float(f"{v:.4g}") for k, v in zip(names, np.exp(x))})
