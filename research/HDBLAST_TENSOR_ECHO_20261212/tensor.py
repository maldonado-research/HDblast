"""Retarded tensor response of a two-stream gap and an empty AdS interior."""
import argparse
from hashlib import sha256
import json
from subprocess import run as execute
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "HDBLAST_AUTONOMOUS_SWITCH_20261212"
ELLS = (2, 256, 1024, 1000, 1048)
COLUMNS = [str(l) for l in ELLS] + ["null", "replay2", "replay1024"]
EPOCH = .01375


def background(n, sign, observe, p=0):
    """Recompute the pinned moving surfaces, exposing each converged outgoing cut.

    observe receives a borrowed mapping of march() locals. Views are valid only
    during the call. No update to the evolution or the historical files.
    """
    for line in (HERE / "inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ")
        if sha256((HERE.parent / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Input changed: " + name)
    path = BASE / "switch.py"
    extra = {}
    if p == 1:
        patch = HERE.parent / "HDBLAST_DONOR_PRESSURE_20261212/stretch.patch"
        with TemporaryDirectory() as tmp:
            dest = Path(tmp) / "solver.py"
            execute(["patch", "--batch", "--silent", "-F", "0", "-o", dest, path, patch],
                    cwd=tmp, check=True)
            source = dest.read_text()
            if sha256(dest.read_bytes()).hexdigest() != (
                    "8d2adb5fbfff7611f7d7bb871894481b4a5be586888ae24c656a736189781e33"):
                raise ValueError("Wrong stretching variant")
        extra["exponent"] = p
    elif p == 0:
        source = path.read_text()
    else:
        raise ValueError("Unknown material")
    anchor = "        rec.append((labels[k],"
    if source.count(anchor) != 1:
        raise ValueError("Missing cut")
    code = source.replace(anchor, "        observe(locals())\n" + anchor)
    mod = dict(__file__=str(path), __name__="pinned", observe=observe)
    exec(compile(code, str(path), "exec"), mod)
    exp, _ = mod["inputs"]()
    return mod["march"](exp.source(mod["NEG"]), exp.p, exp.port, n, 1, exp.gap,
                        energy=.002, horizon=2., line=True, trace=True,
                        mirror=(.0015, sign), **extra)


def integrate(samples, h):
    """Fourth-order cumulative integrals on a uniform mesh in the ray index."""
    z = np.empty_like(samples)
    z[0] = 0
    np.cumsum(samples[1:] + samples[:-1], axis=0, out=z[1:])
    if len(samples) >= 3:
        left = -3*samples[0] + 4*samples[1] - samples[2]
        z[1] -= (samples[2]-samples[0]-left)/12
        z[2:] -= (3*samples[2:]-4*samples[1:-1]+samples[:-2]-left)/12
    z *= .5*h
    return z


def potential(r, mu, angular):
    rr = r[:, None]**2
    return 3.75 + (angular + .75)/rr + 2.25*mu/rr**2


class Wave:
    """March both null domains without imposing an absorbing condition at the donor."""
    def __init__(self, n, replay=None):
        self.replay = replay
        ell = np.array([*ELLS, 2, 2, 1024])
        self.angular = ell*(ell+2)
        self.value = np.zeros((2, n+1, len(ell)))
        self.rate = np.zeros((4, *self.value.shape))
        self.receiver = np.zeros((n+1, len(ell)))
        self.shear = np.zeros_like(self.receiver)
        self.source = np.zeros(n+1)
        self.peak_share = 0.
        self.clock = np.zeros((n+1, 3))

        self.geometry = []
        self.previous = None
        self.last_wall = self.older_wall = self.oldest_wall = 0.

    def __call__(self, cut):
        k, h, scale = cut["k"], cut["h"], cut["scale"]
        s, start = cut["labels"][k], (1-cut["taper"])*cut["target"]
        a, R, E = cut["a"], cut["R"], cut["E"]
        g, v, beta = cut["g"], cut["v"], cut["beta"]
        metric, radius, A = cut["metric"], cut["radius"], cut["A"]
        hit, C, mass = cut["hit"], cut["C"], cut["mass"]
        self.clock[k, :2] = scale[k]/g, scale[k]/(beta-v)
        if k:
            b = self.clock[:, 1]
            self.clock[k, 2] = self.clock[k-1, 2] + h*(b[k-1]+b[k])/2
            if k == 2:
                self.clock[k, 2] = h*(b[0]+4*b[1]+b[2])/3
            elif k >= 3:
                self.clock[k, 2] -= h*(3*b[k]-7*b[k-1]+5*b[k-2]-b[k-3])/24
        if s <= start - 1.e-4:
            return
        if radius[0] >= R or np.min(A) <= 0:
            raise ArithmeticError("Incomplete gap")
        # q is the evenly spaced index times h. r_q = f(d tau/dq)/(2A).
        vol = metric*self.clock[:k+1, 0]/(4*A*C)
        if s <= start + .0001:
            prim = integrate(vol/radius**2, h)
            span = .5*(1/R-1/a)
            self.geometry.append([s, cut["w"], span/cut["bp"],
                                  prim[-1]-hit(prim), span/C[-1], g, a, R, cut["t"]])
        if s <= start:
            return
        if self.previous is None:
            self.previous = k-1
        lo = max(0, np.searchsorted(radius, R)-4)
        begin = self.previous
        # Interior inward rays labelled by the donor cut where they started.
        # Integrate along Z with X(s)=Z(s)-2 arctan R. Stop before any center return.
        Z = self.clock[begin:k+1, 2]
        angle = np.arctan(R) + .5*(Z-Z[-1])
        if angle[0] <= 0:
            raise ArithmeticError("Center boundary required")
        ri = np.tan(angle)
        iw = ((1+ri**2)*self.clock[begin:k+1, 1]/(4*(beta+v)))[:, None]
        W_i = iw*potential(ri, 0., self.angular)
        W_g = vol[lo:, None]*potential(radius[lo:], mass[lo:, None], self.angular)
        self.peak_share = max(self.peak_share, cut["heat"]/E)
        self.source[k] = cut["heat"]/R**3
        drive = np.full(len(self.angular), self.source[k])
        drive[-3] = 0.
        if self.replay is not None:
            drive[-2:] = self.replay[k]
        # Advance two arrays. The gap side has a new point at the receiver.
        # The interior side has a new point at the donor, given by continuity.
        old = self.value[:, :k]
        rates = self.rate[:, :, :k]
        trial = self.value[:, :k+1].copy()
        pred = (55*rates[0]-59*rates[1]+37*rates[2]-9*rates[3])/24
        pred[:, -3] = (23*rates[0, :, -3]-16*rates[1, :, -3]+5*rates[2, :, -3])/12
        pred[:, -2] = 1.5*rates[0, :, -2]-.5*rates[1, :, -2]
        pred[:, -1] = rates[0, :, -1]
        trial[:, :k] = old + h*pred
        trial[0, k] = old[0, -1] + h*self.last_wall
        cur = np.zeros_like(trial)
        for it in range(3):
            donor = hit(trial[0])
            trial[1, k] = donor
            # Empty data on and ahead of the first inward front.
            inte = integrate(W_i*trial[1, begin:], h)
            cur[1, begin:] = -inte
            start_rate = -inte[-1] + 3*R**1.5*drive + 1.5*E/R**3*donor
            gap_int = integrate(W_g*trial[0, lo:], h)
            cur[0, lo:] = start_rate - (gap_int - self.hit_local(radius, R, lo, gap_int))
            wall = 2*cur[0, k] + 1.5*(1+cut["e"])/g*trial[0, k]
            if it == 2:
                break
            corr = (9*scale[k]*cur[:, :k]+19*rates[0]-5*rates[1]+rates[2])/24
            corr[:, -2] = (5*scale[k]*cur[:, k-2]+8*rates[0, :, -2]-rates[1, :, -2])/12
            corr[:, -1] = .5*(scale[k]*cur[:, k-1]+rates[0, :, -1])
            trial[:, :k] = old + h*corr
            trial[0, k] = old[0, -1] + h*(9*scale[k]*wall+19*self.last_wall
                                         -5*self.older_wall+self.oldest_wall)/24
        self.value[:, :k+1] = trial
        self.rate[1:, :, :k+1] = self.rate[:-1, :, :k+1]
        self.rate[0, :, :k+1] = cur*scale[k]
        self.oldest_wall, self.older_wall, self.last_wall = (
            self.older_wall, self.last_wall, scale[k]*wall)
        self.receiver[k] = trial[0, k]/a**1.5
        self.shear[k] = g*wall/a**1.5 - 1.5*cut["H"]*self.receiver[k]


    @staticmethod
    def hit_local(radius, R, lo, z):
        i = np.searchsorted(radius, R)-2
        if i < lo or i+4 > len(radius):
            raise ArithmeticError("No interpolation stencil")
        a,b,c,d = radius[i:i+4]-R
        weights = (-b*c*d/((a-b)*(a-c)*(a-d)), -a*c*d/((b-a)*(b-c)*(b-d)),
                   -a*b*d/((c-a)*(c-b)*(c-d)), -a*b*c/((d-a)*(d-b)*(d-c)))
        return np.dot(weights, z[i-lo:i-lo+4])


def run(n, sign, replay=None, p=0):
    wave = Wave(n, replay)
    bg = background(n, sign, wave, p)
    return wave, bg


def extrema(t, wave, slope):
    keep = slice(np.searchsorted(t, .012)-1, np.searchsorted(t, .016)+1)
    pp = CubicHermiteSpline(t[keep], wave[keep], slope[keep], extrapolate=False)
    roots = pp.derivative().roots()
    return max((float(pp(x)), -float(x)) for x in [*roots, .012, .016]
               if .012 <= x <= .016)


def summarize(n, sign, p, wave, bg):
    history = bg["history"]
    s, t = history[:, :2].T
    y = wave.receiver
    dy = wave.shear
    start = bg["target"]*(1-1/3)
    geometry = np.asarray(wave.geometry)
    _, w, lower, I, upper, g, a, R, tau = CubicSpline(
        geometry[:, 0], geometry)(start)
    if not lower <= I <= upper or abs(w) < 1.e-3:
        raise ArithmeticError("Inconsistent leading edge")
    if np.any(y[:, -3]) or np.any(dy[:, -3]) or np.any(y[s <= start]):
        raise ArithmeticError("Unexpected signal")
    if (bg["min_gap"] <= 0 or bg["max_H"] >= 0 or bg["min_load"] < -1.e-11
            or max(bg["max_error"].values()) > 2.e-5 or bg["radial_error"] > 2.e-5
            or bg["line_energy_error"] > 1.5e-7):
        raise ArithmeticError("Background validation")
    fit = CubicHermiteSpline(t, y, dy, extrapolate=False)
    edge = dict(s=start, tau=tau, w=w, g=g, I=I, lower=lower, upper=upper,
                slope256=-66040*I/6, slope1024=-1050616*I/6)
    # Compare finite increments, without fitting a polynomial to the first samples.
    raw = CubicHermiteSpline(s, y, dy/history[:, 20, None])
    delta = 1.e-4
    x, u, v = raw(start+delta)[:3]
    edge.update(delta=delta, H2=x, secant256=(u/x-1)/delta, secant1024=(v/x-1)/delta,
                ratio=(u-x)/(v-x), limit=66040/1050616)
    heights, times = [], []
    for j, name in enumerate(COLUMNS):
        value, minus_t = extrema(t, y[:, j], dy[:, j])
        heights.append(value)
        times.append(-minus_t)
    result = dict(steps=n, sign=sign, p=p, front=edge, echo=bg["front"],
                  echo_received=float(CubicSpline(s,t)(bg["front"])),
                  peak_share=wave.peak_share, peak_time=times, peak_H=heights,
                  epoch=fit(EPOCH,1).tolist(), H_epoch=fit(EPOCH).tolist(),
                  cut=t[-1], H=y[-1].tolist(), shear=dy[-1].tolist())
    if n == 4096:
        grid = np.linspace(.012, .016, 81)
        result["curves"] = np.column_stack((grid, fit(grid)[:, [2, 7]],
                                           fit(grid,1)[:, [2, 7]])).tolist()
    return result


def score(fixed, free):
    rows = []
    for j in (3, 4):
        advance = free["peak_time"][j]-fixed["peak_time"][j]
        rows.append(dict(steps=fixed["steps"], p=fixed["p"], ell=ELLS[j],
                         earlier_by=advance, timing=advance >= .0004,
                         opposite=fixed["epoch"][j] < 0 < free["epoch"][j]))
    return rows


def calculate(steps):
    out = dict(columns=COLUMNS, epoch_tau=EPOCH, rows=[], predictions=[])
    for n in steps:
        for p in (0, 1):
            replay = None
            for sign in (-1, 1):
                wave, bg = run(n, sign, replay, p)
                row = summarize(n, sign, p, wave, bg)
                if sign == -1:
                    replay = wave.source
                    before = wave.receiver[bg["history"][:, 0] <= bg["front"]]
                else:
                    if not np.array_equal(wave.receiver[:len(before), :5], before[:, :5]):
                        raise ArithmeticError("Premature echo dependence")
                    out["predictions"].extend(score(out["rows"][-1], row))
                out["rows"].append(row)
                print(n, p, sign, row["epoch"][2:5], flush=True)
    return out


def compare(a, b, path=""):
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError(path)
        for key in a:
            compare(a[key], b[key], path+"/"+key)
    elif isinstance(a, list):
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            compare(x, y, path+f"/{i}")
    elif isinstance(a, float):
        tol = 1.e-21 if path.endswith("/front/H2") else 1.e-13
        if not np.isclose(a, b, rtol=2.e-7, atol=tol):
            raise ValueError((path, a, b))
    elif a != b:
        raise ValueError((path, a, b))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--fine", action="store_true", help="Separate 8192-step extension")
    args = ap.parse_args()
    records = calculate([8192] if args.fine else [2048,4096])
    if args.check:
        baseline = HERE / ("fine.json" if args.fine else "results.json")
        compare(json.loads(baseline.read_text()), records)
    with args.output.open("x") as fp:
        json.dump(records, fp, indent=2, allow_nan=False)
        fp.write("\n")
