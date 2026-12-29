"""Independent oscillator-basis calculation of the pure-field energy cost."""
import argparse
import csv
import math
import os
from pathlib import Path

if __name__ == "__main__":
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_hermite


ROOT = Path(__file__).resolve().parent
RUNS = ("B10_low", "B10_base", "B10_high", "B10_fine")
SIZES = ((16, 16., 384), (32, 20., 768), (48, 24., 1536))


def read(name):
    with (ROOT/name).open(newline="") as f:
        return list(csv.DictReader(f))


def trial(n, g):
    """Expectation in a correlated wavefunction with a Gaussian pump marginal."""
    T, L, s = 0.0327, 0.464, 0.0193

    def energy(y):
        t = np.asarray(y)[..., None]**2
        r2 = n*n+g*g*(s+L*t)
        w = np.sqrt(n*n+g*g*t)
        r = np.sqrt(r2)
        cost = (r-w)**2/(4*r)+(g*g*L/r2)**2*t/16
        return cost@(n*n)

    def density(y):
        return energy(y)*math.exp(-y*y/(2*T))/math.sqrt(2*math.pi*T)

    half, err = quad(density, 0., math.inf, epsabs=2e-12, epsrel=2e-12)
    x, weight = roots_hermite(768)
    check = weight@energy(math.sqrt(2*T)*x)/math.sqrt(math.pi)
    assert err < 1e-10 and abs(2*half-check) < 1e-10
    return 1/(8*T)+(T-1)/2+2*half


def basis(nbasis, alpha, order, potential):
    """Columns are even Hermite functions with quadrature weights absorbed."""
    x, w = roots_hermite(order)
    x, w = x[w > 0], w[w > 0]
    h = np.empty((len(x), 2*nbasis))
    h[:, 0] = np.sqrt(w/np.sqrt(np.pi))
    h[:, 1] = np.sqrt(2)*x*h[:, 0]
    for k in range(1, 2*nbasis-1):
        h[:, k+1] = np.sqrt(2/(k+1))*x*h[:, k]-np.sqrt(k/(k+1))*h[:, k-1]
    f = h[:, ::2]
    assert np.max(abs(f.T@f-np.eye(nbasis))) < 1e-11
    t = x*x/alpha
    diagonal = alpha*(2*np.arange(nbasis)+0.5)
    hf = f*(diagonal + (potential(t)-0.5*alpha**2*t)[:, None])
    return f, hf


def spectrum(row, z):
    M = int(row["M"])
    n = np.arange(1., M+1)
    g, x, E, H = [float(row[k]) for k in ("g", "x", "E", "H")]
    assert len(z) == M and max(abs(z)) < 1 and g == 10
    Q = abs(1+z)**2/(2*n*(1-abs(z)**2))
    C = -z.imag/(1-abs(z)**2)

    def potential(t):
        w = np.sqrt(n*n+g*g*np.asarray(t)[..., None])
        mode = ((2*w*Q-1)**2+4*C*C)/(8*Q)
        return (t-1)/2+mode@(n*n)

    assert abs(potential(x*x)-(x*x-1)/2-E) < 1e-10
    # Global tangent in Y². Its first excited oscillator level bounds E_1 below.
    t0 = 0.075
    slope = 0.5+0.5*g*g*((n*n)@(Q-0.5/np.sqrt(n*n+g*g*t0)))
    assert slope > 0
    first = potential(t0)-slope*t0+1.5*math.sqrt(2*slope)
    reference = trial(n, g)
    rows = []
    for nbasis, alpha, order in SIZES:
        f, hf = basis(nbasis, alpha, order, potential)
        mat = f.T@hf
        assert np.max(abs(mat-mat.T)) < 1e-8
        values, vectors = np.linalg.eigh((mat+mat.T)/2)
        # Recompute the variance of the full operator, without projecting H psi.
        f, hf = basis(nbasis, alpha, 3072, potential)
        psi, hpsi = f@vectors[:, 0], hf@vectors[:, 0]
        norm = psi@psi
        mu = psi@hpsi/norm
        variance = np.linalg.norm(hpsi-mu*psi)**2/norm
        assert abs(mu-values[0]) < 1e-8 and mu < first
        lower = mu-variance/(first-mu)
        excess = lower-reference
        rows.append(dict(run=row["run"], M=M, size=nbasis, alpha=alpha, order=order,
                         rayleigh=mu, variance=variance, first_floor=first, temple=lower,
                         trial=reference, excess=excess, H=H, margin=excess-H))
    assert abs(rows[-1]["rayleigh"]-rows[-2]["rayleigh"]) < 1e-8
    assert rows[-1]["variance"] < 1e-8 and min(r["margin"] for r in rows) > 0.9
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    starts = {row["run"]: row for row in read("start.csv")}
    modes = read("modes.csv")
    rows = []
    for label in RUNS:
        m = [row for row in modes if row["run"] == label]
        assert [int(v["n"]) for v in m] == list(range(1, len(m)+1))
        z = np.array([complex(float(v["re"]), float(v["im"])) for v in m])
        rows.extend(spectrum(starts[label], z))
        print(label, "product, correlated trial, margin",
              *(round(rows[-1][key], 9) for key in ("rayleigh", "trial", "margin")))
    if args.write:
        with (ROOT/"spectrum.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    for current, saved in zip(rows, read("spectrum.csv"), strict=True):
        assert list(current) == list(saved)
        for key, value in current.items():
            if isinstance(value, str):
                assert saved[key] == value
            else:
                assert math.isclose(float(saved[key]), value, rel_tol=1e-9, abs_tol=1e-11)
    print("Oscillator basis checks passed", len(rows))


if __name__ == "__main__":
    main()
