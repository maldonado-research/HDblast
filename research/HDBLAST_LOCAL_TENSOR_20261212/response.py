"""Full-spectrum echo test for 47 radii and two profile variations at three radii."""
import argparse
import json
from math import comb
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre


HERE = Path(__file__).resolve().parent
CASES = [(r, 1.) for r in range(1000, 1461, 10)] + [
    (r, alpha) for alpha in (.75, 1.25) for r in (1000, 1230, 1460)]
ELLS = np.arange(256, 98305, 256) - 1
WINDOWS = {"early": (.0136125, .01375, .0138875),
           "late": (.016137, .01630, .016463)}


def spectra(nodes):
    """Vectorize the differenced recurrence in weights.py over the profiles."""
    module = runpy.run_path(str(HERE/"weights.py"))
    a, alpha = np.array(CASES).T[:, :, None]
    a = a/1e6
    x, w = roots_legendre(nodes)
    t = (x + 1)/2
    w = w*a/2
    chi, h = a*t, 1/(1-t*t)
    s = np.sin(chi)
    f = s*s*np.exp(alpha*(1-h))
    fp = f*(2/np.tan(chi) - 2*alpha*t*h*h/a)
    norm = np.sum(w*(3*f*f + .5*(s*fp)**2), axis=1)
    integ = w*s**4*f
    poly, diff = np.ones_like(s), np.zeros_like(s)
    u = 4*np.sin(chi/2)**2
    out = []
    for ell in range(2, int(ELLS[-1])+1):
        if (ell + 1) % 256 == 0:
            y = np.sum(integ*poly, axis=1)
            out.append(np.sqrt(module["scaled_weight"](ell)/(225*np.pi*norm))*y)
        diff = ((ell-2)*diff-(ell+1)*u*poly)/(ell+4)
        poly += diff
    result = np.array(out)
    for col in (0, 23, 46):
        dense = module["weights"](CASES[col][0]/1e6, nodes, int(ELLS[-1]))
        np.testing.assert_allclose(result[:, col]**2, dense[ELLS], atol=2e-16, rtol=1e-9)
    # Independent normalization and direct trigonometric projection.
    direct = np.column_stack([direct_coefficients(r/1e6, alpha) for r, alpha in CASES])
    np.testing.assert_allclose(result, direct, rtol=0, atol=1e-12)
    return result


def direct_coefficients(a, alpha):
    """Differentiate sin(n chi)/sin(chi) twice with respect to cos(chi)."""
    x, w = roots_legendre(256)
    t = (1+x)/2
    w = .5*a*w
    r = a*t
    v = np.exp(-alpha*t*t/(1-t*t))
    vp = -v*2*alpha*t/(1-t*t)**2/a
    s, c = np.sin(r), np.cos(r)
    norm = np.sum(w*s**6*(4*v*v+.5*vp*vp))
    n = (ELLS[:, None]+1).astype(float)
    core = ((1-n*n)*s*s+3*c*c)*np.sin(n*r) - 3*n*s*c*np.cos(n*r)
    return (core @ (w*v*s))/np.sqrt(np.pi*norm*(n.ravel()**2-4))


def quadratures(w):
    if len(w) == len(ELLS)//2:
        return {"all": 512*w, "half": 512*w*(ELLS[1::2, None] < 49152),
                "quarter": 512*w*(ELLS[1::2, None] < 24576)}
    return {name: factor*w*mask[:, None] for name, factor, mask in (
        ("all", 256, ELLS > 0), ("even", 512, (ELLS+1) % 512 == 0),
        ("odd", 512, (ELLS+1) % 512 != 0), ("half", 256, ELLS < 49152),
        ("quarter", 256, ELLS < 24576))}


def product(x, y, w):
    """Integrated Bernstein coefficients of a weighted product on each segment."""
    m, n = len(x)-1, len(y)-1
    z = np.zeros((m+n+1, len(x[0]), w.shape[1]))
    for i in range(m+1):
        for j in range(n+1):
            z[i+j] += (comb(m, i)*comb(n, j)/comb(m+n, i+j))*((x[i]*y[j])@w)
    return z


def controls(fit, times):
    start, center, end = times
    knots = np.r_[start, fit.x[(start < fit.x) & (fit.x < end)], end]
    h = np.diff(knots)[:, None]
    z, d = fit(knots), fit(knots, 1)
    a = [z[:-1], z[:-1]+h*d[:-1]/3, z[1:]-h*d[1:]/3, z[1:]]
    # Derivative of the cubic on the clipped segment in the quadratic basis.
    b = [d[:-1], 3*(z[1:]-z[:-1])/h - d[:-1] - d[1:], d[1:]]
    return a, b


def mixtures(fit, coeffs, sign):
    """All cross terms for nonnegative mixtures. Also subtract two profiles."""
    a, b = controls(fit, WINDOWS["late"])
    i, j = np.triu_indices(len(CASES))
    weights = coeffs[:, i]*coeffs[:, j]
    # Last column is the square of the difference, without renormalization.
    weights = np.column_stack([weights, (coeffs[:, 0]-coeffs[:, 46])**2])
    results = {}
    for key, w in quadratures(weights).items():
        z = product(a, b, w)
        aligned = -sign*z[:, :, :-1]
        delta = z[:, :, -1]
        results[key] = dict(min_aligned=float(aligned.min()),
                            min_difference=float(delta.min()),
                            max_difference=float(delta.max()),
                            center_difference=float((fit(.0163)*fit(.0163, 1)) @ w[:, -1]))
    return results


def analyze(fit, times, weights):
    a, b = controls(fit, times)
    w = np.hstack(list(weights.values()))
    power = product(a, a, w)
    rate = product(a, b, w)
    k = (np.arange(1, 6)/6)[:, None, None]
    elevated = np.concatenate([rate[:1], k*rate[:-1] + (1-k)*rate[1:], rate[-1:]])
    if not np.all(power > 0):
        raise ArithmeticError("Cannot divide by the Bernstein denominator")
    growth = elevated/power
    spans = np.split(growth, len(weights), axis=-1)
    lower = np.min(growth, axis=(0,1)).reshape(len(weights), -1)
    upper = np.max(growth, axis=(0,1)).reshape(len(weights), -1)
    differences = {key: float(np.max(abs(x-spans[0]))) for key, x in zip(weights, spans)}
    raw = (fit(times)*fit(times, 1)) @ weights["all"]
    result = []
    for i, (r, alpha) in enumerate(CASES):
        result.append(dict(radius_microrad=r, exponent=alpha,
                           min_growth=lower[0, i], max_growth=upper[0, i],
                           scaled_rate_at_three_times=raw[:, i].tolist()))
        if "even" in weights:
            result[-1].update(disjoint_min=float(lower[1:3, i].min()),
                              disjoint_max=float(upper[1:3, i].max()))
    return dict(segments=len(a[0]), max_coefficient_ratio_change=differences,
                cases=result)


def compute(path, steps, p, sign, weights, coeffs):
    with np.load(path) as rec:
        if tuple(int(rec[k]) for k in ("steps", "p", "sign")) != (steps, p, sign):
            raise ValueError("Wrong history")
        np.testing.assert_array_equal(rec["ell"], ELLS[1::2] if steps==8192 else ELLS)
        fit = CubicSpline(rec["t"], rec["h"]*1e6, extrapolate=False)
        diagnostics = {k: float(abs(rec[k]).max()) for k in
                       ("jump", "wall", "buffer", "rate_error", "cfl", "min_speed", "reach")}
        half = {k: float(abs(rec[k][:len(rec["ell"])//2]).max()) for k in
                ("jump", "wall", "buffer", "rate_error")}
    out = dict(steps=steps, p=p, sign=sign, last_cut_checks=diagnostics,
               last_cut_through_49152=half)
    out["mixtures"] = mixtures(fit, coeffs, sign)
    for name, times in WINDOWS.items():
        out[name] = analyze(fit, times, weights)
    return out


def calculate(work, steps, coeffs=None):
    if coeffs is None:
        coeffs = spectra(192)
    if steps == 8192:
        coeffs = coeffs[1::2]
    weights = quadratures(coeffs**2)
    totals = {key: np.sum(w, axis=0).tolist() for key, w in weights.items()}
    rows = [compute(work/f"{steps}-{p}-{s}.npz", steps, p, s, weights, coeffs)
            for p in (0, 1) for s in (-1, 1)]
    return dict(steps=steps, windows=WINDOWS, weight_sums=totals, rows=rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("steps", type=int, choices=(2048, 4096, 8192))
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    data = calculate(args.work, args.steps)
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
