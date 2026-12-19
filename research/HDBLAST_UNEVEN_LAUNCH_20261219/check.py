"""Check every linearized bulk Einstein equation on a saved quadrupole grid.

Run python3 -I -B check.py GRID.npz [GRID.npz ...]
Requires NumPy. The evolution code is neither imported nor executed.
"""
from itertools import product
from pathlib import Path
import argparse

import numpy as np


# The polar angle on S^3 is chi. Indices 0, 1, 2 on the base label u, x, chi.
# The other two directions are a round unit S^2 scaled by the field radius.
BASE = range(3)
STEP = 1e-20
COMPONENTS = ("uu", "ux", "uχ", "xx", "xχ", "χχ", "sphere")


def residuals(data, chi):
    """Compute Ric(g) + 4g - 6T in affine coordinates.

    Imaginary parts divided by STEP extract the first variation without
    subtracting nearly equal values. All angular derivatives are analytic.
    """
    H, R, J, D = (data[key] for key in ("H", "R", "J", "D"))
    m, w, psi, h = (1j * STEP * data[key] for key in ("m", "w", "psi", "h"))
    # The grid columns label ingoing characteristics v, with x_u|v=-H/2.
    def dx(f):
        return (f @ D.T) / J

    def du(f):
        return D @ f + H * dx(f) / 2

    s, c = np.sin(chi), np.cos(chi)
    # Y = 4 cos^2(chi) - 1. Its azimuthal Hessian eigenvalue is
    # cot(chi) Y' = -2(Y+1) on both unit-sphere tangent directions.
    Y = [1+2*np.cos(2*chi), -4*np.sin(2*chi), -8*np.cos(2*chi),
         16*np.sin(2*chi), 32*np.cos(2*chi)]
    g = np.zeros((3, 3, 3, *R.shape), dtype=complex)
    scale = []
    for k in BASE:  # k-th angular derivative, through order two
        zero_order = int(k == 0)
        g[k, 0, 0] = -H*zero_order - m*Y[k]
        g[k, 0, 1] = g[k, 1, 0] = -zero_order
        g[k, 0, 2] = g[k, 2, 0] = w*Y[k+1]
        g[k, 2, 2] = R**2 * (zero_order + 2*psi*Y[k] + 2*h*Y[k+2])
        scale.append(R * (zero_order + psi*Y[k] - 2*h*(Y[k]+zero_order)))
    radius = [s*scale[0], c*scale[0]+s*scale[1],
              -s*scale[0]+2*c*scale[1]+s*scale[2]]

    def jets(angular):
        f, fc, fcc = angular
        fu, fx = du(f), dx(f)
        first = np.array([fu, fx, fc])
        second = np.array([[du(fu), du(fx), du(fc)],
                           [dx(fu), dx(fx), dx(fc)],
                           [du(fc), dx(fc), fcc]])
        return first, second

    dr, ddr = jets(radius)
    r = radius[0]
    dg = np.zeros_like(g)
    ddg = np.zeros((3, *g.shape), dtype=complex)
    for i, j in product(BASE, repeat=2):
        dg[:, i, j], ddg[:, :, i, j] = jets(g[:, i, j])
    g = g[0]
    inv = np.linalg.inv(g.transpose(2, 3, 0, 1)).transpose(2, 3, 0, 1)

    # Christoffel symbols and derivatives, keeping u and x distinct.
    lower = (dg.transpose(1, 0, 2, 3, 4) + dg.transpose(1, 2, 0, 3, 4) - dg)/2
    gamma = np.einsum("ab...,bij...->aij...", inv, lower)
    dlower = (ddg.swapaxes(1, 2) + ddg.transpose(0, 2, 3, 1, 4, 5) - ddg)/2
    dlower -= np.einsum("pbc...,cij...->pbij...", dg, gamma)
    dgamma = np.einsum("ab...,pbij...->paij...", inv, dlower)
    ric = (np.einsum("kkij...->ij...", dgamma) - np.einsum("jkik...->ij...", dgamma)
           + np.einsum("kka...,aij...->ij...", gamma, gamma)
           - np.einsum("kja...,aik...->ij...", gamma, gamma))

    # Ricci tensor of g_base + r^2 dOmega_2^2, with unit-sphere Ricci = 1.
    hess = ddr - np.einsum("kij...,k...->ij...", gamma, dr)
    laplace = np.einsum("ij...,ij...->...", inv, hess)
    norm2 = np.einsum("ij...,i...,j...->...", inv, dr, dr)
    base = ric - 2*hess/r + 4*g
    base[0, 0] -= 6*(data["rho"] + 1j*STEP*data["delta_rho"]*Y[0])
    sphere = 1 - r*laplace - norm2 + 4*r**2

    # Normalize angular slots by their unperturbed lengths. Report both
    # orders of mixed components to catch numerical commutator errors.
    result = {}
    lengths = [1, 1, R]
    for i, j in product(BASE, repeat=2):
        name = "uxχ"[i] + "uxχ"[j]
        result[name] = base[i, j] / (lengths[i]*lengths[j])
    result["sphere"] = sphere / (R*s)**2
    return result


def norms(data):
    n = len(data["D"])
    inside = np.triu_indices(n)
    peak = np.zeros((2, len(COMPONENTS)))
    for chi in (0.67, 1.28):
        values = residuals(data, chi)
        for j, name in enumerate(COMPONENTS):
            keys = {name, name[::-1]} if len(name) == 2 else [name]
            for key in keys:
                z = values[key][inside]
                if not np.isfinite(z).all():
                    raise ArithmeticError("nonfinite residual")
                peak[0, j] = max(peak[0, j], abs(z.real).max())
                peak[1, j] = max(peak[1, j], abs(z.imag).max()/STEP)
    return peak


def controls():
    """An AdS coordinate change solves the linear equations. Added dust fails."""
    n = 17
    i = np.arange(n)
    t = 0.2*(1-np.cos(np.pi*i/(n-1)))
    weight = (-1.)**i
    weight[[0, -1]] *= 0.5
    D = (weight/weight[:, None])/(t[:, None]-t+np.eye(n))
    D -= np.diag(D.sum(axis=1))
    u, v = np.meshgrid(t, t, indexing="ij")
    R = np.tan(0.81+(v-u)/2)
    H = 1+R**2
    # Pull back exact vacuum by x -> x + eps u^3 Y, chi -> chi + eps u^2 Y'.
    vacuum = dict(D=D, J=H/2, H=H, R=R, m=2*R*u**3+6*u**2,
                  w=2*R**2*u-u**3, h=u**2, psi=u**3/R,
                  rho=np.zeros_like(R), delta_rho=np.zeros_like(R))
    if np.max(norms(vacuum)) > 1e-7:
        raise ArithmeticError("AdS gauge test failed")
    vacuum["delta_rho"] += 0.01
    if norms(vacuum)[1, 0] < 0.08:
        raise ArithmeticError("undetected stress perturbation")
    print("AdS gauge test and inconsistent stress control passed")


def validate(path):
    with np.load(path, allow_pickle=False) as f:
        if f["ell"].item() != 2:
            raise ValueError("requires a quadrupole grid")
        data = {key: f[key] for key in
                "D J H m w psi h R rho delta_rho".split()}
    n = len(data["D"])
    for key, v in data.items():
        if v.shape != (n, n) or not np.isfinite(v).all() or not np.isrealobj(v):
            raise ValueError(f"invalid field {key}")
    if n < 3 or np.min(data["J"]) <= 0 or np.min(data["R"]) <= 0:
        raise ValueError("invalid grid")
    peak = norms(data)
    print(f"{path.name}, {n} by {n} nodes")
    print("     order", *(f"{name:>10}" for name in COMPONENTS))
    for order, errors in zip(("background", "linear"), peak):
        print(f"{order:>10}", *(f"{x:10.3g}" for x in errors))
    return peak


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grids", type=Path, nargs="+")
    parser.add_argument("--tol", type=float, default=1e-6,
                        help="absolute tolerance per reported component")
    args = parser.parse_args()
    if not np.isfinite(args.tol) or args.tol <= 0:
        parser.error("--tol must be finite and positive")
    controls()
    for path in args.grids:
        if np.max(validate(path)) > args.tol:
            raise ArithmeticError(f"{path.name} exceeds tolerance {args.tol}")
