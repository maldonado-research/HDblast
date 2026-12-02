"""Bound the characteristic transfer while retaining local geometry and self-damping."""
import numpy as np


def coefficients(geometry):
    """Upper bounds for the signed diagonal and absolute off-diagonal coefficient."""
    xs = (np.array([-1., -np.sqrt(.2), np.sqrt(.2), 1.]) + 1)/2
    basis = np.column_stack(((1-xs)**3, 3*xs*(1-xs)**2, 3*xs**2*(1-xs), xs**3))
    coefs = np.einsum('ij,tcjk->tcik', np.linalg.inv(basis), geometry)
    # rx±u have cubic interpolants too. Bound their sum/difference directly.
    r, rx, u, n, nx = coefs.transpose(3, 0, 1, 2)
    eps = 128*np.finfo(float).eps
    def limits(x):
        low = x.min(axis=-1)
        high = x.max(axis=-1)
        lo = np.minimum(low[1:],low[:-1])
        hi = np.maximum(high[1:],high[:-1])
        pad = eps*np.maximum(1,np.maximum(abs(lo),abs(hi)))
        return lo-pad,hi+pad

    rlo,rhi = limits(r)
    nlo,nhi = limits(n)
    if rlo.min() <= 0 or nlo.min() <= 0:
        raise ValueError("No positive lower bound for radius or lapse")
    # These bounds on the positive ratio apply inside each space-time cell.
    ratio_lo = nlo/rhi
    ratio_hi = nhi/rlo
    def scaled(x):
        lo, hi = limits(x)
        return np.minimum(ratio_lo*lo, ratio_hi*lo), np.maximum(ratio_lo*hi, ratio_hi*hi)
    sum_lo, sum_hi = scaled(rx+u)
    diff_lo, diff_hi = scaled(rx-u)
    nx_lo, nx_hi = limits(nx)
    return dict(diagonal_i_upper=float((nx_hi+1.5*diff_hi).max()),
                diagonal_o_upper=float((-nx_lo-1.5*sum_lo).max()),
                source_i_from_o_upper=.5*float(np.maximum(abs(sum_lo), abs(sum_hi)).max()),
                source_o_from_i_upper=.5*float(np.maximum(abs(diff_lo), abs(diff_hi)).max()),
                potential_source_upper=float((2*nhi/rlo**3).max()),
                potential_integral_upper=float((nhi*rhi).max()), lapse_lower=float(nlo.min()))


def cap(geometry, depth, duration):
    a = coefficients(geometry)
    tau = depth/a["lapse_lower"]
    potential = a["potential_source_upper"]*duration*a["potential_integral_upper"]
    def integrated(rate):
        return np.expm1(tau*rate)/rate if rate else tau
    i = integrated(a["diagonal_i_upper"])
    o = integrated(a["diagonal_o_upper"])
    boundary = np.exp(tau*max(0.,a["diagonal_o_upper"]))
    matrix = np.array([[i*potential, i*(a["source_i_from_o_upper"]+potential)],
                       [boundary+o*(a["source_o_from_i_upper"]+potential), o*potential]])
    radius = float(max(abs(np.linalg.eigvals(matrix))))
    if radius >= 1:
        raise ValueError("Cannot bound gain by geometric series")
    solution = np.linalg.solve(np.eye(2)-matrix, [0.,boundary])
    return dict(I_peak_over_E_peak_upper=float(solution[0]), O_peak_over_E_peak_upper=float(solution[1]),
                bounding_matrix=matrix.tolist(), spectral_radius=radius, duration=duration,
                max_one_way_time=tau, coefficients=a)
