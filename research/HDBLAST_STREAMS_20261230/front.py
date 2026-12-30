"""Outgoing Vaidya control and first return ray in the moving-shell gap.

Use Python 3.12 or later. No external libraries. The luminosity and surface
pressure ratio are piecewise linear in the emitter's proper time. Every RK4
step ends on or before the next input knot. This calculation has no bulk grid.
"""
import csv
from math import isfinite, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TENSION = 9/8
S0, R0, MASS0 = 1.8, 2., 8.


def read_launch(path):
    with Path(path).open(newline='') as f:
        rows = [tuple(float(d[name]) for name in ('u', 'L', 'w'))
                for d in csv.DictReader(f)]
    assert len(rows) == 4129
    for i, (u, L, w) in enumerate(rows):
        assert abs(u-i/8000) < 1e-12 and 0 <= L < float('inf') and isfinite(w)
    return rows


def emitter(s, y, m):
    A = sqrt(1+s*s+y*y)
    b = sqrt(A*A-m/s**2)
    sigma = m/(2*s**3*(A+b))  # (A-b)/(2s)
    assert b > abs(y) and sigma > 0
    return A, b, sigma


def receiver(R, rho, m, a):
    sigma = TENSION+rho
    k = sqrt(sigma*sigma-1-1/R**2+m/R**4)
    return k, a*R*(sigma+k)


def rhs(z, L, w, trace):
    s, y, m, R, rho, _, r, q = z[:8]
    A, b, sigma = emitter(s, y, m)
    a = 1/(b+y)
    k, C = receiver(R, rho, m, a)
    assert R > s and C > 0 and k > 0
    J = L/s**3
    jr = L/(R**3*C*C)
    # The outgoing Vaidya solution has B=0, m=m_s and a=a_s everywhere.
    # Positive normal pressure equals outward net flux on both surfaces.
    dy = A*(3*b*w/s - J/sigma - 2*sigma)-s
    dm = -4*(b+y)*L
    dR = C*R*k
    drho = 2*C*jr-4*C*k*rho
    # Propagate the leading return from the initial receiver event.
    # q is the derivative of ray radius with respect to launch label at
    # fixed u. Its arrival value determines the derivative of return time.
    if trace:
        dr = -.5*a*(1+r*r-m/r**2)
        dq = -a*(r+m/r**3)*q
    else:
        dr = dq = 0.
    # Differential junction checks and separate local energy integrals.
    dsigma = -J-3*y*(1+w)*sigma/s
    dk = C*(1/R**2-2*m/R**4-4*(TENSION+rho)*rho-2*jr)
    return (y, dy, dm, dR, drho, C, dr, dq, dsigma, dk,
            L, 3*s*s*y*w*sigma, 2*L/C, rho*R*R*dR)


def shift(z, dt, slope):
    return tuple(x+dt*d for x, d in zip(z, slope))


def step(z, dt, L, w, dL, dw, trace):
    a = rhs(z, L, w, trace)
    b = rhs(shift(z, dt/2, a), L+dL/2, w+dw/2, trace)
    c = rhs(shift(z, dt/2, b), L+dL/2, w+dw/2, trace)
    d = rhs(shift(z, dt, c), L+dL, w+dw, trace)
    return tuple(x+dt*(i+2*j+2*k+l)/6 for x, i, j, k, l in zip(z, a, b, c, d))


def solve(refine=1, path=ROOT/'launch.csv'):
    """One absorbing-wall control. All energies are per solid angle."""
    assert isinstance(refine, int) and refine > 0
    rows = read_launch(path)
    _, b0, sigma0 = emitter(S0, 0., MASS0)
    k0, C0 = receiver(R0, 0., MASS0, 1/b0)
    q0 = C0*R0*k0 + .5*(1+R0**2-MASS0/R0**2)/b0
    z = (S0, 0., MASS0, R0, 0., 0., R0, q0, sigma0, k0, 0., 0., 0., 0.)
    event = None
    closure = 0.
    for (u, L, w), (end, last_L, last_w) in zip(rows, rows[1:]):
        dt, dL, dw = (end-u)/refine, (last_L-L)/refine, (last_w-w)/refine
        for j in range(refine):
            here = L+j*dL, w+j*dw
            after = step(z, dt, *here, dL, dw, event is None)
            if event is None and after[6] <= after[0]:
                # Reintegrate fractional steps on the same linear input segment.
                lo, hi = 0., 1.
                for _ in range(50):
                    f = (lo+hi)/2
                    trial = step(z, f*dt, *here, f*dL, f*dw, True)
                    if trial[6] > trial[0]:
                        lo = f
                    else:
                        hi = f
                s, y, m, R, _, tau, r, q = trial[:8]
                _, b, _ = emitter(s, y, m)
                assert abs(s-r) < 1e-12 and q > 0
                event = dict(front=u+(j+f)*dt, front_s=s, front_R=R,
                             front_tau=tau, front_slope=2*q/(b+y))
            z = after
            s, y, m, R, rho, tau, _, _, sig_int, k_int, out, ws, received, wr = z
            _, b, sigma = emitter(s, y, m)
            k, C = receiver(R, rho, m, 1/(b+y))
            closure = max(closure, abs(sig_int-sigma), abs(k_int-k),
                          abs(s**3*sigma-S0**3*sigma0+out+ws),
                          abs(R**3*rho-received+wr))
    assert event is not None
    return dict(event, u=rows[-1][0], s=s, y=y, m=m, Sigma=sigma, R=R, k=k,
                rho=rho, tau=tau, C=C, launched=out, source_work=ws,
                deposited=received, receiver_work=wr, closure=closure)


def main():
    last = None
    for refine in (1, 2, 4):
        row = solve(refine)
        print('substeps', refine)
        for key, value in row.items():
            print(key, format(value, '.15g'))
        assert row['closure'] < 1e-9
        if last is not None:
            diff = max(abs(row[key]-last[key]) for key in row)
            print('max change', format(diff, '.6g'))
            assert diff < 1e-8
        last = row


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
