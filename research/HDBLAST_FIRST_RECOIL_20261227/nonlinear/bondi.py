"""Outgoing null evolution with a prescribed power and responsive pressure."""
import numpy as np
from math import pi, sin, exp, sqrt, hypot

e = 1.8
A = sqrt(1+e**2)
g = 3*A/e-e/A
si = (A-sqrt(A*A-8/e**2))/(2*e)
reserve = 5e-6


def drive(u):
    w = sin(5*pi*u)**2 if u < .1 else 1.
    xi = u/2-sin(10*pi*u)/(20*pi) if u < .1 else u-.05
    sigma = g/(8+(g/si-8)*exp(g*xi))
    J0 = sigma*(g-8*sigma)
    return A-2*e*sigma, w*J0, J0, sigma


def trap(y, dr):
    out = np.empty_like(y)
    out[0] = 0
    out[1:] = np.cumsum(y[1:]+y[:-1])*(dr/2)
    return out


def evaluate(u, state, x, lam, fixed):
    R, Y0, budget = state[:3]
    p = state[3:]
    D = R-e
    assert D > 0
    r = e+D*x
    dr = D/(len(x)-1)
    Y = Y0+trap(p, dr)
    rescale = (e/r)**1.5
    psi = rescale*Y
    radial = rescale*(p-1.5*Y/r)
    b, J, J0, sigma = drive(u)
    B = A-2*e*si if fixed else b
    a0 = 1/B
    m0 = e**2*(1+e**2-B**2)
    if fixed:
        a = a0+np.zeros_like(r)
        H = a*(1+r**2-m0/r**2)
        Hr = a*(2*r+2*m0/r**3)
    else:
        a = a0*np.exp(trap(2*r*radial**2, dr))
        corr = trap((a-a0)*(2*r+4*r**3)-2*lam*a*r*psi**2, dr)
        H = a0*(1+r*r-m0/r**2)+corr/r**2
        Hr = a*(2/r+4*r-2*lam*psi**2/r)-2*H/r
    potential = 1.5*Hr/r+(.75*H+a*lam)/r**2
    speed = (H-x*H[-1])/2
    assert min(speed) >= 0 and min(H) > 0
    # Second-order inward transport. Zero advective coefficient at outer face.
    pr = np.empty_like(p)
    pr[:-2] = (-3*p[:-2]+4*p[1:-1]-p[2:])/(2*dr)
    pr[-2] = (p[-1]-p[-2])/dr
    pr[-1] = 0
    dp = speed*pr+.5*(Hr*p-potential*Y)
    L = B*radial[0]
    root = hypot(L, 2*sqrt(J))
    v = (root+L)/2 if L >= 0 else (2*J/(root-L))
    assert abs(v*(v-L)-J) < 2e-15
    dR = -.5*H[-1]
    dY = v+(Y[-1]-Y0)*dR/D+trap(dp, dr)[-1]
    dpsi = rescale[-1]*(dY-1.5*Y[-1]*dR/R)
    dm = -4*R**3/a[-1]*dpsi**2-H[-1]*lam*R*psi[-1]**2
    err = R**2*(1+R**2-H[-1]/a[-1])-budget
    V = e/(6*b)*(J0-J+(lam*Y0**2/e**2-L**2)/2)
    assert 0 < sigma-V
    out = np.empty_like(state)
    out[:3] = dR, v, dm
    out[3:] = dp
    return out, (V, Y0, L, R, err, V/sigma)


def evolve(n, cells, fixed=False, duration=.1):
    lam = n*n-1
    steps = 2*cells
    x = np.linspace(0, 1, cells+1)
    z = np.zeros(cells+4)
    z[:3] = 2., 0., 8.
    dt = duration/steps
    history = []
    for i in range(steps+1):
        t = i*dt
        k1, data = evaluate(t, z, x, lam, fixed)
        history.append((t, *data))
        if i == steps:
            break
        k2, _ = evaluate(t+dt/2, z+dt*k1/2, x, lam, fixed)
        k3, _ = evaluate(t+dt/2, z+dt*k2/2, x, lam, fixed)
        k4, _ = evaluate(t+dt, z+dt*k3, x, lam, fixed)
        z += (k1+2*k2+2*k3+k4)*(dt/6)
    return np.array(history).T



def checks():
    # The independent control.py uses double-null quadrature on frozen gravity.
    frozen = [-.000121923994, -.000049350058, .00007135327]
    print("n, cells, final V, minimum sampled V, Y, L, R, max mass residual")
    for n in (1, 2, 3):
        values, mass = [], []
        for cells in (64, 128, 256, 512):
            t, V, y, L, r, err, ratio = evolve(n, cells)
            mass.append(max(abs(err)))
            values.append(V[-1])
            print(n, cells, *(float(k) for k in
                  (V[-1], min(V), y[-1], L[-1], r[-1], mass[-1])))
            assert min(r) > 1.875 and max(ratio) < .5
            if n == 3:
                assert min(V) > 6.49e-5 and 6.50e-5 < V[-1] < 6.51e-5
            else:
                assert V[-1] < 0
        dv = abs(np.diff(values))
        assert np.all((3.9 < dv[:-1]/dv[1:]) & (dv[:-1]/dv[1:] < 4.1))
        assert mass[-1] < 2e-11 and np.all(np.diff(mass) < 0)
        fixed_end = evolve(n, 256, fixed=True)[1, -1]
        assert abs(fixed_end-frozen[n-1]) < 1e-11
        print("Frozen endpoint, change with gravity", float(fixed_end),
              float(values[-1]-fixed_end))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    checks()
