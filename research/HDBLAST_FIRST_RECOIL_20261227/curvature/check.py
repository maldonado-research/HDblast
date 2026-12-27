"""Test the early shell force by null evolution on the frozen exterior."""
from math import sqrt
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.special import j1, roots_legendre

if not __debug__:
    raise SystemExit("Enable assertions")

E = 1.8
N = np.array([1, 2, 3])
LAMBDA = N*N-1
MU2 = LAMBDA/E**2


def f(r):
    return 1+r*r-8/(r*r)


B = sqrt(f(E))
C = 3*B/(2*E)
Z = C**2/MU2[2]
# Each row gives squared modal launch slopes, normalized to unit sum.
WEIGHTS = np.vstack([np.eye(3), [.2, .3, .5], [1-Z, 0., Z]])


def geometry(x, guide):
    if guide:
        return np.zeros((x.size, 1)), np.broadcast_to(MU2, (x.size, 3))
    sol = solve_ivp(lambda _, r: f(r)/B, (0, x[-1]), [E], t_eval=x,
                    method="DOP853", rtol=1e-13, atol=1e-14)
    assert sol.success
    r = sol.y.T
    return 3*f(r)/(B*r), f(r)*LAMBDA/(B*r)**2


def launch(T, steps, guide=False):
    """Advance psi_tt - psi_xx = A psi_x - V psi in the past of (T,0).

    u=t-x=i*h and w=t+x=j*h.  R=psi_t-psi_x, L=psi_t+psi_x,
    Q=A psi_x-V psi.  Then 2 R_w = 2 L_u = Q and 2 psi_w = L.
    """
    h = T/steps
    dt = h/4  # half the characteristic step, times trapezoid weight
    t = np.linspace(0., T, steps+1)
    A, V = geometry(np.arange(2*steps+1)*(h/2), guide)
    trace = .5*t[:, None]**2
    left = np.zeros((steps+1, N.size))
    R, L, P, Q = np.zeros((4, steps+1, N.size))
    # March at fixed k=i+j. The leading null front i=0 stays empty.
    for k in range(2, 2*steps+1):
        wall = k//2
        if k%2 == 0:
            # Trace velocity is t, so F=t-L there. Integrate L along u.
            lw = (L[wall-1]+dt*(Q[wall-1]-A[0]*t[wall]-V[0]*trace[wall]))/(1-dt*A[0])
            left[wall] = L[wall] = lw
            R[wall] = 2*t[wall]-lw
            P[wall] = trace[wall]
            Q[wall] = -A[0]*(t[wall]-lw)-V[0]*trace[wall]
        m = (k-1)//2
        if not m:
            continue
        # Incoming characteristics start at the two adjacent previous nodes.
        # Eliminate the endpoint Q algebraically from the trapezoidal rules.
        dest = slice(1, m+1)
        idx = slice(k-2, k-2*m-1, -2)
        a, v = A[idx], V[idx]
        rp = R[dest]+dt*Q[dest]
        lp = L[:m]+dt*Q[:m]
        pp = P[dest]+dt*(L[dest]+lp)
        q = (a*(lp-rp)/2-v*pp)/(1+dt**2*v)
        R[dest], L[dest], P[dest], Q[dest] = rp+dt*q, lp+dt*q, pp+dt**2*q, q
    # Integrate the difference directly to avoid cancellation of total fluxes.
    energy = simpson(t[:, None]*(t[:, None]-left), x=t, axis=0)
    gap = simpson((MU2*trace**2-left**2)/2, x=t, axis=0)
    assert np.all(energy>0)
    return -left[-1]/trace[-1], (WEIGHTS@gap)/(WEIGHTS@energy)/T**2


def guide_exact(T):
    """Check the flat product guide using its outgoing Bessel kernel."""
    s, w = roots_legendre(48)
    z = (1+s[:, None])/2
    mu = np.sqrt(MU2)
    return np.sum(w[:, None]/2*(1-z)**2*mu*j1(T*mu*z)/z, axis=0)


def run():
    target = (3/40)*(WEIGHTS@MU2-C**2)
    potential = MU2 + 3*(2*E+16/E**3)/(2*E) + 3*B**2/(4*E**2)
    slopes = np.r_[potential/6, -C*(WEIGHTS@potential)/48-3*C*target/8]
    print("Columns n=1,2,3 and mixtures 2:3:5 and tuned (n=3 fraction)", Z)
    print("Expected (F-v)/psi", C, "and (1-I/E)/T^2", target)
    times = .08/2**np.arange(12)
    rows = []
    for T in times:
        ratio, deficit = launch(T, 512)
        rows.append(np.r_[ratio, deficit])
        print(f"T {T:.10g}  (F-v)/psi", ratio, " (1-I/E)/T^2", deficit)
    rows = np.array(rows)
    error = abs(rows-np.r_[np.repeat(C, 3), target])
    rates = error[:-1]/error[1:]
    print("Final halving error ratios", rates[-1])
    extrapolated = 2*rows[-1]-rows[-2]
    print("Linear extrapolation", extrapolated)
    measured = np.diff(rows,axis=0)/np.diff(times)[:, None]
    slope_fit = 2*measured[-1]-measured[-2]
    print("Expected slopes",slopes)
    print("Fitted slopes",slope_fit)
    print("Slope error",abs(slopes-slope_fit))
    print("Tuned cubic coefficient at shortest time",rows[-1,-1]/times[-1])
    assert np.all(abs(rates[-1]-2)<1e-3)
    assert np.max(abs(extrapolated-np.r_[np.repeat(C,3),target]))<5e-9
    assert np.max(abs(slopes-slope_fit))<3e-6
    assert np.max(abs(rows[-1,-1]/times[-1]-slopes[-1]))<5e-6
    # Extrapolate in mesh size independently of the duration fit.
    fine = np.array([np.concatenate(launch(t,1024)) for t in times[-3:]])
    sharper = (4*fine-rows[-3:])/3
    derivative = np.diff(sharper,axis=0)/np.diff(times[-3:])[:,None]
    refined = 2*derivative[-1]-derivative[-2]
    print("Refined slope error",abs(slopes-refined))
    assert np.max(abs(slopes-refined))<2e-8
    for guide in (False, True):
        solutions = np.array([np.concatenate(launch(times[0], n, guide))
                              for n in (64, 128, 256, 512)])
        differences = np.max(abs(np.diff(solutions, axis=0)), axis=1)
        print("Guide" if guide else "Frozen exterior", "mesh changes", differences)
        assert np.all((differences[:-1]/differences[1:]>3.8) &
                      (differences[:-1]/differences[1:]<4.2))
        if guide:
            diff = abs(solutions[-1,:3]-guide_exact(times[0]))
            print("Guide Bessel discrepancy",diff)
            assert np.max(diff)<1e-7
    print("Extrapolation error",abs(extrapolated-np.r_[np.repeat(C,3),target]))


if __name__=="__main__":
    np.set_printoptions(precision=10)
    run()
