"""Exact prescribed wall energy current in a frozen five-dimensional exterior."""
from fractions import Fraction as Q
from math import pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.interpolate import CubicSpline

if not __debug__:
    raise SystemExit("Enable assertions")

E = 1.8
A = sqrt(1+E**2)
B = sqrt(1+E**2-8/E**2)
SI = (A-B)/(2*E)
G = 3*A/E-E/A
RESERVE = 5e-6


def shell(t):
    u = np.minimum(t, .1)
    w = np.sin(5*pi*u)**2
    xi = u/2-np.sin(10*pi*u)/(20*pi)+(t-u)
    sigma = G/(8+(G/SI-8)*np.exp(G*xi))
    j0 = sigma*(G-8*sigma)
    k = E/(6*(A-2*E*sigma))
    return sigma, w*j0, j0, k


def f(r):
    return 1+r*r-8/r**2


def run(indices, steps, end=.12):
    """Return time grid, work store and power-normalized force deficit at t>0."""
    assert steps%6 == 0
    t = np.linspace(0., end, steps+1)
    h = end/steps
    d = h/4
    sigma, flux, j0, k = shell(t)
    ell = np.array(indices, dtype=float)**2-1
    mu2 = ell/E**2
    # Proper wall time and x where r_x=f/B. Evolve u=t-x, w=t+x.
    geom = solve_ivp(lambda x, r: f(r)/B, (0., end), [E], method="DOP853",
                     rtol=1e-13, atol=1e-14, t_eval=np.linspace(0.,end,2*steps+1))
    assert geom.success
    r = geom.y.T
    drift = 3*f(r)/(B*r)
    mass = f(r)*ell/(B*r)**2
    # psi_tt-psi_xx = Q. R=psi_t-psi_x and L=psi_t+psi_x.
    # In each mode separately, trapezoids for 2R_w=2L_u=Q and 2psi_w=L.
    R, L, P, Q = np.zeros((4, steps+1, len(ell)))
    v, F, psi = np.zeros((3, steps+1, len(ell)))
    # On the wall eliminate both trapezoidal endpoint terms and set vF=J.
    av, af = 1+2*d*d*mu2, 1-d*drift[0]
    assert af>0
    for level in range(2,2*steps+1):  # i+j=level, u=i*h, w=j*h
        if level%2 == 0:
            i = level//2
            z = psi[i-1]+2*d*v[i-1]
            c = L[i-1]+d*(Q[i-1]-mu2*z)
            root = np.sqrt(c*c+4*av*af*flux[i])
            v[i], F[i] = (root+c)/(2*av), (root-c)/(2*af)
            L[i], R[i] = v[i]-F[i], v[i]+F[i]
            P[i] = psi[i] = z+2*d*v[i]
            Q[i] = -drift[0]*F[i]-mu2*P[i]
            assert np.max(abs(L[i]-L[i-1]-d*(Q[i]+Q[i-1])))<1e-12
        m = (level-1)//2
        if m:
            sl = slice(1,m+1)
            cols = slice(level-2,level-2*m-1,-2)
            a, b = drift[cols], mass[cols]
            rp = R[sl]+d*Q[sl]
            lp = L[:m]+d*Q[:m]
            ph = P[sl]+d*(L[sl]+lp)
            q = (a*(lp-rp)/2-b*ph)/(1+d*d*b)
            R[sl], L[sl], P[sl], Q[sl] = rp+d*q, lp+d*q, ph+d*d*q, q
    assert np.max(abs(v*F-flux[:, None]))<1.e-12
    assert np.max(abs(simpson(v*F, x=t, axis=0)-(SI-sigma[-1])))<1e-10
    gap = (mu2*psi**2-(v-F)**2)/2
    pressure = (F**2+v**2-mu2*psi**2)/2
    assert np.max(abs(pressure+gap-flux[:,None]))<2e-12
    V = k[:,None]*(j0[:,None]-pressure)
    assert np.all(V<sigma[:,None]/2)
    return t, V, gap[1:]/flux[1:,None]


def first(t, y, floor):
    hits = CubicSpline(t,y-floor).roots(extrapolate=False)
    return hits[0] if hits.size else np.nan


def table(indices, steps):
    t, V, deficit = run(indices, steps)
    top = 5*steps//6
    print(steps, 'steps')
    print('n  t_reserve  t_zero  min_V_through_ramp  V_at_0.1  V_at_0.12  deficit_at_0.1')
    rows = []
    for n, work, dist in zip(indices, V.T, deficit.T):
        row = (first(t,work,RESERVE), first(t,work,0.), work[:top+1].min(),
               work[top],work[-1],dist[top-1])
        print(n, *(f"{x:.11g}" for x in row))
        rows.append(row)
    return np.array(rows)


def reduced(indices, steps):
    """March in w using only the rescaled field and its characteristic integral."""
    t = np.linspace(0., .12, steps+1)
    h = t[1]
    rr = solve_ivp(lambda _,r:f(r)/B, (0.,.06), [E], t_eval=t/2,
                   rtol=2e-13, atol=1e-14)
    assert rr.success
    r = rr.y.T
    ell = np.asarray(indices)**2-1
    U = f(r)/B**2*(ell/r**2+1.5*(2*r+16/r**3)/r+.75*f(r)/r**2)
    psi, v, force = np.zeros((3, steps+1, len(ell)))
    _, j, j0, k = shell(t)
    C = 1.5*B/E+h*U[0]/4
    # Integral in u of U times chi at each u up to the preceding wall point.
    old = np.zeros_like(psi)
    chi = np.zeros_like(psi)
    for m in range(1,steps+1):
        slope = U[m:0:-1]
        p = chi[:m]-h/8*old[:m]
        # Solve the triangular trapezoidal equation by fixed point iteration.
        now = old[:m].copy()
        for _ in range(6):
            y = slope*(p-h/8*now)
            now[1:] = np.cumsum(y[1:]+y[:-1],axis=0)*(h/2)
        chi[:m] = p-h/8*now
        tail = now[m-1]+h/2*U[1]*chi[m-1]
        base = psi[m-1]+h/2*v[m-1]
        c = -C*base-tail/2
        a = 1+h/2*C
        v[m] = (c+np.sqrt(c*c+4*a*j[m]))/(2*a)
        psi[m] = chi[m] = base+h/2*v[m]
        old[:m] = now
        old[m] = tail+h/2*U[0]*psi[m]
        force[m] = v[m]+1.5*B/E*psi[m]+old[m]/2
    assert np.max(abs(v*force-j[:,None]))<1e-12
    return k[:,None]*(j0[:,None]-(force**2+v**2-ell*psi**2/E**2)/2)


def bounds():
    """Verify arithmetic constants for the continuous ramp proof as rationals."""
    e, T = Q('1.8'), Q('.1')
    a, aa, b, bb = map(Q, ('2.0591','2.0592','1.3307','1.3308'))
    assert a*a<1+e*e<aa*aa and b*b<1+e*e-8/e**2<bb*bb
    g, gg = 3*a/e-e/a, 3*aa/e-e/aa
    s, ss = (a-bb)/(2*e), (aa-b)/(2*e)
    j, jj = Q('.189'), Q('.205')
    lo = s-T*jj
    assert gg*gg/32<jj and 16*lo>gg and ss*(g-8*ss)>j and 16*ss-g<1
    assert lo>Q('.181') and Q('.2')<e/(6*(aa-2*e*lo))<e/(6*b)<Q('.226')
    R, M = Q('1.9'), Q('11.3')
    fr = 1+R**2-8/R**2
    assert R**4<24 and fr/b*T/2 < R-e
    assert fr/b**2*(8/e**2+3*(2*e+16/e**3)/(2*e)+3*fr/(4*e**2))<M
    assert 3*(2*e+16/e**3)/(2*e)>5 and M*M*T**2/8<5
    c, D = Q('1.11'), M*T**2/16
    assert 3/e**2<(3*b/(2*e))**2<(3*bb/(2*e))**2<c*c
    assert D<Q('.008') and T*(c+M*T/(2*(1-D)))<Q('.17')
    amax, vmin, ratio = Q('7.12'), Q('4.34'), Q('1.45')
    assert (5*Q('3.142'))**2*jj<amax**2 and vmin**2<100*j
    assert vmin-(c+M*T/2)*amax*T/4>4
    assert c+M*amax*T/24<ratio
    assert Q('.2')*(8/e**2-ratio**2)*(2*Q('.09')**2)**2/2>Q('.000009')
    assert Q('.2')*j*Q('.01')>Q('.000009')
    assert Q('.226')*(jj+(8/e**2)*(amax*T**2/2)**2/2)<Q('.047')<lo/2
    print("Continuous estimate constants passed")


if __name__ == '__main__':
    bounds()
    low = [1,2,3]
    scan = low+[4,8,16,32,64,128,256]
    rows = [table(scan,n) for n in (240,480,960)]
    for row in rows:
        assert np.all(row[:2,0]<row[:2,1]) and np.all(row[:2,1]<.1)
        assert np.all(np.isnan(row[2:,:2])) and np.all(row[2:,2]>7e-5)
    for n in (1920,3840):
        rows.append(table(low,n))
    hits = np.array([row[:2,:2] for row in rows])
    changes = np.max(abs(np.diff(hits,axis=0)),axis=(1,2))
    print('Crossing grid changes', changes)
    assert changes[-1]<4e-10 and np.all(np.diff(changes)<0)
    end = np.array([row[:3,3] for row in rows])
    delta = np.max(abs(np.diff(end,axis=0)),axis=1)
    assert np.all(abs(delta[:-1]/delta[1:]-4)<.01)
    print('End of ramp store changes',delta)
    checks = []
    for n in (240,480,960):
        checks.append(np.max(abs(reduced(low,n)-run(low,n)[1])))
    print('Sup discrepancy of independent store calculations',checks)
    assert np.all(abs(np.array(checks[:-1])/checks[1:]-4)<.02)
    assert checks[-1]<1e-8
