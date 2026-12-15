"""Centered rectangular overlap and a three-dimensional subspace per block.

Run python3 -I -B spectrum.py with NumPy. The expansion test uses exact
rational inequalities. The spectral checks use floating point independently.
"""
from fractions import Fraction as F
from math import ceil, factorial, log1p, sqrt

import numpy as np


def monic_ratio(b, k):
    """Squared off-diagonal recurrence coefficient on the equally spaced grid."""
    x = [F(j, b-1)-F(1, 2) for j in range(b)]
    vectors = []
    for j in range(k+1):
        v = [t**j for t in x]
        for u, norm in vectors:
            alpha = sum(s*t for s,t in zip(v,u))/norm
            v = [s-alpha*t for s,t in zip(v,u)]
        vectors.append((v, sum(t*t for t in v)))
    return vectors[-1][1]/vectors[-2][1]


def exact():
    """Certify the constants, early injection and terminal energy contradiction."""
    delta, z = F("1e-4"), F(1, 4)
    mu, g, q0, N = F(".01"), F("5.1e-7"), 20, 160
    beta0, beta1 = F("1.477"), F("1.478")
    kappa2, kappa0 = 1-4*mu**2, F(".99979")
    assert kappa0**2 < kappa2 < 1
    upper = 1+delta/2
    ratio = upper/(1-delta/2)
    for b in (53,54):
        b3 = monic_ratio(b, 3)
        assert b3 == F(9*(b*b-9), 140*(b-1)**2)
        assert b3*upper**2*ratio**24 < F(".26")**2

    # Three per-block rotation terms, sqrt(2)<1.415 and ln(R)<=R-1.
    rotation = F(".00096")
    assert F("1.415")**2 > 2
    assert 3*F("1.415")*9*(ratio-1)/4 < rotation
    volume = F(2*(16**3-1), 3*N)/beta0
    assert volume*rotation < F(".012")

    rho = F(".525")
    leak = z**6/4032+3*z**4/640
    assert 3*F(".26")+2*N*upper**2*leak < 3*rho/2
    pre = F(9, N)+rotation/N+3*rho*mu**2*delta*255/(2*N*kappa0*g*q0)
    assert pre < F(".06")

    # Uniform upper comparison for J at t=a^(3/2), with outward rounding.
    J = F(400)
    for i in range(252):
        t = 1+F(i, 4)
        u = beta1*J/(kappa2*q0*t)
        rate = 2*kappa0*F(".88")/(3*q0)*(1+u/2)/(1+u+u*u/2)
        J = F(ceil(10**6*J/(1+rate/4)), 10**6)
    assert J < 123
    assert 3990-(F(10**4-1,4)-9)/(3*beta0) > 58**2

    def primitive(a):
        z = min(a, 16)
        return 3*z**5-5*z**3+2+5*(z*z-1)*(a**3-z**3)

    coefficient = F(".00436")
    assert rho*kappa2*mu**2/(5*N*beta0*g*q0) < coefficient
    a = 121
    flow = primitive(10)+F(20, 58)*(primitive(a)-primitive(10))
    loss = coefficient*delta*flow+F(".012")
    assert loss < F("339.38")
    dark = F(151, N)
    assert 2*dark*(399-4)-loss > 400
    floor = 2*dark*(399-123)-loss
    assert floor > 181
    assert (3*F(1, 8))**3*(3*beta0/2)*181**4 > (4*a)**3
    print("Rational checks passed. Decimal estimates")
    print(f"Pre-fill {float(pre):.8f}  J(16) {float(J):.6f}  "
          f"loss {float(loss):.6f}  count floor {float(floor):.6f}")


def columns(b, delta, w, k):
    """Stable basis and w derivative. w=p²/(p²+μ²), X=(h-h0)/(μ²Δ/h0)."""
    x = np.linspace(-.5,.5,b)
    c = x*(2+delta*x)
    t = 1+(1-w)*delta*c
    rt = np.sqrt(t)
    X = c/(rt+1)
    Xw = delta*c*c/(2*rt*(rt+1)**2)
    amp = (1+delta*x)/np.sqrt(rt)
    logw = delta*c/(4*t)
    V = np.column_stack([amp*X**j for j in range(k)])
    Vw = V*logw[:,None]
    for j in range(1,k):
        Vw[:,j] += j*V[:,j-1]*Xw
    return X, V, Vw


def check_spectrum(b, delta, w, z):
    X, V, _ = columns(b, delta, w, 5)
    v = V[:,0]/np.linalg.norm(V[:,0])
    U = np.linalg.qr(V)[0]
    phase = 2*z*(X-(X[0]+X[-1])/2)/(X[-1]-X[0])
    gamma = np.outer(v,v)*np.sinc((phase[:,None]-phase)/np.pi)
    eig = np.linalg.eigvalsh(gamma)
    # Reconstruct the Gram matrix by time quadrature, separately from sinc.
    t, weight = np.polynomial.legendre.leggauss(44)
    atoms = v[:,None]*np.exp(1j*np.outer(phase,t))
    direct = (atoms*weight)@atoms.conj().T/2
    assert np.linalg.norm(direct-gamma) < 1e-12
    assert abs(eig.sum()-1) < 1e-12 and eig[0] > -1e-12
    out = []
    for k in range(1,6):
        C = U[:,:k]
        Q = np.eye(b)-C@C.T
        outside = np.trace(Q@gamma)
        cross = np.linalg.norm(Q@gamma@C, ord='nuc')
        tail = eig[:-k].sum()
        bk = 2.**(1-k)/factorial(k)
        bound = (bk*z**k)**2/(2*k+1)
        off = bk*z**k/(k+1)
        if k % 2:
            off = min(off, bk*(1+.5/(k+1))*z**(k+1)/(k+2))
        assert -1e-12 < tail < outside+1e-12
        assert outside < bound+1e-12 and cross < off+1e-12
        jump = np.linalg.svd(Q@(X[:,None]*C), compute_uv=False)
        assert np.linalg.norm(jump[1:]) < 1e-12
        if k == 3 and delta <= 1.e-4:
            assert jump[0] < .26
        out.append((tail, outside, cross, jump[0]))
    return out


def path_length(b, delta, panels):
    """Nuclear norm of Q dP/dw P via a differentiated thin QR factorization."""
    values = []
    for j in range(panels+1):
        _, V, Vw = columns(b, delta, j/panels, 3)
        U, R = np.linalg.qr(V)
        dU = np.linalg.solve(R.T, Vw.T).T
        sv = np.linalg.svd(dU-U@(U.T@dU), compute_uv=False)
        assert sv[2] < 1e-12
        weight = 1 if j in (0,panels) else 4 if j%2 else 2
        values.append(weight*sv.sum())
    return sum(values)/(3*panels)


def diagnostics():
    n = 0
    for b in (53,54):
        for delta in (.1, 1e-4, 1e-8, 1e-12):
            for w in (0., .5, .999, 1.):
                for z in (.25, 1., 3., 8.):
                    check_spectrum(b, delta, w, z)
                    n += 1
            low, high = (path_length(b, delta, j) for j in (32,64))
            assert abs(low/high-1) < 1e-8
            assert high < sqrt(2)*9*log1p(delta/(1-delta/2))/4
            if b == 53 and delta == 1.e-4:
                print(f"Block 53, spread 1e-4, path length {high:.10g}")
    print(f"{n} matrices checked at five ranks each")
    print("Block 53, spread 1e-4, p=0 and Z=1")
    print("k   eigentail       projected trace     cross norm       mixing/d")
    for k, row in enumerate(check_spectrum(53, 1e-4, 0., 1.), start=1):
        print(k, *(f'{z:16.8g}' for z in row))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exact()
    diagnostics()
