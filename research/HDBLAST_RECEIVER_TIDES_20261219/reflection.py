"""Check the first incident tidal slope against the earlier affine metric.

Run with Python 3.12+, NumPy, and the sibling study in the research tree.
The earlier grid stops short of the receiver. The final interval to first
reception uses the analytic transport in reflection.md.
"""
from pathlib import Path
from runpy import run_path

import numpy as np

PRIOR = Path(__file__).resolve().parents[1] / "HDBLAST_UNEVEN_LAUNCH_20261219"



def transfer_check(e, a1, A, sigma0, chi, coeff):
    """Propagate the derivative jump along the first inward characteristic."""
    g = 3*A/e-e/A
    t6 = 0.436969434986941768
    reply = 0.50490940702548449

    def rhs(u, state):
        r, _, jump = state
        sigma = g/(8+(g/sigma0-8)*np.exp(g*u))
        b = A-2*e*sigma
        bt = 2*e*sigma*(g-8*sigma)
        mu = e**2*(A*A-b*b)
        dr = -(1+r*r-mu/r**2)/(2*b)
        hx = 2*(r+mu/r**3+bt)/b
        return np.array([dr, -hx/2, (1.5*hx+dr/(2*r))*jump])

    def integrate(end, n):
        jump0 = 2*chi**3*coeff
        y = np.array([a1, 0., jump0])
        h = end/n
        for i in range(n):
            t = i*h
            k1 = rhs(t, y)
            k2 = rhs(t+h/2, y+h*k1/2)
            k3 = rhs(t+h/2, y+h*k2/2)
            k4 = rhs(t+h, y+h*k3)
            y += h*(k1+2*k2+2*k3+k4)/6
        r, log_j, jump = y
        assert abs(jump-jump0*np.exp(-3*log_j)*np.sqrt(r/a1)) < 2e-11
        return y

    print("Initial radial derivative jump", 2*chi**3*coeff)
    for end, target in ((t6, -0.03530890558), (reply, -0.05177478291)):
        low, high = integrate(end, 512), integrate(end, 1024)
        assert max(abs(low-high)) < 2e-11
        assert abs(high[2]-target) < 2e-11
        print("Label, radius, separation ratio, radial derivative jump",
              end, high[0], np.exp(-high[1]), high[2])
        if end == reply:
            assert abs(high[0]-e) < 2e-12
            print("Conditional source tangent projection", high[2]/2)


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    launch = run_path(str(PRIOR / "evolve.py"))
    reception = run_path(str(PRIOR / "first_light.py"))
    b, e, sigma = [reception[key] for key in ("b", "e", "Sigma")]

    def slope(r):
        return -24*sigma/(5*b/e)*np.sqrt(r/e)*(1-(e/r)**2.5)

    for n in (19, 25):
        for ell, rate in ((2, 1), (3, 2), (4, 3)):
            _, (grid, _) = launch["solve"](n=n, ell=ell, rate=rate)
            D, J, H, R, m, w, h = (grid[key] for key in "D J H R m w h".split())

            # The operator l = 2 ∂u|v has nonaffinity −H_x on the background.
            # The angular shift subtracts 2w from its shear. The angular
            # acceleration of the cut normal contributes +2m to R_{l i l j}.
            shear = 2*(R**2*(D@h)-w)
            z = -2*(D@shear) - ((H@D.T)/J)*shear + 2*m
            err0 = max(abs(z[0]))
            err1 = max(abs((D@z)[0]-slope(R[0])))
            print(n, ell, rate, "largest errors at launch", err0, err1)
            assert err0 < 2e-8 and err1 < 3e-6
    a1 = reception["catch"](1024)
    assert a1 > max(R[0])
    chi = b/(a1*(reception["B"] + reception["H"](a1)))
    coeff = chi**3*slope(a1)
    transfer = 2*sigma*(e/a1)**3*chi**2
    print("Last checked radius", max(R[0]), "reception radius", a1)
    print("Null slopes", coeff, "intrinsic Weyl slope", coeff/4)
    print("Quadratic difference", 2*transfer)
    assert abs(coeff + 0.027349370550558) < 1e-13
    assert 0.03210 < 2*transfer < 0.03211
    transfer_check(e, a1, reception["A"], sigma, chi, coeff)


if __name__ == "__main__":
    check()
