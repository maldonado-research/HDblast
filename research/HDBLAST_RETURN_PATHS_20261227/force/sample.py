"""Spot-check complex controls and quadrature of the line, requiring NumPy."""
import numpy as np
from numpy.polynomial.legendre import leggauss

e, sr = 1.8, .10278215
A = np.hypot(1, e)
g = 3*A/e-e/A
sigi = (A-np.sqrt(A*A-8/e**2))/(2*e)
delta = np.pi/80000
params = [(.00016, 1.025, .016), (.00032, .92, .032)]


def shell(s):
    w = np.sin(5*np.pi*s)**2 if s < .1 else 1.
    dw = 5*np.pi*np.sin(10*np.pi*s) if s < .1 else 0.
    xi = s/2-np.sin(10*np.pi*s)/(20*np.pi) if s < .1 else s-.05
    sig = g/(8+(g/sigi-8)*np.exp(g*xi))
    j0 = sig*(g-8*sig)
    f = 1.01*j0/(800*(sig/sr)**2.5)
    return w, dw, sig, j0, f


def sample(s, x, wt):
    w, dw, sig, j0, f = shell(s)
    v = np.r_[x**3/2, 1-x**3/2]
    dv = np.tile(1.5*x*x*wt, 2)
    G = v+(np.cbrt(v)+1-np.cbrt(1-v))/8
    Gp = 1+(v**(-2/3)+(1-v)**(-2/3))/24
    Gpp = ((1-v)**(-5/3)-v**(-5/3))/36
    dq = f*Gp*dv
    q = 1e-8+f*G
    target = w*j0/(2*f*Gp)
    dlJ = dw/w+w*(16*sig-g)
    dlf = w*(1.5*g-4*sig)
    dlF = dlJ-dlf+dlf*G*Gpp/Gp**2
    state = ret = direct = 0.
    for T, a, z in params:
        h = a*np.sqrt(target)
        dh = .5*h*dlF
        # Select the direct rotation by bisection of the aligned output condition.
        t = .3+T*dh/h
        hi = np.sqrt(.4*z/(.4+np.maximum(t-.3, 0.)))
        lo = np.zeros_like(hi)
        for _ in range(55):
            d = .5*(hi+lo)
            trial = np.sqrt(5)*a*np.abs(t)*d+np.sqrt(.8)*a*np.sqrt(1-d*d)
            hi, lo = np.where(trial>1, d, hi), np.where(trial>1, lo, d)
        b = np.sqrt(.8)
        c = np.sqrt(1-d*d)
        u = np.sqrt(.2)
        freq = np.sqrt(np.maximum(0., ((1-c*b*a)/(d*a*np.sqrt(5)))**2-t*t))/T
        xrow = (T*dh+(.5-1j*T*freq)*h)/u
        d = d*np.exp(-1j*np.angle(xrow-u*h))
        y = d*(xrow-u*h)+c*b*h
        r = c*(xrow-u*h)-d.conj()*b*h
        assert np.allclose(y, np.sqrt(target), atol=1e-13, rtol=1e-12)
        assert np.allclose(np.abs(xrow)**2-np.abs(r)**2, target+2*T*h*dh,
                           atol=1e-11, rtol=1e-10)
        state += T*(h*h)@dq
        ret += np.abs(r)**2@dq
        direct += np.abs(d*xrow)**2@dq
    deficit = dv@(1-np.sqrt(1-q**(2/3)))
    vstar = e*j0/(6*(A-2*e*sig))*(1-w+w*deficit)
    return ret, state, direct, vstar


def main():
    for n in (48, 96, 192):
        x, wt = leggauss(n)
        x, wt = (1+x)/2, wt/2
        print("n, age, prompt/J, total store/J0, [3(V_*-reserve)-store]/J0")
        for s in [1.e-6, .001, .04, .099998374, .10001, .52]:
            w, _, _, j0, _ = shell(s)
            _, state, direct, vstar = sample(s, x, wt)
            interval = min(s, delta)
            line = interval*sum(ww*sample(s-t*interval, x, wt)[0] for t, ww in zip(x, wt))
            total = state+line
            print(n, s, *[f"{u:.10g}" for u in (direct/(j0*w), total/j0,
                                               (3*(vstar-5e-6)-total)/j0)])
            assert direct < .03979*w*j0
            assert total <= .00024232*w*j0+.00000051*j0
            assert 3*(vstar-5e-6)-total > .0000003*j0


if __name__ == "__main__":
    main()
