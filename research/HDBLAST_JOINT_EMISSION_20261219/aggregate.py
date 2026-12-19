"""Illustrative whole-preparation budget using the angular continuum dual."""
from math import exp, sqrt
from pathlib import Path
from runpy import run_path

from scipy.optimize import root

calc = run_path(str(Path(__file__).with_name("cone.py")))
integrate, rule, ratio = [calc[s] for s in ("integrate", "rule", "ratio")]
star, scale = calc["F_STAR"], calc["COEFF"]


def budget(n):
    # Proper clocks for the uninterrupted reference and the pressure
    # deficit required by the previous radial target. Numerical inputs.
    duration = .65-.5049094070254845
    e = 1.8
    a = sqrt(1+e*e)
    g = 3*a/e-e/a
    sigma = (g-sqrt(g*g-32*star))/16
    q = sigma-g/(8+(g/sigma-8)*exp(duration*g))
    v = .03957850769/2
    goal = 1+v/q
    assert abs(q-.02401456504368) < 1e-12
    nodes = rule(n)

    def residual(params):
        power, entropy, force = integrate(params,goal,nodes)
        return entropy/power, force/(.01*power)

    sol = root(residual,(2.1,.045),tol=1e-12)
    assert max(abs(d) for d in sol.fun) < 1e-10
    x0, slope = sol.x
    assert 0 < x0 < 3 and slope > 0
    lam = 1/((goal-ratio(x0))*slope-.01)
    beta = slope*lam
    assert lam > 0 and beta*(goal-1)>1
    power, entropy, force = integrate(sol.x,goal,nodes)
    dual = power+beta*entropy-lam*force
    assert power>0 and abs(dual/power-1)<1e-10
    bound = q/(duration*scale*star*dual)
    assert 4237 < bound < 4238
    return q,goal,x0,beta,lam,dual,bound


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lo,hi = budget(20),budget(40)
    print("q_F, C0, x0, beta, lambda, dual, minimum epsilon X^2")
    print(*(f"{v:.14g}" for v in hi))
    assert all(abs(x/y-1)<1e-10 for x,y in zip(lo,hi,strict=True))
