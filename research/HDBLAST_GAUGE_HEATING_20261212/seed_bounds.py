"""Necessary conditions at a cold cut. Pass one launch dictionary per JSON file."""
import json
import sys
from math import pi, sqrt
from pathlib import Path


def bounds(tail, K=1000., delta=1e-4):
    """Use the fixed-H mass projection and the assumptions of field_range.md."""
    a, H, phi, v = (tail[k] for k in ("a", "H", "phi", "u"))
    A, c = .01272, .0012
    if not (a > 0 and H < 0 and 0 < phi < c and v > 0 and tail["r"] == 0
            and K >= 0 and 0 < delta < 1):
        raise ValueError("Check cut and parameters")
    s = phi/c
    V = A*s*s*(3-2*s)
    e = V+v*v/2
    mu = a**4*(H*H+1/a**2-e*(2+e))
    if not (0 < 2*mu < a*a):
        raise ValueError("Check projected mass")
    z = a/sqrt(2*mu)
    largest = e*z**6
    h = sqrt(largest*(2+largest)-.5/a**2)
    d = c-phi
    w = 3*h*z**3*d
    # Positive root of u_i^2/2+w u_i=V_c-V_i.
    cap = 1-((sqrt(w*w+2*(A-V))-w)/v)**2

    M, L = 2.435e18, 50e-6/1.973269804e-16
    D = pi**2*16/30
    C = (6/D)**.25*sqrt(M*L)
    X = sqrt(2)*D*K*v/(1e-5*C*.1**2)

    def minimum(x):
        return (2*x/(1+sqrt(1+4*x*x)))**2

    B = 3*h*z**3*v
    q = A*(1+2*s)/c**2
    J = sqrt(q/2)*max(d-B/q, 0.)**2
    P = e-A+B*d
    if J <= 0 or P <= 0:
        raise ValueError("Cases here require a positive integral bound and budget")
    return dict(z=z, h=h, V=V, mu=mu, J=J, P=P, K=K, delta=delta,
                delta_min_initial=minimum(X), delta_sufficient_bias=minimum(z**4*X),
                delta_max_climb=cap, K_max_any_positive_seed=4*P**.25/J,
                K_max_given_seed=4*(P**.25-(delta*v*v/2)**.25)/J)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        raise SystemExit("Pass one or more JSON files from launch.py")
    for name in sys.argv[1:]:
        print(json.dumps(bounds(json.loads(Path(name).read_text())), allow_nan=False))
