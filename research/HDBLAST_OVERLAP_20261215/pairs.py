"""Model with incoming pair coherence. Rational arithmetic including the barrier."""
import csv
from fractions import Fraction as F
from math import ceil, factorial
from pathlib import Path
import runpy

root = Path(__file__).resolve().parent
tools = runpy.run_path(str(root / "limits.py"))
G, refine, excludes = (tools[n] for n in ("G", "refined", "floor_excludes"))
beta0, beta1, kappa0 = F("1.477"), F("1.478"), F(".99979")
delta0, coeff = F("1e-4"), F(".0049")
c = tools["drift"](delta0)
v = 2*(16**3-1)/(3*160*beta0)
D = F(".074")


def barrier():
    dark = c + F(21, 5)*F(".59")*F(".01")**2*delta0*256/(kappa0*F("5.1e-7")*20)
    assert dark+3 < 160*F(".025")
    assert (D-F(3,320))**2 > dark/160
    b, dt = F(400), F(1,16)
    for j in range(1008):
        t = 1+j*dt
        drop = 2*(t+dt)*dt/(3*beta0)
        z = beta0*(b-drop)/(20*(t+dt))
        assert z > 0
        s = 1-1/sum(z**i/factorial(i) for i in range(7))
        m = 2*kappa0**3*t/(3*beta1)*(F(".95")*s-D)
        assert 0 < m*dt < drop
        b = F(ceil((b-m*dt)*10**6),10**6)
    assert t+dt == 64 and b < 152
    assert 2*(399-152)-(3+c)*v > 456
    assert 456**3 > 9737**2
    early = 2*(399-4)-(3+c)*v-F(21,5)*coeff*delta0*refine(G(16),G(10),16)
    assert early > 400
    print("Pre-crossing projected ceiling, barrier at 16, early crossing count floor",
          float(dark), float(b), float(early))


def rules(a, kd):
    assert a >= 16
    u = 456-coeff*kd*refine(G(a,16),G(10),a)
    w = 456-5013*kd*refine(a*a-1,99,a)
    return (excludes(u,a), excludes(w,a), (2005200*kd)**2*a**3 <= 1737**2)


def table():
    cols = ["spread", *tools["caps"]]
    yield cols
    for j in tools["spreads"]:
        if j < 4:
            continue
        values = [f"1e-{j}"]
        for cap in cols[1:]:
            kd = (1+F(cap)/5)/10**j
            lo, hi = 16, 32
            while any(rules(hi,kd)):
                lo, hi = hi, 2*hi
            while hi-lo > 1:
                a = (hi+lo)//2
                if any(rules(a,kd)):
                    lo = a
                else:
                    hi = a
            assert any(rules(lo,kd)) and not any(rules(lo+1,kd))
            values.append(str(lo))
        yield values


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    tools["constants"]()
    tools["field"]()
    barrier()
    with (root/"pairs.csv").open(newline="") as f:
        assert list(csv.reader(f)) == list(table())
    print("Verified 30 pair-coherent tests")
