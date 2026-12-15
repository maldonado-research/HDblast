"""Independent checks of the incoming-coherence exclusions.

Use the companion audit.py for exact polynomial quadrature and the Fermi
radius comparison. The barrier here is piecewise linear in a^3.
"""
from csv import reader
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from sys import argv

ROOT = Path(__file__).resolve().parent
audit = run_path(str(ROOT/'audit.py'))
integrals = audit['integrals']
excludes = audit['energy_excludes']
BETA, BETA_HI = F(1477, 1000), F(739, 500)
KAPPA = F(99979, 100000)
D0 = F(1, 10000)
K0 = F(21, 5)
C = F(1, 50)+F(33, 2)*D0/(2-D0)
RATE = F(49, 10000)


def barrier():
    # With x=a^3 the field equation has no time prefactor. On each step
    # J>=b_i-width/(3 beta_min) wherever J reaches or exceeds our line.
    # Then the optical depth is bounded below using the right endpoint.
    b = F(400)
    for i in range(20, 1280):
        t = F(i, 20)
        end = t+F(1, 20)
        width = end**2-t**2
        z = BETA*(b-width/(3*BETA))/(20*end)
        assert z > 0
        # Fifth-order exponential lower bound, evaluated by Horner.
        p = F(1)
        for j in range(5, 0, -1):
            p = 1+z*p/j
        net = F(19, 20)*(1-1/p)-F(37, 500)
        slope = KAPPA**3*net/(3*BETA_HI)
        assert 0 < slope < 1/(3*BETA)
        top = b-width*slope
        b = F(-((-top*2**26)//1), 2**26)
        assert top <= b < top+F(1, 2**26)
    assert end**2 == 16**3 and b < 152
    print('Independent upper bound on J at 16', float(b))


def constants():
    # Incoming trace and normalized nuclear norm ceilings.
    phase = K0*F(59, 100)*D0*F(1, 100)**2*256/(KAPPA*20*F(51, 10**8))
    d = C+phase
    assert d+3 < 4
    assert d < 160*(F(37, 500)-F(3, 320))**2
    assert KAPPA**2 < 1-4*F(1, 100)**2
    all_mom, early_mom, _, volume = integrals(16)
    assert all_mom == early_mom
    cost = (3+C)*volume
    assert 2*(399-152)-cost > 456
    assert 2*(399-4)-cost-RATE*K0*D0*all_mom > 400
    assert 16*456 < 20**2*100
    assert (1737+20**3)**2 < 456**3
    print('Incoming dark ceiling and early count floor', float(d), float(494-cost))


def certificate(a, delta, budget):
    assert a >= 16
    _, momentum, mass, _ = integrals(a)
    scale = delta*(5+budget)/5
    # Normalize each energy comparison by the candidate count. The feedback
    # criterion instead compares the squared loss in units of 1737.
    cost = min(momentum*RATE, mass*5013)
    loss = 2005200*scale*a/1737
    return excludes(456-cost*scale, a) or a*loss*loss <= 1


def check(path):
    with path.open(newline='') as stream:
        header, *rows = reader(stream)
    assert header[0] == 'spread'
    budgets = [F(s) for s in header[1:]]
    assert budgets == audit['BUDGETS']
    spreads = [s for s in audit['SPREADS'] if s <= D0]
    assert [F(row[0]) for row in rows] == spreads
    count = 0
    for row, delta in zip(rows, spreads, strict=True):
        for cell, budget in zip(row[1:], budgets, strict=True):
            # Each of the three exclusion tests is monotone from 16 onward.
            a = int(cell)
            assert certificate(a, delta, budget)
            assert not certificate(a+1, delta, budget)
            count += 1
    assert count == 30
    print('Verified coherent endpoints and successors', count)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    constants()
    barrier()
    check(Path(argv[1]) if len(argv)>1 else ROOT/'pairs.csv')
