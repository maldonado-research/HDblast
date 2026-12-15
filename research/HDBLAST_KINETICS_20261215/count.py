"""Particle ceilings and lower bounds on the missing fraction of thermal energy."""
import csv
from fractions import Fraction as F
import io
from math import exp, pi, ceil, factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
PI0, PI1 = F('3.14159265358979'), F('3.14159265358980')
BETA = F('1.4773856488888')
GB, GF = 28, 90
GE = GB+F(7,8)*GF
GN = GB+F(3,4)*GF
BUDGET = F('2.90e-7')
LIMIT = F('4.85')
END = F('.01')
TC0, TC1 = F('.54'), F('.541')
ZETA = 1.2020569031595942854
HEADER = 'c energy thermal_count total_cap processed_cap total_distance processed_distance'.split()
MILLION = 10**6
SCALE = 10**23


def constants():
    # Machin formula with two alternating-series enclosures.
    def angle(q, terms):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(terms))

    assert PI0 < 16*angle(5,16)-4*angle(239,5)
    assert PI1 > 16*angle(5,17)-4*angle(239,4)
    z = sum(F(1,j**3) for j in range(1,501))
    assert F('1.20205689') < z+F(1,2*501**2)
    assert z+F(1,2*500**2) < F('1.20205692')
    # N* = L c^3 and N*/B = R/c.
    assert 8*F('1.20205689')*GN/(160*F('1.478')) > F('3.883')
    assert 8*F('1.20205692')*GN/(160*F('1.477')) < F('3.887')
    assert 30*F('1.20205689')*GN/(PI1**4*GE) > F('.33119')
    assert 2*F('.00290')/F('.0012')/(1-F('.24')*END) < LIMIT
    assert (TC1**4*F('7.2e-8')) < F('.00887')**4
    assert (TC0**4*F('6e-8')) > F('.00845')**4


def exp_bounds(x):
    # Taylor partial sum and geometric bound on the remaining positive tail.
    assert 0 <= x < 12
    terms = 60
    p = F(1)
    for j in range(terms,0,-1):
        p = 1+p*x/j
    return p, p + x**(terms+1)/factorial(terms+1)/(1-x/(terms+2))


def ceiling(x):
    return -(-x.numerator//x.denominator)


def tail_bound(z):
    """Upper bound on the integral of (x-z)_+ x^2 f(x) for both statistics."""
    lo, hi = exp_bounds(z)
    # Keep exp(-z) and successive powers within outward-rounded integer bounds.
    pl, pu = (SCALE/hi).__floor__(), ceiling(SCALE/lo)
    left, right = SCALE, SCALE
    total = 0
    terms = ceiling(22/z)
    for j in range(1,terms+1):
        left = left*pl//SCALE
        right = -(-right*pu//SCALE)
        coefficient = GB+(-1)**(j+1)*GF
        e = right if coefficient > 0 else left
        term = (z*z*j*j+4*j*z+6)/j**4
        total += ceiling(coefficient*e*term)
    j = terms+1
    rest = F((GB+GF)*right*pu, SCALE-pu)*(z*z*j*j+4*j*z+6)/j**4
    return (total+rest)/SCALE


def choose_cut(cost):
    # Floating point only chooses a trial cut. Any positive cut gives a proof.
    if cost >= .331193861:
        return F(0)
    lo, hi = 0., 11.
    for _ in range(24):
        m = (lo+hi)/2
        a = exp(-m)
        # Integrated number above m, evaluated with a tail recurrence.
        v = 0.
        for j in range(max(1,ceil(21/max(m,.015))),0,-1):
            v = a*(v+(GB+(-1)**(j+1)*GF)*(m*m*j*j+2*m*j+2)/j**3)
        if v > cost*pi**4*float(GE)/15:
            lo=m
        else:
            hi=m
    return F(round(lo*100000),100000)


def distance(cost):
    """cost is an upper bound on c times allowed number divided by energy."""
    z = choose_cut(float(cost))
    if z < F('.02'):
        return 0
    d = 1-z*cost-tail_bound(z)/(PI0**4*GE/15)
    return max(0,(d*MILLION).__floor__())


def cost_all(c, beta=BETA):
    return BUDGET*30*160*beta/(8*PI0**4*GE*c**3)


def selective():
    # Ballistic isotropic marginal. Rounded-up power of V1 checked by squaring.
    k = F('.99979')
    tail = 2*F('.00138')/F('.0095')*(2/k)*F('5.7')*(2*TC1/k)**2
    assert tail**2*F('.00072') < F('.1042')**2
    density = F('.00615')
    assert F('.00290')*2/k+F('.1042')*END/3 < density
    c = F('.00467')
    factor2 = 2*density*TC1**4/(1-F('.24')*END)
    assert factor2 < (F('.0982')*F('.33119'))**2
    upper = F('.06960')
    assert factor2*END**2/c**2 < upper**2
    assert F('.33119')/upper > F('4.75')
    assert distance(upper) > 604000
    print('Preferential selection, maximum cN/B', float(upper),
          'distance ppm', distance(upper))


def branching():
    for c,x in [(F('.00467'),F('.866')),(F('.00845'),F('4.44'))]:
        # N_final/N_without <= 2*(exp(x)-1-x)/x²
        requirement = F('.33119')/cost_all(c,F('1.478'))
        max_growth = 2*(exp_bounds(x)[1]-1-x)/x**2
        assert max_growth < requirement
        print('Cumulative rate limit ruled out',float(x),float(max_growth))
    assert exp_bounds(F('2.68'))[1] < F('14.6')
    assert exp_bounds(F('1.55'))[1] < F('4.75')


def bound_tests():
    constants()
    selective()
    branching()
    high = F('1.478')
    # Conservative inequalities, uniform in the quoted beta interval.
    # The directed kinetic bound is checked separately in enclosure.py.
    assert F('.33119')/F('.0363') > F('9.12')
    assert distance(F('.0363')) > 760000
    for label,c,num,minimum,dist in [
        ('All at reference',F('.00467'),True,'1.36',104000),
        ('Selected at reference',F('.00467'),False,'14.6',836000),
        ('All at full visible energy',F('.00845'),True,'8.07',736000),
        ('Selected at any early energy',F('.00887'),False,'7.69',726000),
    ]:
        cost = cost_all(c,high) if num else LIMIT*c
        d = distance(cost)
        print(label, 'minimum count factor',float(F('.33119')/cost),'distance ppm',d)
        assert F('.33119')/cost > F(minimum)
        assert d >= dist


def make_table():
    stream = io.StringIO()
    writer = csv.writer(stream,lineterminator='\n')
    writer.writerow(HEADER)
    k = 160*float(BETA)/(8*pi*pi)
    for i in range(300,881):
        c = F(i,100000)
        b = pi*pi*float(GE)*float(c)**4/(30*k)
        count = ZETA*float(GN)*float(c)**3/(pi*pi*k)
        writer.writerow([f'{float(c):.5f}',*[f'{v:.12g}' for v in
            (b,count,float(BUDGET),float(LIMIT)*b)], *[f'{d/MILLION:.6f}' for d in
            (distance(cost_all(c)),distance(LIMIT*c))]])
    return stream.getvalue()


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    bound_tests()
    table = make_table()
    path = ROOT/'kinetics.csv'
    if sys.argv[1:] == ['--write']:
        path.write_text(table, encoding='utf-8')
    assert path.read_text(encoding='utf-8') == table
    print('Verified 581 rows and 1,162 spectral distance bounds.')
