"""Rational margins and outward contact-to-T enclosures for history.md."""
from fractions import Fraction as F
from math import factorial
import json
import runpy
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256

if not __debug__:
    raise SystemExit('Keep assertions enabled')

T = 20000
mu, lo, hi = F('.28612'), 452540941, 452540942
m, c = F('.28'), F('5.65e-9')
p, q, k = F('3.142'), F('.303'), F('.005')


def knots():
    folder = Path(__file__).resolve().parent.parent/'HDBLAST_PAIR_SOURCE_20261213'/'previous'
    helper = folder/'excursion.py'
    assert sha256(helper.read_bytes()).hexdigest() == 'b96698bf6e2b1bd4d838941c3817cfb2f9745a1fe3a6394fd5b833714e799314'
    lib = runpy.run_path(str(helper))
    D, bracket, advance, intersect, acceleration = [lib[n] for n in
        ('D', 'bracket', 'advance', 'intersect', 'acceleration')]
    with ZipFile(folder/'inputs.zip') as ar:
        raw = ar.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    data = json.loads(raw)
    assert lo < F(data['rate']) < hi and F('.28611') < F(data['mu']) < mu
    assert len(data['inputs']) == 4
    for name, case in data['inputs'].items():
        b = F(case['B'])
        assert 5201350000 < b < 5201360000
        assert case['incident'][0] == [0, 0] and case['first_state'][2:4] == [0, 0]
        t = j = phi = u = (0, 0)
        terminal, gmax = [], 0
        for tn, jn in case['incident'][1:]:
            tt, jj = bracket(tn), bracket(jn)
            h = tt[0]-t[1], tt[1]-t[0]
            assert h[0] > 0
            inlet = min(j[0], jj[0]), max(j[1], jj[1])
            assert 0 <= inlet[0] <= inlet[1] < D*F('1.72')
            span = 0, h[1]
            speeds = -168*D//1000, 168*D//1000
            phis = intersect((-D//2500,D//2500), advance(phi,span,speeds))
            for _ in range(4):
                slopes = acceleration(speeds,phis,inlet)
                speeds = intersect(speeds,advance(u,span,slopes))
                phis = intersect(phis,advance(phi,span,speeds))
            assert max(map(abs, speeds)) < D*F('.0095')
            assert speeds[0]*b/(lo*D) > F('-3e-8')
            gmax = max(gmax, speeds[1]*b/(lo*D))
            if tt[1]*hi >= F('.9999')*T*D:
                terminal.extend(b*x/D for x in phis)
            if tt[0]*lo > T*D:
                break
            phi = intersect(phis,advance(phi,h,speeds))
            u = intersect(speeds,advance(u,h,slopes))
            t,j = tt,jj
        else:
            raise ArithmeticError('incident coverage')
        assert gmax < F('.11') and 500 < min(terminal) <= max(terminal) < 850
        print(name, 'g upper and terminal integral enclosure (rounded)',
              float(gmax),float(min(terminal)),float(max(terminal)))


def exp_bounds(x):
    terms = [x**i/factorial(i) for i in range(24)]
    return sum(terms), sum(terms)+terms[-1]*x/(24-x)


def kernels():
    p0 = F('3.141')
    K = 25*10**9
    assert q*q/(2*p0**2) < k and 2*K/m+1 < F('2.718')**26 and p/(4*m) < 3
    assert K*T < F('2.718')**35
    assert 1/(4*m)<F('.9') and 13*T/F('.9') < F('2.718')**13
    assert k*F('.9')*14 <= F('.063') and k*p/(16*m) < F('.00351')
    # asinh(K/mu) - log K = log((1+sqrt(1+(mu/K)^2))/mu)
    small = (mu/(4*10**6))**2
    assert exp_bounds(F('1.9444'))[1] < 2/mu
    assert exp_bounds(F('1.9446'))[0] > (2+small)/F('.28611')
    assert q**2/(6*p**2)*(F('1.9444')-F(5,6)) > F('.001722')
    assert q**2/(6*p0**2)*(F('1.9446')-F(5,6)+small) < F('.001724')


def margins():
    d0, d = F('3e-26'),F('6e-19')
    assert c*F('3.17e-18') < (F('.96')-k*26)*d0
    assert F('3.16e-18')**2 < F('1e-35') < F('3.17e-18')**2
    X = F('3.85e-18')
    assert F('3.17e-18')+c*T*T*d/2 < X
    assert F('.14')+F('1.72')**2+(F('1.72')+151*F('.0095'))**2 < 14
    assert F('.000046')+14*T/lo < F('.00067')
    assert mu*F('.00067')/lo < F('4.3e-13')
    assert mu*(14+2*F('.00067')**2)/lo**2 < F('2e-17')
    V,A,J,L = map(F, ('5e-13','2.3e-17','7.5e-15','4e-13'))
    D, z = V*T,F('.999')
    assert F('3.61')**2 > 13 and F('3.61')*T*d+F('4.3e-13') < V
    assert F('3.61')*d+F('2e-17')+3*V**2/m < A
    assert mu*F('.000046')/lo<F('2.92e-14')
    assert F('2.92e-14')/4+(F('3.61')*2*d0/m+(F('1.4e-15')+3*V**2/m)/10**6)/8 < J
    assert 1-D/m>z and V/3+T*A/3+A/(8*m)+J**3/m**4+4*T*V*L**2/m**3 < L
    assert 2*L**2/m**4 < F('.1') and J/m**2 < F('.1')
    assert (A+3*V**2/(z*m))/(4*z**2)<A/3
    assert (mu+D)*p/(2*F('.28611')*z**2)<2
    assert 1+1+p/2+2 < 6 and (1+2+p/2+2)/(2*m)<13
    assert (2+2)/z**2 + 2/z**3 < 8 and 3/z**3 < 4
    assert 2/z**3+F('1.5')/z**4 < 5 and F('1.5')/z**4 < 3
    assert (1/z**4+3/z**4)/2 < 4 and F('1.5')/z**2 < 3

    def W(n):
        return k*(26 if n==3 else 3/m**(n-4))

    raw = (W(4)*8*L**2 + W(6)*4*J**3 + W(5)*16*T*V*L**2
           + W(4)*(F('1.5')*V**2+D*A) + W(3)*T*D*A
           + W(3)*T*(8*D*A+4*V**2) + k*6*D*T*A)
    primitive = (W(4)*T*(8*L**2+6*V*L)+W(6)*32*T*V*L**2
                 + W(7)*5*J**3 + W(4)*4*D*V
                 + W(5)*(2*V**2+2*D*A) + W(4)*(T*D*A+d0)
                 + W(4)*T*(5*D*A+3*V**2) + k*13*D*T*A)
    E, U = F('9e-21'),F('2.2e-21')
    assert raw+k*26*d0 < E and primitive < U
    assert X*(F('.11')+c)+F('.18')*d+E < F('.96')*d
    integ = F('4.5e-15')
    assert (X*851+T*E) < (F('.96')-F('.18'))*integ
    assert 850+T*(F('6e-8')+c)<851
    err = U+F('.063')*d
    Y=F('1.2e-15')
    assert (F('3.16e-18')-c*T*T*d/2)*500-X*T*(F('6e-8')+c)-err > F('1.001724')*Y
    assert X*851+err < F('3.3e-15')
    assert err/Y < F('.000034')
    lower = F('.001722')-2*err/Y-2*U*integ/Y**2
    upper = F('.001724')+2*err/Y+2*(U+F('.00351')*d)*integ/Y**2
    print('Electric work ratio enclosure (rounded)',float(lower),float(upper))
    assert lower > F('.00164') and upper < F('.00182')


if __name__ == '__main__':
    knots()
    kernels()
    margins()
    print('Verified finite nonlinear post-contact bounds through conformal time 20000.')
