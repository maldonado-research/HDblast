"""Shell knot enclosures and exact comparison margins for memory.md."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Keep assertions enabled")

T, K = 400000, 25*10**9
pi, k, z, m, P = map(F, ('3.142', '.00466', '.994', '.286', '3.61'))
V1, V2, Va = map(F, ('1.9e-11', '7.5e-17', '1.8e-11'))
Y, Umax = F('1e-9'), F('2e-9')
S, Sq, G = F('.35'), F('1.3'), F('.135')
C0, j = F('2.5e-19'), F('7.5e-15')


def knots():
    folder = Path(__file__).resolve().parent.parent/'HDBLAST_PAIR_SOURCE_20261213'/'previous'
    helper = folder/'excursion.py'
    assert sha256(helper.read_bytes()).hexdigest() == 'b96698bf6e2b1bd4d838941c3817cfb2f9745a1fe3a6394fd5b833714e799314'
    lib = runpy.run_path(str(helper))
    D, bracket, advance, intersect, accel, coupling = [lib[n] for n in
        ('D', 'bracket', 'advance', 'intersect', 'acceleration', 'coupling')]
    with ZipFile(folder/'inputs.zip') as ar:
        raw = ar.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    data = json.loads(raw)
    lo, mu = 452540941, F('.28612')
    assert lo < F(data['rate']) and F('.28611') < F(data['mu']) < mu
    assert len(data['inputs']) == 4
    for case in data['inputs'].values():
        assert case['incident'][0] == [0, 0] and case['first_state'][2:4] == [0, 0]
        t = jin = phi = u = (0, 0)
        for tn, jn in case['incident'][1:]:
            tt, jj = bracket(tn), bracket(jn)
            h = tt[0]-t[1], tt[1]-t[0]
            assert h[0] > 0
            inlet = min(jin[0], jj[0]), max(jin[1], jj[1])
            assert 0 <= inlet[0] <= inlet[1] < D*5
            span = 0, h[1]
            speeds = -168*D//1000, 168*D//1000
            phis = intersect((-D//2500, D//2500), advance(phi,span,speeds))
            for _ in range(4):
                slopes = accel(speeds, phis, inlet)
                speeds = intersect(speeds, advance(u,span,slopes))
                phis = intersect(phis, advance(phi,span,speeds))
            b = coupling(max(0, phis[0], -phis[1]))[1]
            pressure = max(inlet[1]*D+b*max(0,-speeds[0]), b*max(0,speeds[1]))
            assert 14*D**4 + 100*((inlet[1]*D)**2+pressure**2) < 5000*D**4
            if tt[0]*lo > T*D:
                break
            phi = intersect(phis, advance(phi,h,speeds))
            u = intersect(speeds, advance(u,h,slopes))
            t, jin = tt, jj
        else:
            raise ArithmeticError('incident coverage')
    assert mu*F('.03')/lo < V1
    assert mu*(50+2*F('.03')**2)/lo**2 < V2
    assert mu/lo*(F('.0264')+F('.002')*(F('.14')+2*F('.03')**2)) < Va
    assert mu*(F('.14')+2*F('.03')**2)/lo**2 + 3*F('3e-14')**2/F('.28') + 2*P*F('3e-26') < C0


def kernels():
    assert F('.303')**2/(2*F('3.141')**2) < k
    e = 1-z
    assert P**2 > 13 and T*(P*Y+V1) < e*m
    a = 1+e
    upper, lower = a*a/z**3, z*z/a**3
    J = pi*e/(2*z**2)
    B, tb = 1/lower, 3*upper*J/lower**2
    tp = a*pi/(2*z**2)
    tm = 6*J+tp
    assert tm < F('1.66') and tp < F('1.6')
    for n in (2,3):
        H, th = B/z**n, (tb+n*B*J)/z**n
        assert H < F('1.05') and th < F('.062')
        if n==2:
            assert (2*H+th+tm*H)/2 < F('1.95')
        else:
            assert (2*H+th+tm*H)/(8*m) < F('1.75')
            assert (2*H+th+(tm+tp)*H)*3/(4*m) < 15
    assert (K+1)/z**2 < F('1.1')*K
    assert 1+2*(K+1)/m < F('2.718')**26
    assert 26/(2*z**3)<14 and 3*26/z**3<82
    for A,C,logcap,lim in [(F('1.1')*K,F('1.95'),37,S),(14,F('1.75'),15,G),(82,15,15,Sq)]:
        assert A*T < C*F('2.718')**logcap
        assert k*C*(1+logcap) < lim


def check(u):
    # Positive-coefficient polynomials, checked at the two endpoints by convexity.
    I3, I4, I5, I6, I7 = 26*k, 3*k, 3*k/m, 3*k/m**2, 3*k/m**3
    assert pi/(4*m) < 3
    e = F('1e-16')+F('.002')*u
    L = F('1.3e-11')+F('1.8')*u
    y = (u+e)/F('.9997')
    V, v = P*y+V1, y+V1
    l0 = C0/(8*m)+j**3/m**4
    # The added margin absorbs the integral of the higher commutator.
    l = (V+P*L+Va+3*T*V**2/(z*m))/(4*z**2)+l0+F('1e-15')
    lb = (v+L+Va+3*T*V*v/(z*m))/(4*z**2)+l0+F('1e-15')
    assert 4*T*V*l**2/m**3 < F('1e-15') and 2*l**2/m**4 < F('.1')
    assert j/m**2 < F('.1')
    force = F('1.88')*(F('3.17e-18')+F('5.65e-9')*T*y)
    remainder = (C0*I3/2+4*j**3*I6+8*I4*l*lb+16*T*I5*V*l*lb+Sq*V*v)
    assert u+S*Va+T*remainder < (F('.96')-S)*L
    d = (force+S*V2+remainder)/(F('.96')-S)
    primitive = (G*(d+V2)+C0*I4/(2*z)+5*j**3*I7
                 +3*I4*T*P*v**2/(2*z**4)
                 +T*P*I4*(8*lb**2+4*v*lb/z**2)
                 +32*T*I6*V*l*lb+2*I4*P*T*v**2/z**4)
    assert primitive < e
    print('U, primitive upper bound, allowance (rounded)',float(u),float(primitive),float(e))


if __name__ == '__main__':
    knots()
    kernels()
    for u in (0,Umax):
        check(u)
