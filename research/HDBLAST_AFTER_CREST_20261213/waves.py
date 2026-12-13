"""Rational bounds on electric impulse and scalar forcing through a possible first turn."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
import json
import sys
from zipfile import ZipFile

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

pi_lo, pi_hi = F('3.141'), F('3.142')
q, mu = F('.303'), F('.28612')
a, H, u = F('.94'), F('.03'), F('.2')
eps, B, lam = F('2.001e-25'), 5201360000, 452540941
K, c, X = 25*10**9, F('5.65e-9'), F('3.17e-18')
delta = F('.003')
rho = 1-2*delta
U = 3


def check_inputs(archive):
    with ZipFile(archive) as z:
        raw = z.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    data = json.loads(raw)
    assert lam < F(data['rate']) < lam+1
    assert 0 < F(data['epsilon']) < eps
    assert F('.28611') < F(data['mu']) < mu
    assert set(data['inputs']) == {f'{i}-{k}' for i in (0, 1) for k in (8192, 16384)}
    for case in data['inputs'].values():
        assert F(case['first_state'][0]) > F('4.699')
        assert case['first_state'][2:4] == [0, 0] and 0 < case['B'] < B
        samples = [(F(t), F(v)) for t, v in case['incident']]
        assert samples[0] == (0, 0) and samples[-1][0] < F('.00614')
        assert max(abs(v) for _, v in samples) < 5
        energy = F(0)
        for (t, v), (s, w) in zip(samples, samples[1:]):
            assert t < s
            energy += (s-t)*(v*v+v*w+w*w)/3
        assert energy < F('.01313')
    assert F('.00614')*F('.01313') < F('.009')**2
    assert F(12)/(F('4.699')*lam) < c
    assert 95**10*100 < 151**10
    assert X**2 > F('1e-35')
    assert F('1e-28')+X**2/2 < F('2e-28')


def mass():
    # The integrated commutator estimate on a contracting prefix.
    upper = F('.02')
    trace = F('.00005')
    assert mu*q/pi_lo < F('.028')
    assert (F('.028')*K)**2*eps*upper < (a*trace)**2
    d = F('2.2e-48')
    xi = 3*eps*F('.04')*mu**2/(4*lam**2)
    assert xi*H**2 < d and 2*xi*(1300+2*H**2) < F('7e-42')
    rhs = 1/(F('4.699')*a)**2+2*H**2+2*upper*(2+upper)+2*F('1e-17')
    assert rhs+(1+upper)*(6*upper+trace)+25+(5+151*u)**2 < 1300
    kappa = q*q/(2*pi_lo**2)
    assert F('.28611')*a > F('.268')
    assert sum(F(1, factorial(i)) for i in range(9)) > F('2.718')
    assert 1+2*K/F('.268') < F('2.718')**26
    assert 26*kappa < F('.361')**2
    assert kappa/(3*F('.268')**2) < F('.154')**2
    dm, dm1 = mu*(1-a), mu*H/lam
    dm2 = mu*9*(1300+2*H*H)/lam
    assert F('.361')*(2*dm1+dm2)+F('.154')*dm1*dm < F('2.8e-6')
    assert (F('.154')*dm)**2 < F('1.92')*F('.002')**2
    assert F('1e-28')*(1+K/F('.268')) < F('4e-9')**2


def bound(t, T, R, S, J, Gmin, density, trace, force, impulse):
    t, S, density, trace, force, impulse = map(F, (t, S, density, trace, force, impulse))
    assert 0 < t <= 9 and (lam+1)*t/a < T
    # Prefix estimates before either the energy or impulse limit.
    assert eps*S/a**4 < density and F('2.2e-48') < density
    assert (eps*F('.028')*K/a**3)**2*S < (trace-F('7e-42'))**2
    assert (eps*B*(X+c*R)/a**4)**2*(2*S)/F('.96') < force**2
    P = 2*X*R+c*R*R/2
    assert eps*B*P/(lam*a**3) < impulse
    slopes = 17*t if t <= 7 else 17*F('.03')+F('.032')*(t-F('.03'))
    assert B*(2*151*F('.009')+slopes+t*(2*H*u+force)) < J*lam
    room = S*(1-F('.002'))-F('2e-28')-J*P
    assert room > 0 and room**2 > F('2.8e-6')**2*S

    # Uniform gain and endpoint loss at a hypothetical first impulse hit.
    assert pi_lo*T*U**2 > 8*rho*10*R
    assert sum(F(8**i, factorial(i)) for i in range(14)) > 1000
    assert sum(F(1, factorial(i)) for i in range(6))+F(7, 6*720) < F('2.72')
    z = pi_hi*T*mu**2/(rho*R)
    assert 0 < z < 64
    lower = (1-z/64)**64
    gain = F('.999')*q**2*rho**2*R**3*lower/(2*pi_hi**3*F('2.72')*T)
    err = q*q*U*U*(mu*mu+U*U)/(4*pi_lo**2*delta)
    assert gain > Gmin and err < 64
    assert Gmin > S+81 and (Gmin-S-81)**2 > 4*81*S
    print('Time', t, 'variation <', J, 'Q+ <', S, 'vacuum gain >', Gmin)


if __name__ == '__main__':
    root = Path(__file__).resolve().parent.parent
    archive = root/'HDBLAST_PAIR_SOURCE_20261213'/'previous'/'inputs.zip'
    check_inputs(Path(sys.argv[1]) if len(sys.argv) > 1 else archive)
    mass()
    bound('.03', 15000000, 10**6, '1.2e5', 38, 600000, '3.1e-20', '6e-14', '4e-15', '1e-20')
    bound('.055', 27000000, 2000000, '6e5', 43, 2000000, '1.6e-19', '1.4e-13', '2e-14', '4e-20')
    bound('4.5', 22*10**8, 22*10**7, '1.4e11', 913, 170000000000, '3.6e-14', '6.4e-11', '1e-9', '5e-16')
    bound('6', 29*10**8, 3*10**8, '3.3e11', 1206, 380000000000, '8.5e-14', '1e-10', '2e-9', '8e-16')
    bound('7', 34*10**8, 4*10**8, '6.6e11', 1402, 10**12, '1.7e-13', '1.5e-10', '4e-9', '1.3e-15')
    bound('9', 434*10**7, 3*10**8, '2.2e10', 42, 60000000000, '5.7e-15', '2.6e-11', '7e-10', '1.5e-15')
