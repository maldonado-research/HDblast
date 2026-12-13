"""Shell and input-discrimination certificates, using the archive's binary64 knots."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from math import factorial
import json
import runpy

if not __debug__:
    raise SystemExit("Run without -O so all checks are active.")

archive = Path(__file__).resolve().parent.parent/'HDBLAST_PAIR_SOURCE_20261213'/'previous'
with ZipFile(archive/'inputs.zip') as ar:
    raw = ar.read('base/input.json')
assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
helper = archive/'excursion.py'
assert sha256(helper.read_bytes()).hexdigest() == 'b96698bf6e2b1bd4d838941c3817cfb2f9745a1fe3a6394fd5b833714e799314'
enclose = runpy.run_path(str(helper))['enclose']
data = json.loads(raw)
assert set(data['inputs']) == {f'{i}-{k}' for i in (0,1) for k in (8192,16384)}
lam, eps, mu = [F(data[key]) for key in ('rate','epsilon','mu')]
lo, hi = 452540941, 452540942
K, q, pi = 25*10**9, F('.303'), F('3.141')
assert lo < lam < hi and F('.28611') < mu < F('.28612')
assert F('1.999e-25') < eps < F('2.001e-25')
T, H, E, alpha, speed = map(F, ('.002','.03','.0132','.9999','.168'))
trace, signed_trace, shift, gap = map(F, ('4e-5','4.1e-5','2.2e-48','1e-17'))
initial, h0, h1 = map(F, ('5e-53','.00004531','.00004532'))
a0, a1, Xcap = F('4.699'), F('4.7'), F('.0263')
Z, root = F('.04'), F('.97')
xi = 3*eps*Z*mu**2/(4*lam**2)
assert xi < F('2.4e-45') and xi*H**2 < shift
assert root**2 < 1-Z and mu*alpha > F('.28')
assert eps*F('2e-28') < initial and F('1e-28')+F('1e-35')/2 < F('2e-28')
assert mu*q/pi < F('.028')
assert sum(F(1,factorial(i)) for i in range(9)) > F('2.718')
assert 1+2*K/F('.28') < F('2.718')**26
assert q**2*(mu*h1/lam)**2*26/(8*pi**2) < F('3e-29')

# The global result uses total E, independent of a small wave-energy cap.
assert 1-H*T > alpha and T*lam/alpha < 906000
assert (F('.028')*K)**2*eps*E < (trace*alpha)**2
assert (initial+F('.01313')+H*T*trace)/(1-6*H*T) < E
assert 2*E < speed**2 and speed*T < F('.0004') and H*speed < F('.006')
assert 2*E*5201360000**2 < (F('1.87')*lo)**2
upper = -1/a1**2+2*E*(2+E)+2*gap+(1+E)*trace
lower = 1/a0**2+2*H**2+4*shift+2*gap+(1+E)*(6*E+trace)
assert upper < F('.009') and lower < F('.14')
assert h0-T*F('.009') > F('.000027') and h1+T*lower+2*E < H
assert 95**10*100 < 151**10 and lower+25+(5+151*speed)**2 < 1000
assert 1 > F('.99999')*(1+2*xi*(1+E))
assert h0-T*F('.009') + F('.99999')*F('.0130065') > F('.01303')
contraction = h0*T-F('.009')*T**2/2 + F('.99999')*F('1.8526e-5')
assert 1/(1+contraction) < 1-F('1.85e-5')
assert trace + 2*xi*(1000+2*H**2) < signed_trace
assert mu*h1/lam < F('2.92e-14') and mu*H/lam < F('1.9e-11')
assert mu*(1000+2*H**2)/lam**2 < F('1.4e-15')

# Integrated mass work, using only orthonormality and the global box.
assert q*q/(2*pi**2)*26 < F('.361')**2
assert q*q/(2*pi**2)/(3*F('.28')**2) < F('.146')**2
dm2 = mu/lam*(2*E+T*(F('.14')+2*H**2))
dm, dm1 = mu*H*T, F('1.9e-11')
assert F('.361')*(dm1+F('2.92e-14')+dm2)+F('.146')*dm1*dm < F('1.4e-11')
assert (F('.146')*dm)**2 < F('1.92')*F('1.9e-6')**2

# Small sector on a prefix, with either sign of every curl.
r, tiny_trace = F('9.1e-13'), F('3e-10')
assert eps*F('4.5e12')/alpha**4 < r
assert (F('.028')*K)**2*eps*r < (tiny_trace*alpha)**2
assert 3*H*speed+5201360000*r/root < F('.02')
assert F('1.87')+F('.102') < F('1.98')
assert 12/(a0*lam) < F('5.65e-9')
assert 6*(r+shift)+(1+E)*(4*r+tiny_trace+2*xi*1000)+2*gap < F('1e-8')
assert mu/lam**2*F('1e-8') < F('1.5e-26')
assert mu/lam**2*(1/a0**2 + F('1e-8')) < F('1e-19')

# The X combination removes reflected flux. The only shape bound uses phi(0)=0.
v = F('.01272')*F('3.56')/F('.0012')**2
assert speed*T <= F('.28')*F('.0012')
assert 2*v*T**2 < F('.26') and (1+E+H)*F('.26') < 1
assert 4*v*(speed*T)**2 < F('.015')
assert 1/a1**2 - 2*gap - (1+E+H)*(F('.015')+signed_trace) > 0
remainder = 1/a0**2 + 2*(E+H)**2 + 2*gap + (1+E+H)*(2*E+signed_trace)
assert remainder < F('.08')
assert 2*(F('4.7')**2-F('4.46')**2)-remainder > 4

def integrals(knots, t):
    """Exact area and first moment of the square of a linear interpolant."""
    area = moment = F(0)
    for (l,u),(h,w) in zip(knots,knots[1:]):
        if h > t:
            w = u + (w-u)*(t-l)/(h-l)
            h = t
        step = h-l
        d = step*(u*u+u*w+w*w)/3
        area += d
        moment += (t-h)*d + step**2*(3*u*u+2*u*w+w*w)/12
        if h == t:
            return area, moment
    raise ValueError("Input ends too early")


def limits(t, area, moment, cap):
    I = (initial*t+moment+H*trace*t*t/2)/(1-6*H*t)
    low = h0-initial+2*area+t*(1/a1**2-2*gap-(1+cap)*signed_trace)
    high = h1+initial+2*area+t*(1/a0**2+2*cap**2+2*gap)+(1+cap)*(2*I+signed_trace*t)
    return low, high


# Times are s=lambda*t except for 'end'. Values are in units of 10^-8.
rows = [
    (99000,101000,(167790,175390),(259700,268200)),
    (204000,204000,(936790,936990),(937780,938020)),
    (205000,205000,(946860,947070),(946420,946650)),
    (700000,700000,(2598470,2601320),(2595080,2597920)),
    (800000,800000,(2605800,2609270),(2609390,2612850)),
    ('end','end',(2614880,2619010),(2620820,2624950)),
]


def verify(name, case):
    a, h, phi, u = map(F, case['first_state'][:4])
    assert a*alpha > a0 and a < a1 and h0 < -h < h1 and phi == u == 0
    assert 5201350000 < case['B'] < 5201360000
    assert abs(h*h+1/a**2-F(case['crossings']['contact']['mass'])/a**4) + 3*initial < gap
    knots = [(F(t),F(j)) for t,j in case['incident']]
    assert knots[0] == (0,0) and max(abs(j) for _,j in knots)<5
    assert all(l < h for (l,_),(h,_) in zip(knots,knots[1:]))
    total, first = integrals(knots,T)
    assert F('.0130065') < total < F('.01313')
    assert F('1.8526e-5') < first < F('1.85731e-5')
    assert limits(T,total,first,E+H)[1] < Xcap
    assert (initial*T+first+H*trace*T*T/2)/(1-6*H*T) < F('1.859e-5')
    label = int(name[0])
    for (l,p),(h,r) in zip(knots,knots[1:]):
        if h*lam >= 204000 and l*lam <= 205000:
            if label == 0:
                assert min(p,r) > F('4.7')
            else:
                assert max(abs(p),abs(r)) < F('4.46')
    print(name, 'integral F, integral (T-t)F, rounded', float(total), float(first))
    for s0,s1,left,right in rows:
        t0,t1 = [T if s=='end' else F(s)/lam for s in (s0,s1)]
        a,b = (left,right)[label]
        lower = limits(t0,*integrals(knots,t0),Xcap)[0]
        upper = limits(t1,*integrals(knots,t1),Xcap)[1]
        assert F(a,10**8) < lower < upper < F(b,10**8), (s0,float(lower),float(upper))
    # The archived scalar recursion is used only on prefixes with Q_+ <= 4.5e12.
    enclose(case)


if __name__ == '__main__':
    for key, case in data['inputs'].items():
        verify(key,case)
    assert 175390+40000 < 217000 < 259700-40000
    assert 2619010+900 < F('2619915') < 2620820-900
    print("Checked global contraction, two changes of input ordering and conditional scalar bounds.")
