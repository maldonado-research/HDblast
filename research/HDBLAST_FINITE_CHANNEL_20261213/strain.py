"""Rational checks for a fixed far endpoint. Run with assertions enabled."""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
from zipfile import ZipFile
import json
import sys

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")

p, d, A, b = map(F, ('.01272', '.0012', '.0452588', '.013058'))
P = lambda V: 4*V + 2*V*V
V = lambda v: p*v*v*(3-2*v)
C, g = P(p), P(p)-A
Q = 1/F('4.7')**2
I, err = F('.0131213'), F('1e-15')


def local():
    k = F('.000314')
    assert Q-F('.0000105')-A > k*k/16
    assert C+k*k/(16*F('.94')**2) < 2
    assert 4*A > 2*C and V(-F('.5')) == p
    assert C-A < 2*(151444*(d/2)**2)**2
    c = (41064*d*d)**2
    assert C-A < 2*c and 3*p/2 < 1
    left, right = F(0), F(1)
    for _ in range(60):
        v = (left+right)/2
        if 3*p*(1-v)*(1+V(v)) > c*v*v:
            left = v
        else:
            right = v
    assert P(V(right))-A < 2*c*left**4


def signals(archive):
    with ZipFile(archive) as z:
        raw = z.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    records = json.loads(raw)['inputs']
    assert len(records) == 4
    for case in records.values():
        data = [(F(t), F(a)) for t, a in case['incident']]
        assert data[0] == (0, 0) and F('.002') < data[-1][0] < F('.00614')
        assert all(t < s for (t, a), (s, h) in zip(data, data[1:]))
        assert sum((s-t)*(a*a+a*h+h*h)/3 for (t,a),(s,h) in zip(data,data[1:])) < I
    assert F('.168')*F('.002') <= d*F('.28')
    upper = P(V(F('-.28')))-Q + F('1.014')*F('.00004') + err
    assert upper < -F('.025')*(1+F('1e-43'))
    assert F('.03')*(6*F('.0132')+F('.00004')) < F('.0024')
    assert -F('.0000453')-F('.0226')*F('.002')+F('.0114')*F('.00414')+F('.00001')*I < 0
    assert Q > 2*I and F('.01858')**2+1/(F('4.699')*F('.94'))**2+err < F('.06')
    assert F('1e-17')+3*F('2.2e-48') < err
    M, Vmin = F('.0493616584'), F('.012265197')
    assert M>A+b*b and (M-A-b*b)**2 < b*b*(2*A+b*b)
    assert P(Vmin) < M
    vp, vn = F('.8864462'), F('.4919686')
    assert max(V(vp), V(-vn)) < Vmin
    for v, low, top, limit in [(vp,Vmin,M,756), (vn,Vmin,M,2454), (F(1),p,C,338)]:
        W = limit*(d*v)**2
        assert 2*(1+low)*W+W**2 > A*A/(2*top)-A+2*I+err


def coupling():
    # Upper left rectangles for integral b_s^2, with an upward fifth root.
    scale = 10**6
    total = 0
    for j in range(12000):
        low, high = 0, 3*scale
        while high-low > 1:
            n = (low+high)//2
            if n**5*(j*j+1) >= 100*scale**5:
                high = n
            else:
                low = n
        assert high**5*(j*j+1) >= 100*scale**5
        total += 9025*high*476100**2//(476100+j*j)**2+1
    assert F(total, scale*10**7) < F('.16')
    for s, r, bound in [(200,F('.125'),F('.0012')), (945,F('.07'),F('1e-5'))]:
        assert r**5*s*s > 1
        assert 9025*r*69**4/(3*s**3*10**6) < bound
    assert d*F('.788') > F('.000945')
    assert V(F('.788')) < F('.01125') and P(F('.01125')) < A
    assert F('.16') < F('3.4')*(C-P(V(F(1,6))))
    assert F('.0012') < F('3.4')*g


def momentum():
    sig, t = 17, F('2.72817')
    assert 2*p < F('.16')**2 and F('.94')**3*6*p*F('.788')/d > 2*sig*d
    assert (1-F('2.2e-48'))/(1+F('1e-43')) > F('.9999')
    assert F('.667')*F('1.4999') > 1
    K = F('.667')+F('2.2')**2/(6*sig)
    U = g/2+A*A/(2*C)-A+2*I+err
    W = U-g/2
    assert W > 0
    unit = 10**15
    lo = lambda x: F(isqrt((x*unit**2)//1), unit)
    area = F('1e-5')+8/(3*g)*(U*(lo(K*U)+F(1,unit))-W*lo(K*W))
    cost = 9*F('4e-9')+3*b*F('3.4')*F('.00437502')*(9-t)
    assert area < F('.08270') and cost < F('.00366')
    assert area+cost < F('.08730') < (2*sig*d-F('.16')*F('.055'))*t


if __name__ == '__main__':
    root = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
    local()
    signals(root/'HDBLAST_PAIR_SOURCE_20261213'/'previous'/'inputs.zip')
    coupling()
    momentum()
    print('Fixed-end bounds checked. Local 41064 / 151444, archived 756 / 2454, crest 338, conditional early 17.')
