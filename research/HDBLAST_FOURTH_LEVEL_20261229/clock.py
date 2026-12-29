"""Energy reserve and nonperturbative parity bounds with initially empty higher levels."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial as fac, prod, sqrt, sin, pi, fsum, asin, cos
from cmath import exp
from pathlib import Path
import csv
import sys

root = Path(__file__).resolve().parent
prior = root.parent/'HDBLAST_UNMEASURED_20261229'
sys.path.insert(0, str(prior))
from funding import square, upper, coefficients
from kick import one, load, adjusted, potential, vacuum_check, multi, probe

LEVELS = (3, 4, 5, 6, 7, 8, 9, 10, 12, 16)


def hermite(n):
    # Coefficients of the low normal product at vacuum variance three.
    for s in range(n//2+1):
        r = n-2*s
        for i in range(r+1):
            for j in range(r-i+1):
                ids = i, j, r-i-j
                yield ids, F(fac(n)*(-3)**s, 2**s*fac(s)*prod(map(fac, ids)))


@lru_cache(None)
def contractions(m, k, ids):
    # Singlet multiplicity after k high and len(ids) low cross contractions.
    if not k:
        return F(multi(*(ids+(1,)*(4-len(ids)))))
    return sum((contractions(m, k-1, ids+(a,)) for a in range(4,m+1)), F(0))/2


@lru_cache(None)
def image(m, k):
    # Exactly k higher-sector quanta created at one vertex.
    out = Counter()
    scale = comb(4,k)**2*fac(k)
    for (a,v),(b,w) in product(hermite(4-k),repeat=2):
        if any((i+j)%2 for i,j in zip(a,b)):
            continue
        powers = tuple((i+j)//2 for i,j in zip(a,b))
        for cross in product(*(range(i%2,min(i,j)+1,2) for i,j in zip(a,b))):
            ids = tuple(n for n,h in enumerate(cross,1) for _ in range(h))
            v2 = contractions(m,k,ids)/prod(ids)
            for i,j,h in zip(a,b,cross):
                r,s = (i-h)//2,(j-h)//2
                v2 *= fac(i)*fac(j)//(2**(r+s)*fac(r)*fac(s)*fac(h))
            out[powers] += scale*v*w*v2
    return {p:v for p,v in adjusted(out).items() if v}


def full_square(m):
    out = Counter()
    for k in range(5):
        out.update(image(m,k))
    return out


def inputs():
    moments = defaultdict(lambda:defaultdict(dict))
    for r in load(prior/'kick_moments.csv'):
        key = r['run'],r['stage']
        p = tuple(int(r[k]) for k in ('i','j','k'))
        moments[key][p][int(r['h'])] = complex(float(r['real']),float(r['imag']))
    energy = {(r['run'][:-4],r['stage']):(float(r['K']),float(r['free']))
              for r in load(probe/'release.csv') if r['run'].endswith('_150')}
    budget = {r['run']:float(r['budget']) for r in load(probe/'clock.csv')}
    weight = Counter()
    for r in load(root.parent/'HDBLAST_BLOCKS_20261229'/'weights.csv'):
        triple = tuple(int(r[k]) for k in ('t1','t2','t3'))
        assert all(x%2==0 for x in triple)
        if triple[1]>0 and sum(triple)<=60:
            weight[r['run'],r['stage']] += F(r['p'])
    for r in load(prior/'free.csv'):
        key = r['run'],r['stage']
        c = moments[key]
        c[one] = {0:1}
        K,e = energy[key]
        assert abs(e-float(r['E']))<1.e-7
        L = sqrt(float(r['L2']))
        yield key,c,e,L,budget[key[0]]-K-e,float(weight[key])


def variance(y, w):
    assert abs(w[0].imag)<1e-8
    f = {**w,**{-h:v.conjugate() for h,v in w.items() if h}}
    p = Counter(y)
    for i,a in f.items():
        for j,b in f.items():
            if i+j>=0:
                p[i+j] -= a*b
    return p


@lru_cache(None)
def beta(h, T):
    # Integral of g(u) exp(2ihTu) using moments about the midpoint.
    x = h*T
    a = 1.
    seq = [a]
    for k in range(1,48):
        a *= -x*x/(2*k*(2*k+7))
        seq.append(a)
    assert abs(a)<1.e-30
    return exp(1j*x)*fsum(seq)


def norm2(y,T):
    a = {h:c*beta(h,T) for h,c in y.items()}
    return upper(a,0),upper(a,.36-T)


def limits(m,e,L,U,T,theta,w):
    top = 2.1875*theta/T
    def at(i):
        a = i/1000
        g = 140*(a*(1-a))**3
        G = a**4*(35-84*a+70*a*a-20*a**3)
        z = m*(m+1)/4
        return top*(6*z*z+max(w,0)+2*L*U*T*(a-G/g))+e*(2.1875/g-1),a
    return min(at(i) for i in range(1,501))


def witness(q, d):
    # F = subset of the nonvacuum radial event, X = all nonradial.
    # Maximize X at fixed sqrt(F)=x and free overlap at least cos(d).
    assert 0<q<.5
    phi = asin(sqrt(q))
    if d>=phi:
        return 0.
    lo = sin(phi-d)
    x = max(lo, sqrt(q)*cos(d)/(10-9*q))
    y = (cos(d)-sqrt(q)*x)/sqrt(1-q)
    val = x*x+(y*y-1)/10
    assert val <= .9*lo*lo+1.e-12
    return max(0.,val)


def check_moments(m,A):
    from speed import wick
    # The radial one-pair probability density is proportional to
    # (2*r2**2-2)**2 in the level-two vacuum measure.
    weighted = {p:v*(1+F(p[1]*(p[1]+1),2)) for p,v in A.items()}
    assert vacuum_check(weighted) == sum(wick(m,False))
    assert vacuum_check(A)==F(3,2)*sum(multi(*s) for s in product(range(1,m+1),repeat=4))
    if m==3:
        assert dict(A)=={p:v for p,v in square().items() if v}


def check_profile():
    # Independent composite Simpson integration of every phase in the variance.
    n = 512
    for T in (.15,.20,.30):
        for h in range(13):
            a = 0j
            for j in range(1,n):
                x = j/n
                a += (4 if j%2 else 2)*140*(x*(1-x))**3*exp(2j*h*T*x)
            assert abs(a/(3*n)-beta(h,T))<2.e-10


def compute():
    V = potential()
    launches = list(inputs())
    assert len(launches)==12
    for m in LEVELS:
        A = full_square(m)
        check_moments(m,A)
        for key,c,e,L,credit,q in launches:
            w = coefficients(V,c)
            y = coefficients(A,c)
            v = variance(y,w)
            for T in (.15,.20,.30):
                U = sqrt(upper(y,.36-T/2))
                high = upper(w,.36-T)
                immediate,delayed = norm2(v,T)
                for area in (.005,.015,.03):
                    draw,split = limits(m,e,L,U,T,area,high)
                    def odd(t):
                        return 0. if m==3 else sin(min(pi/2,area*sqrt(t)))**2
                    yield dict(run=key[0],stage=key[1],M=m,T=T,area=area,E=e,L=L,U=U,w=high,
                               split=split,draw=draw,credit=credit,margin=credit-draw,
                               rms_now=sqrt(immediate),rms_all=sqrt(delayed),
                               odd_now=odd(immediate),odd_all=odd(delayed),q=q,
                               distance_now=witness(q,area*sqrt(immediate)),
                               distance_all=witness(q,area*sqrt(delayed)))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    check_profile()
    rows = list(compute())
    for r,s in zip((r for r in rows if r['M']==3 and r['T']!=.20),load(prior/'funding.csv'),strict=True):
        for k,v in s.items():
            assert str(r[k])==v or abs(r[k]-float(v))<1.e-8
    sample = [r for r in rows if r['area']==.005 and r['M'] in (4,5,6)]
    assert len(sample)==108 and max(r['odd_now'] for r in sample)<.081
    assert min(r['distance_all'] for r in sample)>.00796
    assert min(r['margin'] for r in rows if r['M']<=6)>199
    path = root/'clock.csv'
    if '--write' in sys.argv:
        with path.open('w') as out:
            wr = csv.DictWriter(out,rows[0],lineterminator='\n')
            wr.writeheader()
            wr.writerows(rows)
    for r,s in zip(rows,load(path),strict=True):
        for k,v in r.items():
            assert str(v)==s[k] or abs(v-float(s[k]))<1.e-8
    print(len(rows),'clock checks, smallest margin',min(r['margin'] for r in rows))
