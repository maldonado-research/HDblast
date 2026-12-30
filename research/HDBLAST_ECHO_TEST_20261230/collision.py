"""Parity speed bounds using only mean counts and the available expansion time."""
import csv
from fractions import Fraction
from math import exp, pi, sin, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
K = 5/6
A = 1/(4*sqrt(108))


def universal():
    # Prove the numerical constant in the sine envelope with rational arithmetic.
    k = Fraction(5,6)
    c = Fraction(1,6)-1/(120*k**4)
    assert (3/(11*c))**3*Fraction(8,11)**8 < k**4
    # Independent check of radial forward and reverse strengths. The nine
    # tensor components are symmetric traceless, hence their trace projector
    # subtracts one quarter of the squared radial pair matrix element.
    for n in range(0,102,2):
        annih = n*(n-1)-n*(n+2)/4
        create = (n+4)*(n+5)-(n+2)*(n+4)/4
        assert annih == 9*n*(n-2)/12
        assert create == 9*(n+4)*(n+6)/12
    for C in range(0,102,2):
        for m in range(0,C+1,2):
            for n in range(0,C-m+1,2):
                p = C-m-n
                f2 = m*p*(n+4)*(n+6)
                b2 = (m+1)*(p+9)*n*(n-2)
                assert 64*f2 <= (C+5)**4 and 64*b2 <= (C+10)**4
                if C<4:
                    assert f2==b2==0
    # For C=4,E=8, compare the exact bright and dark solutions to the
    # Taylor series of the 3 by 3 matrix acting directly on both vectors.
    g,h = sqrt(8/9),sqrt(2/3)
    w = sqrt(g*g+h*h)
    for s in (.0025,.33,pi/(2*w),pi/w):
        for a,b in ((g/w,h/w),(h/w,-g/w),(1,0),(0,1)):
            u,v,z = a,0,b
            amplitude = 0j
            for j in range(1,64):
                f = -1j*s/j
                u,v,z = f*g*v,f*(g*u+h*z),f*h*v
                amplitude += v
            assert abs(amplitude+1j*(g*a+h*b)*sin(w*s)/w)<1e-13


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def test(t,raw):
    key = t['run']
    counts = []
    for n in range(1,5):
        m = next(r for r in raw if r['run']==key and int(r['n'])==n)
        counts.append(n*(float(m['P'])+n*n*float(m['Q'])-n)/2)
    E = sum(n*c for n,c in enumerate(counts,1))
    assert abs(E-float(t['E']))<1e-8
    active,full = sum(counts[:3]),sum(counts)
    dt = float(t['timeMax'])
    q = 1/(1+exp(float(t['beta'])))
    assert 0<dt<.5 and abs(q-float(t['oddGibbs']))<1e-12
    target = q-.1
    z = dt/(16*pi*pi)
    def isolated(lam):
        cross = K**(1/3)/sqrt(A*lam*z)-10
        assert cross>=4
        return K**(4/3)*active/cross
    def all_terms(lam):
        return K*full*sqrt(lam*z)/2
    iso_min = K**(2/3)/(A*z*(10+K**(4/3)*active/target)**2)
    all_min = 4*target**2/(K*K*full**2*z)
    assert abs(isolated(iso_min)-target)<1e-12
    assert abs(all_terms(all_min)-target)<1e-12
    assert isolated(1)<.0532 and all_terms(1)<.2293
    assert iso_min>16.13 and all_min>1.62
    for C in range(4,1002,2):
        a = A*z*(C+10)**2
        assert sin(min(pi/2,a))**2/C <= isolated(1)/active
        assert sin(min(pi/2,C*(C-1)*z/4))**2/C <= all_terms(1)/full
    return dict(run=key,mean123=active,mean1234=full,timeMax=dt,oddGibbs=q,
                requiredOdd=target,singleUpper=isolated(1),fullUpper=all_terms(1),
                singleLambdaMin=iso_min,fullLambdaMin=all_min)


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--write']):
        raise SystemExit('python3 -IB collision.py [--write]')
    universal()
    source = HERE.parent/'HDBLAST_SUPPLY_20261230'
    with (source/'moments.csv').open() as f:
        moments = list(csv.DictReader(f))
    rows = [test(t,moments) for t in read('thermal.csv')]
    assert len(rows)==15 and len(moments)==60
    if sys.argv[1:]:
        with (HERE/'collision.csv').open('w',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    for a,b in zip(rows,read('collision.csv'),strict=True):
        assert a.keys()==b.keys() and a['run']==b['run']
        assert all(abs(float(b[k])-a[k])<1e-10 for k in a if k!='run')
    for k in list(rows[0])[1:]:
        vals = [r[k] for r in rows]
        print(k,min(vals),max(vals))
