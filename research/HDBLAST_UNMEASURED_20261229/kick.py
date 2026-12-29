"""Unmeasured, normally ordered, instantaneous quartic. Standard library."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
import cmath
import csv
import math
from pathlib import Path
import sys

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from kick_parity import cube,four_vertex
probe=root.parent/'HDBLAST_PROBE_20261229'
one=(0,0,0)
delays=(0.,.05,.10,.15,.20,.25,.30,.35)
cutoffs=(3,4,5,6,7,8,9,10,12,16)


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def multi(i,j,k,l):
    lo=max(abs(i-j),abs(k-l))+1
    hi=min(i+j,k+l)-1
    if (i+j+k+l)%2 or hi<lo:
        return 0
    return (hi-lo)//2+1


def character_check(i,j,k,l):
    # Midpoint angular integration on the three-sphere, independent of fusion.
    size=64
    terms=[]
    for r in range(size):
        t=math.pi*(r+.5)/size
        terms.append(math.prod(math.sin(n*t) for n in (i,j,k,l))/math.sin(t)**2)
    assert abs((2/size)*math.fsum(terms)-multi(i,j,k,l))<1.e-11


def radial(d,k):
    return math.prod(range(d,d+2*k,2))


def multiply(x,y):
    out=Counter()
    for a,v in x.items():
        for b,w in y.items():
            out[tuple(sorted(a+b))]+=v*w
    return out


def angular(r,j):
    # Nine independent Gaussians. Indices 0..2 have variance 1, 3..8 have 1/2.
    d=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
    e={pair:k for k,pair in enumerate(combinations(range(4),2),3)}
    entry={(k,):F(1,2) for k in range(3)}
    trace={(0,1,2):3}
    for (a,b),k in e.items():
        for t in range(3):
            w=d[a][t]+d[b][t]
            if w:
                trace[t,k,k]=3*w//2
    for a,b,c in combinations(range(4),3):
        trace[e[a,b],e[a,c],e[b,c]]=6
    poly={():1}
    for m in range(r):
        poly=multiply(poly,entry if m<j else trace)
    out=F(0)
    for ids,v in poly.items():
        p=Counter(ids)
        if all(count%2==0 for count in p.values()):
            out+=v*math.prod(radial(1,count//2)*F(1,1 if k<3 else 2)**(count//2)
                             for k,count in p.items())
    return out/radial(9,3*r//2-j)


def parity_poly(r):
    return {(r//2,j,3*r//2-j):
            3**(r//2)*math.comb(r,j)*2**j*angular(r,j)*4**r for j in range(r+1)}


def power(ids):
    return tuple(ids.count(n) for n in range(1,4))


def adjusted(poly):
    return {k:v*math.prod(F((n*n)**j,radial(n*n,j)) for n,j in enumerate(k,1))
            for k,v in poly.items()}


def potential():
    p=Counter()
    for i,j in product(range(4),repeat=2):
        p[power([i,j])]+=3*(-3)**((i==0)+(j==0))
    return adjusted(p)


def quadratic(M):
    p=Counter()
    vacuum=floor=0
    for i,j in product(range(4),repeat=2):
        for k in range(1,M+1):
            p[power([i,j,k])]+=72*(-3)**((i==0)+(j==0))*(1 if k<=3 else F(k,2))
    for i,j,k in product(range(1,M+1),repeat=3):
        ids=[i,j,k]
        for l in range(1,M+1):
            val=6*l*multi(i,j,k,l)
            vacuum+=val
            if min(i,j,k,l)>3:
                floor+=val
            if val:
                p[power(ids)]+=val*math.prod(F(2,n) for n in ids if n<=3)
    return adjusted(p),vacuum,floor


def vacuum_check(poly):
    return sum(v*math.prod(F(radial(n*n,j),(2*n)**j) for n,j in enumerate(k,1))
               for k,v in poly.items())


def mean(poly,coeff,s,deriv=False):
    parts=[]
    for k,value in poly.items():
        for h,c in coeff[k].items():
            factor=2j*h if deriv else 1
            parts.append(float(value)*(1 if h==0 else 2)*(c*cmath.exp(2j*h*s)*factor).real)
    return math.fsum(parts)


def calculate():
    for ids in combinations(range(1,17),4):
        character_check(*ids)
    for ids in product(range(1,5),repeat=4):
        character_check(*ids)
    # Orthogonality after summing the sixth edge, including labels above the cutoff.
    for a,b,c,d,e in product((2,3,5,6,7,8),repeat=5):
        if multi(1,a,b,c)*multi(1,d,e,c):
            assert sum(c*f*four_vertex((a,b,c,d,e,f)) for f in range(1,16))==1
    V=potential()
    A,D=parity_poly(2),parity_poly(4)
    assert angular(2,1)==0 and angular(2,2)==F(1,12)
    assert vacuum_check(V)==0
    # Four creators, with exactly one n=1. The remaining three fuse to a singlet.
    odd_vac=sum(6*multi(1,i,j,k) for i,j,k in product((2,3),repeat=3))
    assert vacuum_check(A)==odd_vac
    Q={}
    uv=[]
    for M in cutoffs:
        poly,vacuum,floor=quadratic(M)
        assert vacuum_check(poly)==vacuum and vacuum>=floor
        Q[M]=poly
        uv.append(dict(M=M,vacuum=vacuum,high_only=floor,floor_at_015=floor*.15**2,
                       vacuum_at_015=vacuum*.15**2))
    print('vacuum parity',odd_vac,'parity moment polynomials',A,D)
    print('first coefficients',uv[:6])
    moments=defaultdict(lambda:defaultdict(dict))
    for r in load(root/'kick_moments.csv'):
        key=(r['run'],r['stage'])
        exponents=tuple(int(r[k]) for k in ('i','j','k'))
        moments[key][exponents][int(r['h'])]=complex(float(r['real']),float(r['imag']))
    assert len(moments)==12
    budget={r['run']:float(r['budget']) for r in load(probe/'clock.csv')}
    energy={(r['run'][:-4],r['stage']):float(r['K'])+float(r['free'])
            for r in load(probe/'release.csv') if r['run'].endswith('_150')}
    cov={(r['run'][:-4],r['stage'],int(r['n'])):tuple(float(r[k]) for k in ('Q','P','C'))
         for r in load(probe/'moments.csv') if r['run'].endswith('_150')}
    values=[]
    for key,c in sorted(moments.items()):
        run,stage=key
        c[one]={0:1}
        credit=budget[run]-energy[key]
        assert credit>0
        for s in delays:
            for n in range(1,4):
                q,p,b=cov[run,stage,n]
                x,y=math.cos(n*s),math.sin(n*s)/n
                expect=n*n*(q*x*x+p*y*y+2*b*x*y)
                assert abs(mean({power([n]):1},c,s)-expect)<2.e-7*(1+expect)
            v=mean(V,c,s)
            linear=-mean(V,c,s,True)
            a,d=mean(A,c,s),mean(D,c,s)
            assert a>0 and d>=a*a
            # Optimize the fourth-order lower bound over theta^2.
            t=math.sqrt(1.5*a/d)
            low=.5*t*t*a
            row=dict(run=run,stage=stage,delay=s,credit=credit,V=v,linear=linear,
                     odd2=a,odd4=d,theta_star=t,odd_lo=low,odd_hi=2*low)
            for M in cutoffs:
                z=mean(Q[M],c,s)
                assert z>0
                work=.15*linear+.15**2*z
                edge=(math.sqrt(linear**2+4*z*credit)-linear)/(2*z)
                assert abs(edge*linear+edge**2*z-credit)<1.e-9
                if M==3:
                    row['work_star']=t*linear+t*t*z
                row.update({f'C{M}':z,f'W{M}':work,f'edge{M}':edge})
            values.append(row)
    # Identical protocol for each matched pair. No initial free-sector measurement.
    match=[]
    delay=.15
    for M in (3,4,5,6,7,8):
        pa,pd=cube(M,2,adjusted),cube(M,4,adjusted)
        if M==3:
            assert pa=={k:v for k,v in A.items() if v}
            assert pd=={k:v for k,v in D.items() if v}
        assert vacuum_check(pa)==sum(6*multi(1,*ids)
                                for ids in product(range(2,M+1),repeat=3))
        for run in sorted(k for k,stage in moments if stage=='ground'):
            for t in (.015,.005,.001):
                row=dict(run=run,M=M,delay=delay,theta=t)
                for stage in ('pulse','ground'):
                    c=moments[run,stage]
                    a=mean(pa,c,delay)
                    d=mean(pd,c,delay)
                    assert d>=a*a and a>0
                    lo=max(0,t*t*a-t**4*d/3)
                    hi=min(t*t*a,1.)
                    assert 0<=lo<=hi
                    z=mean(Q[M],c,delay)
                    w=-t*mean(V,c,delay,True)+t*t*z
                    row.update({stage+'_A':a,stage+'_D':d,stage+'_lo':lo,
                                stage+'_hi':hi,stage+'_work':w})
                row['gap_lo']=row['pulse_lo']-row['ground_hi']
                row['gap_hi']=row['pulse_hi']-row['ground_lo']
                if t==.005:
                    assert row['gap_lo']>.00050
                    assert all((row[k+'_work']<0)==(M<=5) for k in ('pulse','ground'))
                match.append(row)
    return values,uv,match


def save(name,rows):
    path=root/name
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            table=csv.DictWriter(f,rows[0],lineterminator='\n')
            table.writeheader()
            table.writerows(rows)
    for out,ref in zip(rows,load(path),strict=True):
        assert out.keys()==ref.keys()
        for k,v in out.items():
            if isinstance(v,str):
                assert ref[k]==v
            else:
                assert math.isclose(float(ref[k]),v,abs_tol=1.e-9,rel_tol=1.e-9)
    print(name,len(rows),'rows matched')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rows,uv,match=calculate()
    save('kick.csv',rows)
    save('kick_uv.csv',uv)
    save('kick_match.csv',match)
