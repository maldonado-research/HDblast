"""Work and recoil of a one-period actuator on a four-level radial preparation."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import cmath
import csv
import math
import sys


root=Path(__file__).resolve().parent
parts=('low','four','product','covariance')
periods=(.15,.20)
U=40


def read(path):
    with Path(path).open() as f:
        yield from csv.DictReader(f)


def moments(path):
    v=defaultdict(lambda: {p:{} for p in parts})
    for row in read(path):
        w=int(row['w'])
        a=complex(float(row['real']),float(row['imag']))
        target=v[row['run']][row['part']]
        assert w in range(0,17,2) and w not in target and cmath.isfinite(a)
        assert w or a.imag==0
        target[w]=a
        target[-w]=a.conjugate()
    assert v and all(set(m)==set(range(-16,17,2)) for x in v.values() for m in x.values())
    return v


def add(maps):
    z=defaultdict(complex)
    for m in maps:
        for w,a in m.items():
            z[w]+=a
    return dict(z)


def at(a,d):
    return sum(v*cmath.exp(1j*w*d) for w,v in a.items())


def window(z):
    return cmath.exp(1j*z)*(math.sin(z)/z) if z else 1.


def work(m,T):
    # Fourier transform of the normalized squared displacement.
    z={}
    for w,v in m.items():
        x=w*T/2
        assert abs(x)<math.pi
        z[w]=-1j*w*v*window(x)*4*math.pi**4/((math.pi**2-x*x)*(4*math.pi**2-x*x))
    return z


def curves(csv_path):
    """Map (run,T) to the signed-frequency series of linear field work."""
    return {(key,T):work(add(m.values()),T) for key,m in moments(csv_path).items() for T in periods}


def recoil(m,T):
    # Endpoint q'/Omega + i q per unit nominal area in the weak limit.
    z={}
    for w,v in m.items():
        x=w*T/2
        z[w]=-4*math.tau*v/(3*U*T)*(window(x-math.pi)-.5*(window(x)+window(x-math.tau)))
    return z


@lru_cache(None)
def by_integral(w,T):
    # Integration by parts for work. Direct retarded solution for the recoil.
    n=2048
    L=Z=0j
    for i in range(n):
        u=(i+.5)/n
        phase=cmath.exp(1j*w*T*u)
        a=math.pi*u
        L+=32*math.pi/3*math.sin(a)**3*math.cos(a)*phase
        Z+=cmath.exp(-2j*a)*(1-math.cos(2*a))*phase
    return L/(n*T),-4*math.tau*Z/(3*U*n*T)


def check_period(m,T):
    L=work(m,T)
    Z=recoil(m,T)
    for w,v in m.items():
        a,b=by_integral(w,T)
        assert abs(a*v-L[w])<1.e-9*(1+abs(v))
        assert abs(b*v-Z[w])<1.e-9*(1+abs(v))
        assert abs(U*(Z[w]-Z[-w].conjugate())/(2j)-L[w])<1.e-10*(1+abs(L[w]))
    return L,Z


def bound(a,absolute=False):
    # Bound all d in [0,.16]. The segment joining complex endpoints may
    # pass closer to the origin than either endpoint.
    h=.16/512
    err=h*h/8*math.fsum(w*w*abs(v) for w,v in a.items())
    v=[at(a,i*h) for i in range(513)]
    if not absolute:
        assert max(abs(x.imag) for x in v)<1.e-9
        return min(x.real for x in v)-err,max(x.real for x in v)+err
    def distance(x,y):
        u=y-x
        q=min(1.,max(0.,-(x.conjugate()*u).real/abs(u)**2)) if u else 0.
        return abs(x+q*u)
    lo=min(distance(x,y) for x,y in zip(v,v[1:]))
    return max(0.,lo-err),max(map(abs,v))+err


def results(path):
    for run,m in sorted(moments(path).items()):
        for T in periods:
            L,Z=check_period(add(m.values()),T)
            contrib={p:at(work(m[p],T),0).real for p in parts}
            now=at(L,0).real
            assert abs(sum(contrib.values())-now)<1.e-9
            z=at(Z,0)
            lo,hi=bound(L)
            r,s=bound(Z,True)
            yield dict(run=run,T=T,L=now,**contrib,q1=z.imag,speed1=z.real,
                       residual2=U*abs(z)**2/2,L_min=lo,L_max=hi,Z_min=r,Z_max=s)


def old():
    # Fourth level in free vacuum. Its normal-ordered factors have zero mean.
    prior=root.parent/'HDBLAST_UNMEASURED_20261229'
    reference=root.parent/'HDBLAST_FOURTH_LEVEL_20261229'
    data=defaultdict(lambda:defaultdict(complex))
    for r in read(prior/'kick_moments.csv'):
        p=tuple(int(r[s]) for s in 'ijk')
        if sum(p)==1:
            c=-18
        elif sum(p)==2:
            if 2 in p:
                n=p.index(2)+1
                c=3*n*n/(n*n+2)
            else:
                c=6
        else:
            continue
        data[r['run'],r['stage']][2*int(r['h'])]+=c*complex(float(r['real']),float(r['imag']))
    checked=0
    for r in read(reference/'filter_recoil.csv'):
        T=float(r['T'])
        if T not in periods:
            continue
        m=data[r['run'],r['stage']].copy()
        m[0]+=27
        m.update({-w:x.conjugate() for w,x in m.items() if w>0})
        L,Z=check_period(m,T)
        assert abs(at(L,0)-float(r['W1']))<1.e-9
        assert abs(at(Z,0)-complex(float(r['speed1']),float(r['q1'])))<1.e-9
        checked+=1
    assert checked==24
    print('Recovered',checked,'previous work and recoil results')


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--write']):
        raise SystemExit('Run python3 -IB work.py [--write]')
    old()
    out=list(results(root/'work_modes.csv'))
    dest=root/'work.csv'
    if '--write' in sys.argv:
        with dest.open('w',newline='') as f:
            table=csv.DictWriter(f,out[0],lineterminator='\n')
            table.writeheader()
            table.writerows(out)
    for expected,row in zip(out,read(dest),strict=True):
        for k,v in expected.items():
            if isinstance(v,str):
                assert row[k]==v
            else:
                assert math.isclose(v,float(row[k]),abs_tol=2.e-9,rel_tol=2.e-9),(k,v,row[k])
    print('Verified',len(out),'occupied-level work and recoil results')
