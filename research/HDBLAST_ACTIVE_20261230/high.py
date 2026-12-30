"""Check the highest delay harmonic by phase cycling and an independent pair moment."""
from cmath import exp
from functools import lru_cache
from math import sin,cos,sqrt,pi
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import odd


@lru_cache(None)
def rotated(freq,T,d,phi):
    # In the physical free basis, rotating N2+2N4 shifts t for those two
    # multiplets by phi/2. Levels one and three have no such shift.
    out={ch:{s:0j for s in odd.shifts(ch)} for ch in odd.channels}
    for x,weight in odd.nodes():
        t=d+T*x
        u=[]
        for n,f in enumerate(freq,1):
            v=n*(t+(phi/2 if n%2==0 else 0.))
            u.append((cos(v)-1j*(f/n)*sin(v))/sqrt(2*f))
        for ch,amplitudes in out.items():
            for s in amplitudes:
                v=complex(weight)
                for n,(z,j) in enumerate(zip(u,map(int,s)),1):
                    v*=z**j*z.conjugate()**(ch.count(str(n))-j)
                amplitudes[s]+=v
    return out


def cycle(data,freq,T,d):
    top=0j
    for j in range(15):
        phi=pi*j/15
        v=rotated(freq,T,d,phi)
        C=0j
        for ch,G in data.items():
            C+=odd.weight(ch)*sum(g*v[ch][r].conjugate()*v[ch][s] for (r,s),g in G.items())
        assert C.real>=-1.e-8 and abs(C.imag)<1.e-8
        top+=exp(-14j*phi)*C.real/15
    return top


def pair_moment(cache,run,freq):
    import numpy as np
    a=np.load(Path(cache)/(run+'.npy'))
    b=a
    for n,l in [(2,1),(4,3)]:
        f=freq[n-1]
        alpha=(sqrt(n/f)+sqrt(f/n))/2
        beta=(sqrt(n/f)-sqrt(f/n))/2
        size=a.shape[n]
        k=np.arange(size+l)
        S=np.diag(2*np.sqrt(k[1:]*(k[:-1]+n*n/2)),1)
        op=alpha**2*S.T+beta**2*S+np.diag(alpha*beta*(4*k+n*n))
        projected=np.linalg.matrix_power(op,l)[:size,:size]
        b=np.moveaxis(np.tensordot(projected,b,axes=(1,n)),0,n)
    return np.vdot(a,b)


def check(file,cache=None):
    z=odd.curves(file)
    for run,data,freq in odd.inputs(file):
        a=z[run,.15].get(28,0)/odd.window(14,.15)**2
        for T in odd.durations:
            values=z[run,T]
            assert all(k not in values for k in (-26,-22,22,26))
            top=values.get(28,0)
            assert abs(top-a*odd.window(14,T)**2)<1.e-8
            for d in (0.,.143):
                assert abs(cycle(data,freq,T,d)-exp(28j*d)*top)<1.e-8
        if cache is not None:
            assert abs(a-pair_moment(cache,run,freq)/1920)<1.e-8
        print(run,'absolute top term at T=0.15 and T=0.20',
              *(abs(z[run,T].get(28,0)) for T in odd.durations))
    for run,data,freq in odd.inputs(odd.previous/'odd_gram.csv',True):
        for ch,G in data.items():
            values=odd.series(ch,G,freq,.2)
            assert all(abs(v)<1.e-10 for k,v in values.items() if abs(k)>16)
    print('15-phase extraction and the earlier empty-level limit checked')
    if cache is not None:
        print('Independent pair moments matched on all supplied launches')


if __name__=='__main__':
    if not __debug__ or len(sys.argv)>2:
        raise SystemExit('Use python3 -IB high.py [CACHE]')
    check(here/'odd_gram.csv',sys.argv[1] if len(sys.argv)==2 else None)
