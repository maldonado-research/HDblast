"""Jointly odd counts at levels two and four after a weak spring pulse."""
import cmath
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import combinations_with_replacement,product
import math
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
previous=here.parent/'HDBLAST_FOURTH_LEVEL_20261229'
channels=('1234','2224','2334','2444')
durations=(.15,.20)


def read(file):
    with Path(file).open() as stream:
        yield from csv.DictReader(stream)


def weight(ch):
    a,b,c,d=map(int,ch)
    m=len(set(range(abs(a-b)+1,a+b,2)) & set(range(abs(c-d)+1,c+d,2)))
    perm=24//math.prod(math.factorial(ch.count(n)) for n in '1234')
    return perm**2*a*b*c*d*m


def shifts(ch):
    return [''.join(s) for s in product(*('0123'[:1+ch.count(n)] for n in '1234'))]


@lru_cache(None)
def window(w,T):
    """Unit-area transform of (8/3) sin^4(pi*x), delay excluded."""
    u=w*T/2
    sinc=lambda t: math.sin(t)/t if t else 1.
    return cmath.exp(1j*u)*(sinc(u)+2/3*(sinc(u+math.pi)+sinc(u-math.pi))
                           +(sinc(u+2*math.pi)+sinc(u-2*math.pi))/6)


def vacuum(T):
    return math.fsum(scale*abs(window(w,T))**2 for w,scale in ((10,42),(12,36),(14,12)))


@lru_cache(None)
def modes(ch,r,freq):
    """Expand the four coordinate factors in physical frequencies."""
    a={0:1.}
    for n,(j,f) in enumerate(zip(map(int,r),freq),1):
        for i in range(ch.count(str(n))):
            sign=-1 if i<j else 1
            b=defaultdict(float)
            for w,v in a.items():
                for s in (-1,1):
                    b[w+s*n]+=v*(1+s*sign*f/n)/(2*math.sqrt(2*f))
            a=b
    return a


def series(ch,gram,freq,T):
    """G_rs=<v_r|v_s>. Keep cross terms at all signed frequency differences."""
    z=defaultdict(complex)
    factor=weight(ch)
    transfer={r:{w:window(w,T)*x for w,x in modes(ch,r,freq).items()} for r in shifts(ch)}
    for (r,s),value in gram.items():
        if not value:
            continue
        for w,a in transfer[r].items():
            scale=factor*value*a.conjugate()
            for j,b in transfer[s].items():
                z[j-w]+=scale*b
    for k,v in z.items():
        assert k%2==0 and abs(k)<=28 and abs(v-z.get(-k,0).conjugate())<1.e-8
    return z


def inputs(file,append_vacuum=False):
    grams=defaultdict(lambda:defaultdict(dict))
    freqs={}
    for r in read(file):
        run=r['run']
        ch=r['channel']
        freq=tuple(float(r['f'+n]) for n in ('123' if append_vacuum else '1234'))
        v=complex(float(r['real']),float(r['imag']))
        s,t=r['left'],r['right']
        if append_vacuum:
            run+='_'+r['stage']
            freq+=(4.,)
            s+='0'
            t+='0'
            v*=math.factorial(ch.count('4'))
        assert freqs.setdefault(run,freq)==freq and all(0<f<math.inf for f in freq)
        G=grams[run][ch]
        assert s<=t and (s,t) not in G and math.isfinite(abs(v))
        if s==t:
            assert abs(v.imag)<1.e-10 and v.real>=0
        G[s,t]=v
        G[t,s]=v.conjugate()
    assert grams
    for run,data in grams.items():
        assert set(data)==set(channels)
        for ch,G in data.items():
            ids=[i for i in shifts(ch) if not append_vacuum or i[-1]=='0']
            assert set(G)==set(product(ids,repeat=2))
        yield run,data,freqs[run]


def curves(gram_csv_path):
    """Map (run,T) to all coefficients of exp(+i*k*d), including negative k."""
    out={}
    for run,data,freq in inputs(gram_csv_path):
        for T in durations:
            total=defaultdict(complex)
            for ch,gram in data.items():
                for w,y in series(ch,gram,freq,T).items():
                    total[w]+=y
            out[run,T]=dict(total)
    return out


def at(z,d):
    return math.fsum((v*cmath.exp(1j*k*d)).real for k,v in z.items())


def nodes(n=24):
    # Gauss-Legendre quadrature for a separate time-domain check.
    for i in range(n):
        z=math.cos(math.pi*(i+.75)/(n+.5))
        for _ in range(10):
            q,p=0.,1.
            for j in range(1,n+1):
                q,p=p,((2*j-1)*z*p-(j-1)*q)/j
            derivative=n*(q-z*p)/(1-z*z)
            z-=p/derivative
        x=(1+z)/2
        yield x,(8/3)*math.sin(math.pi*x)**4/((1-z*z)*derivative**2)


@lru_cache(None)
def direct(ch,freq,T,d):
    js=shifts(ch)
    a={s:0j for s in js}
    for x,b in nodes():
        t=d+T*x
        u=[(math.cos(n*t)-1j*(f/n)*math.sin(n*t))/math.sqrt(2*f)
           for n,f in enumerate(freq,1)]
        for s in js:
            a[s]+=b*math.prod(z**j*z.conjugate()**(ch.count(str(n))-j)
                              for n,(z,j) in enumerate(zip(u,map(int,s)),1))
    return a


def check_previous():
    # Insert the fourth free vacuum into the archived three-level moment table.
    old={(r['run']+'_'+r['stage']):float(r['coefficient'])
         for r in read(previous/'odd_filter.csv')}
    seen=set()
    for key,data,freq in inputs(previous/'odd_gram.csv',True):
        total=sum(at(series(ch,g,freq,.20),0) for ch,g in data.items())
        assert abs(total-old[key])<1.e-7
        seen.add(key)
    assert len(seen)==12 and seen==old.keys()


def check(file):
    candidates=[''.join(c) for c in combinations_with_replacement('1234',4)]
    assert tuple(c for c in candidates if c.count('2')%2 and c.count('4')%2 and weight(c))==channels
    assert [weight(c) for c in channels]==[13824,512,20736,4096]
    for T in (0.,*durations):
        y=0.
        for ch in channels:
            amp=math.prod(math.factorial(ch.count(n)) for n in '1234')
            z=series(ch,{('0000','0000'):amp},(1.,2.,3.,4.),T)
            y+=at(z,.073)
        assert abs(y-vacuum(T))<1.e-10
    check_previous()
    values=curves(file)
    for run,data,freq in inputs(file):
        for T in durations:
            for d in (0.,.079,.16):
                total=0j
                for ch,G in data.items():
                    v=direct(ch,freq,T,d)
                    total+=weight(ch)*sum(g*v[r].conjugate()*v[s] for (r,s),g in G.items())
                assert abs(total-at(values[run,T],d))<1.e-9*max(1.,abs(total))
                assert total.real>-1.e-9
    print('Vacuum, prior 12 inputs and',len(values),'new timing curves checked')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    check(Path(sys.argv[1]) if len(sys.argv)>1 else here/'odd_gram.csv')
