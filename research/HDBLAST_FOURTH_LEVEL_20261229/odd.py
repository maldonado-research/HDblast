"""Weak smooth response of joint odd levels 2 and 4. Standard library."""
import cmath
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import product
import math
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from odd_timing import compare,vacuum,filter_curve
prev=here.parent/'HDBLAST_UNMEASURED_20261229'
probe=here.parent/'HDBLAST_PROBE_20261229'
channels=('1234','2224','2334','2444')
durations=(.15,.20,.30)
delays=(0.,.04,.15)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write(name,rows):
    path=here/name
    if '--write' in sys.argv:
        with path.open('w',newline='') as stream:
            table=csv.DictWriter(stream,rows[0].keys(),lineterminator='\n')
            table.writeheader()
            table.writerows(rows)
    for row,ref in zip(rows,read(path),strict=True):
        assert row.keys()==ref.keys()
        for k,v in row.items():
            if isinstance(v,str):
                assert ref[k]==v
            else:
                assert math.isclose(float(ref[k]),v,abs_tol=1.e-8,rel_tol=1.e-9)
    print(name,len(rows),'rows verified')


def weight(channel):
    ns=tuple(map(int,channel))
    a,b,c,d=ns
    m=len(set(range(abs(a-b)+1,a+b,2)) & set(range(abs(c-d)+1,c+d,2)))
    h=ns.count(4)
    perm=24//math.prod(math.factorial(ns.count(n)) for n in range(1,5))
    return perm**2*math.prod(ns)*m*math.factorial(h)/8**h


@lru_cache(None)
def envelope(x):
    # Centered Fourier transform of beta(4,4), argument x = frequency * length.
    term=total=1.
    assert abs(x)<=4.21
    for k in range(18):
        term*=-x*x/(8*(k+1)*(2*k+9))
        total+=term
    assert abs(term)<1.e-25
    return total


def gauss(size):
    # Independent time integral using Legendre roots on [-1,1].
    for i in range(size):
        z=math.cos(math.pi*(i+.75)/(size+.5))
        for _ in range(10):
            q,p=0.,1.
            for j in range(1,size+1):
                q,p=p,((2*j-1)*z*p-(j-1)*q)/j
            derivative=size*(q-z*p)/(1-z*z)
            z-=p/derivative
        x=(1+z)/2
        yield x,140*x**3*(1-x)**3/((1-z*z)*derivative**2)


@lru_cache(None)
def modes(channel,r,freq):
    """Expand one transfer factor, keyed by (free-energy change, number change)."""
    h=channel.count('4')
    table={(4*h,h):1.}
    for n,(j,f) in enumerate(zip(map(int,r),freq),1):
        l=channel.count(str(n))
        for k in range(l):
            sign=-1 if k<j else 1
            out=defaultdict(float)
            for (w,v),coef in table.items():
                for s in (-1,1):
                    out[w+s*n,v+s]+=coef*(1+s*sign*f/n)/(2*math.sqrt(2*f))
            table=out
    return table


@lru_cache(None)
def direct(channel,r,freq,T,d):
    value=0j
    for x,b in gauss(18):
        t=d+T*x
        z=b*cmath.exp(4j*channel.count('4')*t)
        for n,(j,f) in enumerate(zip(map(int,r),freq),1):
            u=(math.cos(n*t)-1j*(f/n)*math.sin(n*t))/math.sqrt(2*f)
            z*=u**j*u.conjugate()**(channel.count(str(n))-j)
        value+=z
    analytic=sum(a*envelope(w*T)*cmath.exp(1j*w*(d+T/2))
                 for (w,v),a in modes(channel,r,freq).items())
    assert abs(analytic-value)<2.e-13
    return value


def series(channel,gram,freq,T,raw=None):
    """Full signed-frequency series in delay. Input Gram is Hermitian."""
    W=weight(channel)
    z=defaultdict(complex)
    joint=0j
    for (r,s),entry in gram.items():
        for (w,a),u in modes(channel,r,freq).items():
            for (j,b),v in modes(channel,s,freq).items():
                if raw is not None:
                    raw[w,j]+=W*entry*u*v
                coef=W*entry*u*v*envelope(w*T)*envelope(j*T)
                z[j-w]+=coef*cmath.exp(.5j*(j-w)*T)
                if j==w and a==b:
                    joint+=coef
    assert abs(joint.imag)<1.e-8
    if channel!='1234':
        assert abs(joint-z[0])<1.e-8
    for k,v in z.items():
        assert k%2==0 and abs(v-z[-k].conjugate())<1.e-8
    return z,joint.real


def at(z,d):
    return math.fsum((v*cmath.exp(1j*k*d)).real for k,v in z.items())


def extrema(z,T):
    h=(.36-T)/512
    y=[at(z,j*h) for j in range(513)]
    pad=h*h*sum(k*k*abs(v) for k,v in z.items())/8
    return min(y)-pad,max(y)+pad,pad


def tests(key,parts,cov,moments,freq,grams):
    run,stage=key
    q,p,c=cov[key]
    def mean(ijk,d):
        return sum((1 if k==0 else 2)*(v*cmath.exp(2j*k*d)).real
                   for k,v in moments[key][ijk].items())
    # Independent equal-time coordinates from the earlier Fourier table.
    for ch,scale in zip(channels,(48.,2.,144/11,12.)):
        z,_=series(ch,grams[ch],freq,0)
        ijk=tuple(ch.count(str(n)) for n in (1,2,3))
        for d in (*delays,.231,.673):
            expected=scale*mean(ijk,d)
            assert abs(at(z,d)-expected)<3.e-8*(1+expected)
    # Pure second moments suffice for the smooth 2444 term.
    for T in durations:
        for d in delays:
            def F(w):
                return envelope(w*T)*cmath.exp(1j*w*(d+T/2))
            a=(F(14)+F(10))/2
            b=(F(14)-F(10))/(4j)
            expected=48*(q*abs(a)**2+p*abs(b)**2+2*(a.conjugate()*b*(c+.5j)).real)
            assert abs(at(parts[T,'2444'],d)-expected)<3.e-7*(1+expected)


def calculate():
    assert [weight(ch) for ch in channels]==[1728.,64.,2592.,48.]
    cov={(r['run'][:-4],r['stage']):tuple(float(r[k]) for k in ('Q','P','C'))
         for r in read(probe/'moments.csv') if r['run'].endswith('_150') and r['n']=='2'}
    mom=defaultdict(lambda:defaultdict(dict))
    for r in read(prev/'kick_moments.csv'):
        key=r['run'],r['stage']
        ijk=tuple(int(r[k]) for k in ('i','j','k'))
        mom[key][ijk][int(r['h'])]=complex(float(r['real']),float(r['imag']))
    freq={}
    grams=defaultdict(lambda:defaultdict(dict))
    for r in read(here/'odd_gram.csv'):
        key=r['run'],r['stage']
        f=tuple(float(r[k]) for k in ('f1','f2','f3'))
        assert freq.setdefault(key,f)==f
        g=grams[key][r['channel']]
        s,t=r['left'],r['right']
        z=complex(float(r['real']),float(r['imag']))
        g[s,t]=z
        g[t,s]=z.conjugate()
    assert len(grams)==12
    rows=[]
    harmonic=[]
    curves={}
    raw=defaultdict(lambda:defaultdict(complex))
    for key,data in sorted(grams.items()):
        run,stage=key
        assert sum(map(len,data.values()))==120
        parts={}
        for T in durations:
            total=defaultdict(complex)
            joint=0.
            for ch in channels:
                z,j=series(ch,data[ch],freq[key],T,raw[key] if T==.15 else None)
                parts[T,ch]=z
                joint+=j
                for w,v in z.items():
                    total[w]+=v
                for d in delays:
                    check=weight(ch)*sum(entry*direct(ch,r,freq[key],T,d).conjugate()
                                         *direct(ch,s,freq[key],T,d)
                                         for (r,s),entry in data[ch].items())
                    assert abs(check-at(z,d))<3.e-8
            for k,v in sorted(total.items()):
                if k>=0:
                    harmonic.append(dict(run=run,stage=stage,T=T,k=k,real=v.real,imag=v.imag))
            low,high,pad=extrema(total,T)
            dmin,dmax,dpad=extrema({k:1j*k*v for k,v in total.items()},T)
            assert dmin>361 and total[0].real>1.115*high and joint>1.079*total[0].real
            curves[run,stage,T]=total
            for d in delays:
                base=sum(v*envelope(w*T)**2 for (w,_),v in vacuum().items())
                if (T==.20 and d==0) or (T==.15 and d==.04):
                    assert (at(total,d)>base)==('b1' in run and stage=='pulse')
                r=dict(run=run,stage=stage,T=T,delay=d,within_auxiliary_time=int(T+d<=.35),
                       coefficient=at(total,d),vacuum=base,energy=total[0].real,joint=joint,
                       low=low,high=high,pad=pad,dmin=dmin,dmax=dmax,dpad=dpad)
                for ch in channels:
                    r['v'+ch]=at(parts[T,ch],d)
                    assert r['v'+ch]>0
                rows.append(r)
        tests(key,parts,cov,mom,freq[key],data)
    diff=[]
    for (run,stage,T),z in sorted(curves.items()):
        if stage!='pulse':
            continue
        ctrl=curves[run.replace('b0','b1'),'ground',T]
        delta={k:z[k]-ctrl[k] for k in z}
        lo,hi,pad=extrema(delta,T)
        dmin,dmax,dpad=extrema({k:1j*k*v for k,v in delta.items()},T)
        assert (dmax<0 if 'b0' in run else dmin>0 and lo>24.42)
        diff.append(dict(run=run,T=T,d0=at(delta,0),d04=at(delta,.04),d15=at(delta,.15),
                         low=lo,high=hi,pad=pad,dmin=dmin,dmax=dmax,dpad=dpad))
    return rows,harmonic,diff,*compare(envelope,raw,at,curves),filter_curve(raw)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    for name,rows in zip(('odd.csv','odd_harmonics.csv','odd_diff.csv','odd_timing.csv','odd_plot.csv','odd_filter.csv'),calculate(),strict=True):
        write(name,rows)
