"""Compare one standing wave with a geometric thermal law."""
from pathlib import Path
from math import exp,fsum,sqrt,log,isclose
from csv import DictReader,DictWriter
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from counts import M,L,squeezed

def configurations(upper,modes):
    # Euler transform of product (1-s z^n)^(-n^2)
    def calc(s):
        mult=[0]*(upper+1)
        for n in range(1,modes+1):
            for j in range(n,upper+1,n):
                mult[j]+=n**3*s**(j//n)
        d=[1]
        for j in range(1,upper+1):
            val,r=divmod(sum(map(int.__mul__,mult[1:j+1],d[::-1])),j)
            assert not r
            d.append(val)
        return d
    a,b=calc(1),calc(-1)
    assert all(x>=abs(y) and (x+y)%2==0 for x,y in zip(a,b,strict=True))
    return [[(x+s*y)//2 for x,y in zip(a,b,strict=True)] for s in (1,-1)]

def tiny():
    # Distinguishable oscillators with energy 1,2,2,2,2.
    from itertools import product
    states=list(product(range(9),*([range(5)]*4)))
    d=configurations(8,2)
    for e in range(0,9,2):
        a=[x for x in states if x[0]+2*sum(x[1:])==e and sum(x)%2==0]
        assert len(a)==d[0][e]
        for i,n in enumerate([1,2]):
            for k in range(1,e//n+1):
                assert sum(x[i]>=k for x in a)==d[k%2][e-k*n]

def data(file):
    with (root/file).open() as f:
        return list(DictReader(f))

def variation(n,beta,occupation,P,d):
    # Keep a single overflow bin after occupation 95.
    b=exp(-beta*n)
    z=occupation/(1+occupation)
    w=sqrt(1-z)
    direct=[]
    mixed=[]
    previous=fsum(P)
    for k in range(96):
        t=(k+1)*n
        tail=fsum(P[j]*(d[(k+1)%2][2*j-t]/d[0][2*j]) for j in range((t+1)//2,len(P)))
        assert tail<=previous+1.e-15
        direct.append(w if k%2==0 else 0.)
        if k%2==0:
            w*=z*(k+1)/(k+2)
        mixed.append(previous-tail)
        previous=tail
    def compare(law,overflow):
        distance=.5*(fsum(abs(v-(1-b)*b**i) for i,v in enumerate(law))+abs(overflow-b**96))
        # Difference between exact TV and merged-bin TV is at most the smaller tail.
        return distance,min(overflow,b**96)
    before,u=compare(direct,max(0.,1-fsum(direct)))
    after,v=compare(mixed,previous)
    assert before>=b/(1+b)-1.e-12
    assert abs(fsum(mixed)+previous-1)<1.e-12
    free=direct+[max(0.,1-fsum(direct))]
    steady=mixed+[previous]
    target=[(1-b)*b**i for i in range(96)]+[b**96]
    # Half the l1 difference is convex in the surviving fraction.
    def distance(fraction):
        return .5*fsum(abs(fraction*x+(1-fraction)*y-z)
                       for x,y,z in zip(free,steady,target,strict=True))
    assert isclose(before,distance(1),abs_tol=1.e-13) and isclose(after,distance(0),abs_tol=1.e-13)
    def limit(tolerance):
        if after>tolerance:
            # Right derivative at 0 certifies impossibility for this mixture if nonnegative.
            derivative=.5*fsum((1 if y>z else -1)*(x-y) if y!=z else abs(x-y)
                               for x,y,z in zip(free,steady,target,strict=True))
            assert derivative>0
            return None
        if before<=tolerance:
            return 0.
        lo,hi=0.,1.
        for _ in range(60):
            mid=(lo+hi)/2
            if distance(mid)<=tolerance:
                lo=mid
            else:
                hi=mid
        assert abs(distance(lo)-tolerance)<1.e-13
        return -log(lo)
    tau=limit(.01)
    tight=limit(.01-1.e-10)
    assert tau==tight or abs(tau-tight)<2.e-7
    return before,after,max(u,v),tau

def results():
    tiny()
    d=configurations(2*L,M)
    spectrum=data('outgoing.csv')
    for a,f in zip(data('counts.csv'),data('release_windows.csv'),strict=True):
        assert (a['source'],a['factor'])==(f['source'],f['factor'])
        modes=[(int(b['n']),float(b['occupation'])) for b in spectrum
               if b['source']==a['source'] and b['factor']==a['factor']]
        assert len(modes)==M
        P,_=squeezed(modes)
        cap=float(a['Chernoff_E_gt_5000'])
        assert cap<6.e-16 and abs(fsum(P)-1)<1.e-12
        budget=log(4/float(f['release']))
        for n in (1,2,5,10):
            direct,mixed,bound,tau=variation(n,float(a['beta_Planck']),modes[n-1][1],P,d)
            assert bound+cap<1.e-12
            yield dict(source=a['source'],factor=a['factor'],n=n,free_TV=direct,uniform_TV=mixed,
                       tail_bound=bound+cap,log_radius=budget,depth=tau if tau is not None else 'none',
                       rate_ratio=tau/budget if tau is not None else 'none')
if __name__=='__main__':
    assert __debug__
    rows=list(results())
    if '--write' in sys.argv:
        with (root/'single_mode.csv').open('w',newline='') as f:
            out=DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    for a,b in zip(rows,data('single_mode.csv'),strict=True):
        for k,v in a.items():
            assert (v==b[k] if isinstance(v,str) else isclose(v,float(b[k]),rel_tol=1.e-8,abs_tol=1.e-13)),(k,v,b[k])
    print('Verified',len(rows),'single-oscillator laws and rate tests')
