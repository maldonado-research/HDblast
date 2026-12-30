"""Global distance tests on the recorded four-level Fourier responses.

Ricardo Maldonado, HDblast, 30 December 2026. Code licensed under MIT.
Run in this study directory with Python 3.12.
"""
from fractions import Fraction as F
from math import comb,factorial,ceil,floor
from itertools import combinations,product
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import odd,work

K=32
scale=10**12
domain=F(4,25)


def polynomial(z):
    # Regard Python's complex Fourier coefficients as exact binary rationals.
    # Real part of sum_k z[k] exp(i*k*domain*x), 0 <= x <= 1.
    a=[F(0)]*(K+1)
    tail=F(0)
    for k,v in z.items():
        r=F(v.real)
        s=F(v.imag)
        for j in range(K+1):
            a[j]+=r
            w=k*domain/(j+1)
            r,s=-s*w,r*w
        tail+=abs(r)+abs(s)
    p=[floor(scale*sum(a[j]*F(comb(i,j),comb(K,j)) for j in range(i+1)))
       for i in range(K+1)]
    return p,1+ceil(scale*tail)


def halve(p):
    # De Casteljau. Each averaging layer loses less than one fixed-point unit.
    left,right=[p[0]],[p[-1]]
    for _ in range(K):
        p=[(x+y)//2 for x,y in zip(p,p[1:])]
        left.append(p[0])
        right.append(p[-1])
    return left,right[::-1]


class Box:
    def __init__(self,polys,depth=0):
        self.polys=polys
        self.depth=depth
        self.bounds=[(min(p)-e,max(p)+e) for p,e in polys]
        self.kids=None

    def split(self):
        assert self.depth<32,'Unresolved delay rectangle'
        if self.kids is None:
            data=[(halve(p),e+K) for p,e in self.polys]
            self.kids=[Box([(v[i],e) for v,e in data],self.depth+1) for i in range(2)]
        return self.kids


def separate(x,y,keep,limit):
    a,b=x.bounds,y.bounds
    gap=max(max(a[k][0]-b[k][1],b[k][0]-a[k][1]) for k in keep)
    if gap>limit:
        return gap,1,max(x.depth,y.depth)
    if max(a[k][1]-a[k][0] for k in keep)<max(b[k][1]-b[k][0] for k in keep):
        x,y=y,x
    z,n,h=zip(*(separate(sub,y,keep,limit) for sub in x.split()))
    return min(z),sum(n),max(h)


def inputs(equal):
    C=odd.curves(root/'odd_gram.csv')
    L=work.curves(root/'work_modes.csv')
    vac=[odd.vacuum(.15),0.,odd.vacuum(.2),0.]
    rows={'vacuum':[Box([polynomial({0:v}) for v in vac])]}
    for r in odd.read(root/'states.csv'):
        run=r['run']
        tag,label=run.split('_')
        fraction=8/float(r['free']) if equal else 1.
        curves=[f[run,t] for t in odd.durations for f in (C,L)]
        def mix(z,d):
            w={k:fraction*v for k,v in z.items()}
            w[0]=w.get(0,0)+(1-fraction)*d
            return w
        rows.setdefault(label,[]).append(Box([polynomial(mix(z,v)) for z,v in zip(curves,vac)]))
    assert sorted(map(len,rows.values()))==[1,6,6,6]
    return rows


def main():
    for equal in (False,True):
        classes=inputs(equal)
        if not equal:
            count=0
            for left,right in combinations(classes,2):
                X,Y=classes[left],classes[right]
                comparisons=product(X,Y) if 'vacuum' in (left,right) else zip(X,Y,strict=True)
                for x,y in comparisons:
                    separate(x,y,(1,3),scale//10)
                    count+=1
            assert count==36
            print('Fixed grid, raw work pair separated above 0.1 on 36 rectangles')
        for keep,limit in [((0,1,2,3),84 if equal else 410),
                           ((0,1,3),75 if equal else 330)]:
            n=0
            for left,right in combinations(classes,2):
                gaps,leaves,depth=zip(*(separate(x,y,keep,limit*scale//100)
                    for x,y in product(classes[left],classes[right])))
                print('equal8' if equal else 'raw',keep,left,right,'lower (floor 5 decimals)',
                      min(gaps)//(scale//100000)/100000,'leaves',sum(leaves),'depth',max(depth))
                n+=len(gaps)
            assert n==126
            print(n,'rectangles separated above',limit/100)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
