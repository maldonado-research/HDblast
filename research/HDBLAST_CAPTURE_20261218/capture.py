"""Rational enclosures for a moving source and one shared excitation. No dependencies."""
import csv
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import times
import watson

S=10**38
A=Q(12,25)
D=Q(1,8)
H=Q(1,800)
E0=Q(9,4)
M=180
N=16
OUT=10**16


class I:
    """Fixed-point interval. Each integer endpoint represents a multiple of 1/S."""
    __slots__=('l','r')
    def __init__(self,left,right):
        assert left<=right
        self.l,self.r=left,right

    def __add__(self,b):
        b=box(b)
        return I(self.l+b.l,self.r+b.r)
    __radd__=__add__

    def __neg__(self):
        return I(-self.r,-self.l)
    def __sub__(self,b):
        return self+(-box(b))
    def __rsub__(self,b):
        return box(b)+(-self)

    def __mul__(self,b):
        b=box(b)
        v=[x*y for x in (self.l,self.r) for y in (b.l,b.r)]
        return I(min(v)//S,-((-max(v))//S))
    __rmul__=__mul__

    def inv(self):
        assert self.l>0
        return I(S*S//self.r,-((-S*S)//self.l))
    def __truediv__(self,b):
        return self*box(b).inv()
    def __rtruediv__(self,b):
        return box(b)*self.inv()

    def root(self):
        assert self.l>0
        return I(isqrt(S*self.l),1+isqrt(S*self.r-1))

    def outer(self):
        def fmt(k):
            return f'{k//OUT}.{k%OUT:016d}'
        return [fmt((self.l*OUT)//S),fmt(-((-self.r*OUT)//S))]


def box(x):
    if isinstance(x,I):
        return x
    assert isinstance(x,(int,Q))
    return I((S*x)//1,-((-S*x)//1))


def hull(lo,hi):
    return I(box(lo).l,box(hi).r)


def negative(y):
    # W(-y) and minus its derivative with respect to x=y/a.
    x=y/A
    v=1/(1+x)
    r=v*v
    u=v
    w=b=box(0)
    m0,m1=1,6
    for n in range(321):
        if n==0:
            m=m0
        elif n==1:
            m=m1
        else:
            a=2*(2*n-1)*(10*n*n-10*n+3)
            c=36*(n-1)*(2*n-1)*(2*n-3)
            m,rem=divmod(a*m1-c*m0,n**3)
            assert rem==0
            m0,m1=m1,m
        term=u*Q(m,36**n)
        w+=term
        b+=term*v*(2*n+1)
        u*=r
    tail=u/(1-r)
    w+=I(0,tail.r)
    b+=I(0,(v*tail*(643+2*r/(1-r))).r)
    plus=D+y-D*((2+x)*w-1)
    minus=y+D*x*w
    assert minus.l>0
    return plus,minus,w,b


def discrete(split):
    # Returns internal energy, odd spectral mass, donor norm squared.
    if split==0:
        z=1/(1+D*hull(watson.LOWER,watson.UPPER)/A)
        return box(0),z,z
    assert split==H
    left,right=Q('0.0472434298547586'),Q('0.0472434298547590')
    for val,sign in [(left,1),(right,-1)]:
        p,m,_,_=negative(box(val))
        assert ((p*m-split*split)*sign).r<0
    y=hull(left,right)
    _,m,w,b=negative(y)
    x=y/A
    ratio=split/m
    sq=ratio*ratio
    z=1/(1+D/A*((2+x)*b-w+sq*(w-x*b))/(1+sq))
    return -y,z*sq/(1+sq),z


def coefficients(split):
    # Central moments of the odd spectral measure, using scaled integer walks.
    moment=times.moments(int(split*times.L))[1]
    assert len(moment)>M and moment[0]==1 and moment[1]==-852
    a,b=[],[]
    for n in range(M+1):
        c=Q(comb(2*n,n)*moment[n],(4*times.L)**n)
        a.append(c)
        b.append(c/(1-2*n))
    return a,b


def evaluate(energy,pair,pole):
    e=box(energy)
    t=energy-1-A
    assert t>=Q('.76')
    r=Q('.55')/t
    tail=box(r**(M+1)/(1-r)).r
    def series(coeff):
        # Sum exactly before enclosure to avoid amplifying interval widths.
        y=Q()
        for c in reversed(coeff):
            y=y/t+c
        return box(y)+I(-tail,tail)
    s=box(t).root()
    l,y=series(pair[0])/s,series(pair[1])*s
    k=e.root()
    u=l/k
    tr=1/((1+u)*(1+u))
    refl=u*u*tr
    factor=2*tr/k
    p=factor*l
    loss=factor*(e*l-y)
    energy_b,mass,z=pole
    bound=factor*mass/(e-1-energy_b).root()
    saved=bound*(1+energy_b)
    assert (tr+refl+p).l<=S<=(tr+refl+p).r
    return dict(L=l,Y=y,R=refl,T=tr,excited=p,bound=bound,free=p-bound,donor=bound*z,
                loss=loss,bound_energy=saved,free_energy=loss-saved)


def weights():
    # Exact weights for the uniform mean on [-1,1].
    nodes=[Q(2*j-N,N) for j in range(N+1)]
    w=[]
    for x in nodes:
        co=[Q(1)]
        for y in nodes:
            if x==y:
                continue
            co=[(l-r*y)/(x-y) for l,r in zip([0]+co,co+[0])]
        w.append(sum(co[n]/(n+1) for n in range(0,N+1,2)))
    for n in range(N+1):
        assert sum(x**n*y for x,y in zip(nodes,w))==(Q(1,n+1) if n%2==0 else 0)
    return nodes,w


def calculate():
    watson.verify_algebra()
    lo,hi=watson.enclosure()
    assert watson.LOWER<lo<hi<watson.UPPER
    p,m,_,_=negative(box(Q('.07')))
    assert p.l>0 and (p*m-H*H).l>0
    nodes,w=weights()
    remainder=32*Q(1,20)**(N+1)*Q(20,19)*(1+sum(map(abs,w)))
    print('Uniform quadrature error bound',float(remainder))
    assert remainder<Q(1,10**18)
    margin=box(remainder).r
    rows=[]
    for h in [Q(),H]:
        coeff=coefficients(h)
        pole=discrete(h)
        data=[evaluate(E0+x/100,coeff,pole) for x in nodes]
        center=data[N//2]
        average={k:sum((v[k]*c for v,c in zip(data,w)),I(-margin,margin)) for k in center}
        for beam,row in [('center',center),('packet',average)]:
            for key,value in row.items():
                assert 0<value.l and value.r-value.l<S//10**10
                rows.append([beam,'0.00125' if h else '0',key,*value.outer()])
                print(*rows[-1])
    return rows


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    path=Path(__file__).with_suffix('.csv')
    rows=[['beam','h','quantity','lower','upper'],*calculate()]
    if sys.argv[1:]==['--write']:
        with path.open('w',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows(rows)
    else:
        assert not sys.argv[1:]
        with path.open() as f:
            assert list(csv.reader(f))==rows


if __name__=='__main__':
    main()
