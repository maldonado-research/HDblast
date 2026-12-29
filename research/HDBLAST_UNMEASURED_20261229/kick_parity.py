"""Three-sphere contractions of the integrated cubic through fourth order."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial,prod


def four_vertex(ns):
    """Tetrahedral spin network on SU(2), squared Wigner 6j via Racah."""
    a,b,c,d,e,f=(n-1 for n in ns)
    triangles=((a,b,c),(a,e,f),(d,b,f),(d,e,c))
    h=[sum(t)//2 for t in triangles]
    if any(sum(t)!=2*x or max(t)>x for t,x in zip(triangles,h)):
        return F(0)
    u=[(a+b+d+e)//2,(a+c+d+f)//2,(b+c+e+f)//2]
    coeff=prod(F(prod(factorial(x-j) for j in t),factorial(x+1))
               for t,x in zip(triangles,h))
    total=sum(F((-1)**z*factorial(z+1),
                prod(factorial(z-x) for x in h)*prod(factorial(y-z) for y in u))
              for z in range(max(h),min(u)+1))
    return coeff*total**2


def cube(M,order,adjusted):
    # Represent E_* by a formal monomial in R_2,R_3. R_1 is fixed by order.
    active=range(2,M+1)
    def variables(ns):
        return ((ns.count(2),ns.count(3)),
                F(1,prod(n if n<4 else 2 for n in ns)))
    def add_square(poly,scale):
        for (i,j),a in poly.items():
            for (k,l),b in poly.items():
                raw[2,i+k,j+l]+=a*b*scale
    raw=Counter()
    pair=Counter()
    for k in active:
        part=Counter()
        for i,j in product(active,repeat=2):
            if abs(i-j)<k<i+j and (i+j+k)%2:
                key,weight=variables((i,j,k))
                part[key]+=weight
                pair[key]+=weight
        if order==4:
            add_square(part,F(1944,k*k))
    if order==2:
        for (i,j),v in pair.items():
            raw[1,i,j]=6*v
    elif order==4:
        add_square(pair,108)
        for ns in product(active,repeat=6):
            tetra=four_vertex(ns)
            if tetra:
                (i,j),v=variables(ns)
                raw[2,i,j]+=1296*v*tetra
    else:
        raise ValueError(order)
    return adjusted({k:v*4**order*(3 if order==4 else 1) for k,v in raw.items()})
