"""Certify paired readings for the generated finite Fourier curves. Standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path
import sys

if not __debug__ or len(sys.argv)>2:
    raise SystemExit("python3 -IB two_readings.py [STUDY]")
study=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parent
sys.path.insert(0,str(study))
import odd,work

C=odd.curves(study/'odd_gram.csv')
L=work.curves(study/'work_modes.csv')
energy={r['run']:float(r['free']) for r in odd.read(study/'states.csv')}
labels='C15 L15 C20 L20'.split()
vacuum=[odd.vacuum(.15),0.,odd.vacuum(.2),0.]
limit=Q(3,20)
radius=Q(1,10**9)
degree=40

# Delay pairs (control, offset) in coordinate order 01 02 03 12 13 23.
# Raw fixed grids omit 13. The final line checks raw 13 across two grids.
centers="""
raw mesh 0.04895315710 0.04432867172 0.04020311943 0.03545690212 0.02790305341 0.02275701312 0.05406392956 0.04907041142 0.02154992613 0.01685218445
raw middle 0.05283919040 0.04639196343 0.04936621626 0.04285313706 0.03200127813 0.02478781374 0.05405685514 0.04747025677 0.02597407056 0.01945612332
raw pilot 0.04895321488 0.04432876401 0.04020314834 0.03545696590 0.02790310475 0.02275710229 0.05406401129 0.04907052793 0.02154998326 0.01685227646
raw shift 0.05586674227 0.04177264483 0.03916164512 0.02473536797 0.03193972965 0.01705218761 0.06137447734 0.04591361176 0.02939657146 0.01512481185
raw time 0.04895886371 0.04433520612 0.04021455017 0.03546923544 0.02791017442 0.02276494783 0.05406585285 0.04907351048 0.02155556031 0.01685866324
raw wide 0.05662572447 0.04994379800 0.05720169119 0.05053208904 0.03642587516 0.02888076182 0.05644033575 0.04978038480 0.02984012088 0.02309255006
equal8 mesh 0.08180341619 0.07941159251 0.06694288984 0.06444290780 0.05930981216 0.05665618389 0.09430487724 0.09133965037 0.01867005362 0.01690036981 0.05402279186 0.05157355495
equal8 middle 0.10148223255 0.09994913429 0.09600849843 0.09442742383 0.08029768993 0.07842718152 0.10396342893 0.10231288573 0.03133451018 0.03064531034 0.07422876659 0.07264918059
equal8 pilot 0.08180338892 0.07941157972 0.06694281046 0.06444284323 0.05930976364 0.05665615146 0.09430487159 0.09133965920 0.01866995213 0.01690028316 0.05402276682 0.05157354465
equal8 shift 0.09657523016 0.09199182455 0.09553690804 0.09092999149 0.07781992239 0.07246244883 0.09718112050 0.09255103899 0.02457977898 0.02155711559 0.06979995805 0.06510775071
equal8 time 0.08180888496 0.07941774911 0.06695260902 0.06445334547 0.05931624231 0.05666329292 0.09430432018 0.09134017134 0.01867654333 0.01690744183 0.05402810887 0.05157957253
equal8 wide 0.11052057728 0.10940922845 0.10795989373 0.10682688178 0.08913457427 0.08768329857 0.11141005259 0.11025416109 0.03844075044 0.03824686837 0.08339835829 0.08224672170
raw pilot/wide 0.01318946120 0.00989208293
"""


@lru_cache(None)
def expansion(key,i,mixed):
    """Exact Taylor coefficients and bounds on value error, slope error and curvature."""
    z=(C if i%2==0 else L)[key,(.15,.2)[i//2]]
    fraction=8/energy[key] if mixed else 1.
    assert 0<fraction<=1
    w={k:fraction*v for k,v in z.items()}
    w[0]=w.get(0,0)+(1-fraction)*vacuum[i]
    terms=[(k,Q(a.real),Q(a.imag)) for k,a in w.items()]
    def bound(p):
        return sum((abs(x)+abs(y))*abs(k)**p for k,x,y in terms)
    t=[sum((x,-y,-x,y)[p%4]*k**p for k,x,y in terms)/factorial(p)
       for p in range(degree+1)]
    return (t,bound(degree+1)*limit**(degree+1)/factorial(degree+1),
            bound(degree+1)*limit**degree/factorial(degree),bound(2))


def evaluate(key,i,d,mixed):
    t,err,slope_err,curvature=expansion(key,i,mixed)
    v=s=0
    for c in reversed(t):
        s,v=d*s+v,d*v+c
    # Uniform error in the linear approximation on [d-radius,d+radius].
    remainder=err+radius*slope_err+radius**2*curvature/2
    return v,s,remainder


def prove(kind,grid,pair,x,y):
    g,h=grid.split('/')[0],grid.split('/')[-1]
    assert all(radius<d<limit-radius for d in (x,y))
    def row(i):
        u,a,r=evaluate(g+'_control',i,x,kind=='equal8')
        v,b,s=evaluate(h+'_offset',i,y,kind=='equal8')
        return a,-b,abs(u-v)+r+s,u
    i,j=map(int,pair)
    a,b,r,u=row(i)
    c,d,s,v=row(j)
    # For F = control - offset, check that delta - J^-1 F(center+delta)
    # maps the closed box into its interior. Brouwer then gives a zero.
    assert max(abs(d)*r+abs(b)*s,abs(c)*r+abs(a)*s)<radius*abs(a*d-b*c)
    print(kind,grid,labels[i],labels[j],f'{float(x):.11f} {float(y):.11f} {float(u):.6f} {float(v):.6f}')


seen=set()
for line in centers.strip().splitlines():
    kind,grid,*numbers=line.split()
    assert kind in ('raw','equal8')
    pairs=['01','02','03','12','13','23']
    if kind=='raw':
        pairs=['13'] if '/' in grid else [p for p in pairs if p!='13']
    assert len(numbers)==2*len(pairs)
    for p,x,y in zip(pairs,numbers[::2],numbers[1::2],strict=True):
        prove(kind,grid,p,Q(x),Q(y))
        seen.add((kind,grid,p))
assert len(seen)==67
print('67 certified intersections of finite curves, delay radius',radius)
