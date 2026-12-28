"""Rational bounds for linear designs on the saved decimal data."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from collections import defaultdict
base=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Enable assertions')

w=list(map(F,('-.44403989952814527','-1','-.5959099473610584')))
lam=F('.3088283222235914')
t=F('1.413476759675')
eps=F('0.0000000001')
I=range(3)


def rows(name):
    with (base/(name+'.csv')).open() as f:
        yield from csv.DictReader(f)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def positive(c):
    assert c==list(map(list,zip(*c)))
    (a,b,h),(_,d,e),(_,_,f)=c
    assert a>0 and a*d-b*b>0 and a*d*f+2*b*e*h-a*e*e-d*h*h-f*b*b>0


def upper_sqrt(v):
    D=10**30
    return F(isqrt(v.numerator*D**2//v.denominator)+1,D)


def cases(cells,expanded=False):
    def keep(r):
        return r['cells']==str(cells) and r['modes']=='512' and r['refine']=='1'
    values={r['quantity']:r for r in rows('pairs') if keep(r)}
    g=defaultdict(list)
    for r in rows('gradients'):
        if keep(r) and r['quantity'] in ('k_7','k_5','k','m'):
            a=g[r['source'],r['quantity']]
            assert int(r['n'])*2==len(a)+2
            a.extend([F(r['gx']),F(r['gy'])])
    def nominal(s):
        l,h=[F(values[n][s]) for n in ('k_5','k_7')]
        G=[[100*(x-h*y/l)/l for x,y in zip(g[s,'k_7'],g[s,'k_5'],strict=True)],
           [300*x for x in g[s,'k']],g[s,'m']]
        assert all(len(row)==1024 for row in G)
        means=[F(values['shape'][s]),300*F(values['k'][s]),F(values['m'][s])]
        return means,[[dot(x,y)/2 for y in G] for x in G]
    a,A=nominal('A')
    def pair(b,B):
        positive(B)
        d=[a[i]-b[i] for i in I]
        C=[[A[i][j]+B[i][j] for j in I] for i in I]
        positive(C)
        return d,C
    positive(A)
    yield pair(*nominal('B'))
    if expanded:
        extra='expanded' if cells==320 else 'fine'
        pairs=[('joint','retune'),(extra,'transfer' if cells==320 else 'fine')]
    else:
        pairs=[('joint','retune')]
    if expanded and cells==640:
        pairs.extend([('active','active'),('remaining','remaining')])
    # Retain exactly the same indices for the two resolutions.
    ordered=[(r,b) for a,b in pairs for r in rows(a) if r['cells']==str(cells)]
    if expanded:
        ordered[2:]=sorted(ordered[2:],key=lambda z:F(z[0]['threshold_factor']))
        assert len({r['threshold_factor'] for r,_ in ordered})==14
    for r,source in ordered:
        if r['cells']!=str(cells):
            continue
        v,=[u for u in rows(source) if u['cells']==r['cells']
            and u['threshold_factor']==r['threshold_factor']]
        m='pkm'
        B=[[F(r[m[min(i,j)]+m[max(i,j)]]) for j in I] for i in I]
        yield pair([F(v['shape']),300*F(v['k375']),F(v['m375'])],B)


def errors(data,ppm=100,cells=320):
    # Fractional RMS specified in ppm on each of the six k readouts, independent.
    # Use exact matter density, tension and radii. The R=3.75 rate enters twice.
    v={r['quantity']:F(r['A']) for r in rows('pairs')
       if (r['cells'],r['modes'],r['refine'])==(str(cells),'512','1')}
    for d,C in data:
        M=[r.copy() for r in C]
        for P,k in [(v['shape'],v['k']),(v['shape']-d[0],v['k']-d[1]/300)]:
            M[0][0]+=2*((100+P)*ppm/1000000)**2
            a=[F(0),300*k*ppm/1000000,2*F('3.75')**4*k*k*ppm/1000000]
            M=[[M[i][j]+a[i]*a[j] for j in I] for i in I]
        positive(M)
        yield d,M


def bounds(data,w=w,t=t,pvec=(F(0),lam,1-lam),eps=eps):
    assert len(data)==len(pvec) and sum(pvec)==1 and min(pvec)>=0 and t>eps>0
    rem=[F(0)]*3
    for (d,C),p in zip(data,pvec):
        v=[dot(row,w) for row in C]
        s2=dot(v,w)
        # A single explicit w works in all cases.
        assert dot(d,w)>0 and dot(d,w)**2>(t-eps)**2*s2
        # v / upper_sqrt(s2) belongs to the dual ellipsoid.
        u=upper_sqrt(s2)
        assert u*u>=s2
        for i in I:
            rem[i]+=p*(d[i]-t*v[i]/u)
    # For all x, |rem.x| < eps * sqrt(x.C.x) when x != 0.
    for d,C in data:
        positive([[eps**2*C[i][j]-rem[i]*rem[j] for j in I] for i in I])
    print(len(data),'case optimum strictly between',float(t-eps),'and',float(t+eps))


# For the extended design, each row lists ppm, two free weights, optimum,
# three active case indices and the first two multipliers. Index zero is B at
# the reference threshold. The two roots precede the 12 extra B settings.
solutions=[
    (0,'-.7493009377651855','-.23842194657441085','1.2277812069032976',
     (3,5,6),'.24928687083725964','.4112126908619174'),
    (100,'-.782576220339897','-.24835850233605009','1.1168184555108536',
     (2,3,5),'.5154996949260487','.24461538449165748'),
    (140,'-.9116915010854976','-.1429719929221146','1.0024357090865474',
     (3,7,8),'.15216711130667776','.44277722258084634'),
    (141,'-.9162112559396892','-.13871740892564063','.999518744781285',
     (3,7,8),'.15126129586149922','.4435040468777548'),
    (200,'-1.2549054039640626','.18968785810999209','.8362681785701773',
     (2,3,8),'.25093560930390846','.015820621052798346')]


fine_solutions=[
    (0, '-0.7400735860045549', '-0.2729770523884492', '1.219876286514193', (3, 5, 6), '2535973023676239/10000000000000000', '19632355400443627/50000000000000000'),
    (100, '-0.7737434957177525', '-0.27955951769365855', '1.1100669172450057', (3, 5, 6), '11247781712985791/50000000000000000', '689062814075721/2500000000000000'),
    (139, '-0.9000197210768656', '-0.1743845142095603', '1.0001141728513363', (2, 3, 8), '26065980724921/62500000000000', '14667378520597507/100000000000000000'),
    (140, '-0.9044582408587638', '-0.17025134435770348', '0.9972216802223134', (2, 3, 8), '2089932759746631/5000000000000000', '7292912300059623/50000000000000000'),
    (200, '-1.241991565546427', '0.15641138765415868', '0.8341995824145441', (2, 3, 8), '3052684476600159/10000000000000000', '12601370348612839/500000000000000000'),
]


def evaluate(w,data):
    return [float(dot(w,d))/float(dot(w,[dot(r,w) for r in C]))**.5 for d,C in data]



def certify(data,settings,cells):
    for ppm,w0,w2,optimum,indices,p0,p1 in settings:
        p=[F(0)]*len(data)
        p[indices[0]],p[indices[1]],p[indices[2]]=F(p0),F(p1),1-F(p0)-F(p1)
        fixed=[F(w0),-F(1),F(w2)]
        z=list(errors(data,ppm,cells))
        print(cells,'cells',ppm,'ppm')
        bounds(z,fixed,F(optimum),p)
        print('Ratios',evaluate(fixed,z))


if __name__=='__main__':
    data=list(cases(320,True))
    fine=list(cases(640,True))
    assert len(data)==len(fine)==15
    bounds(data[:3])
    print('Three-case weights across all settings',evaluate(w,data))
    print('Frozen three-case weights at 640 cells',evaluate(w,fine))
    certify(data,solutions,320)
    certify(fine,fine_solutions,640)
    for ppm,w0,w2,*unused in solutions:
        fixed=[F(w0),-F(1),F(w2)]
        print('Frozen extended weights at 640 cells',ppm,'ppm',
              min(evaluate(fixed,errors(fine,ppm,640))))
