"""Check the finite-time bound, integrate its velocity equation, and test an elastic gas."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import asinh, acosh, atanh, cosh, sinh, sqrt
from pathlib import Path
import sys

root=Path(__file__).resolve().parent


def analytic():
    # Rational estimates for |chi|, the upward geometric term and the force integral.
    z, c = F(17,10), F(27,100)
    assert 1+2*c+(2*c)**2/2+(2*c)**3/6>z
    assert 3*((z-1/z)/2+F(113,100)*(z+1/z-2))/4<1
    assert 2*c/11<F(1,20)
    assert 11*F(35,100)-2*c==F(331,100)


def rowdata(row):
    R,tau,k,rho,p=[F(row[q]) for q in ('R','tau','k','rho','pressure')]
    sig=F(9,8)+rho
    a=sig-3*(rho+p)
    V=N=A=j=D=0
    for i,L in enumerate([63,63,35,35]):
        x,v,n,dv,dn=[F(row[q+str(i)]) for q in ('phi','v','n','dv','dn')]
        V+=v*v
        N+=n*n
        A+=L*x*x/R**2
        j-=v*n
        D+=v*dn-n*dv-2*L*x*n/R**2
    s=(V-N-A)/2
    E,P=(V+N+A)/2,(V+N-A)/2
    sn=D-a*(V-N)+3*k*j+3*sig*N+sig*A
    slopes=[sn]+[F(row[q]) for q in ('radial6','radial4','shifted4')]
    rates=[-a-val/(2*s) for val in slopes]
    ratio=(E+P+2*abs(j))/(2*s)
    assert 4<=R<=F(19,4) and 0<s<P<E and (E-s)*(P-s)>j*j
    assert 0<k<F(1,2) and 0<sig<F(113,100)
    assert ratio<F(17,10) and max(rates)<-12
    # Tighter necessary and sufficient local interval for a null gas.
    E,P,s,j=map(float,(E,P,s,j))
    center=atanh(2*j/(E+P))/2
    half=acosh((E*P+s*s-j*j)/(s*sqrt((E+P)**2-4*j*j)))/2
    lo,hi=center-half,center+half
    assert -.27<lo<0<hi<.27
    for chi in (lo,hi):
        b=s*cosh(2*chi)
        assert P>b and abs((E-b)*(P-b)-(j-s*sinh(2*chi))**2)<1e-13*E*E
    elastic=asinh(j/s)/2
    assert lo<elastic<hi
    return (tau,float(R),float(k),float(sig),tuple(map(float,rates)),
            lo,hi,elastic,float(ratio))


def derivative(y,terms):
    k,sig,rate=terms
    return rate+3*sinh(y)*(k*cosh(y)+sig*sinh(y))


def rk(a,b,y,mode,steps):
    dt=float(b[0]-a[0])/steps
    def terms(f):
        return [l+(r-l)*f for l,r in zip([a[2],a[3],a[4][mode]],
                                          [b[2],b[3],b[4][mode]])]
    for i in range(steps):
        mid=terms((i+.5)/steps)
        m1=derivative(y,terms(i/steps))
        m2=derivative(y+dt*m1/2,mid)
        m3=derivative(y+dt*m2/2,mid)
        m4=derivative(y+dt*m3,terms((i+1)/steps))
        y+=dt*(m1+2*m2+2*m3+m4)/6
    return y


def path(rows,mode=0,steps=1):
    y=rows[0][6]
    out=[y]
    for a,b in zip(rows,rows[1:]):
        y=rk(a,b,y,mode,steps)
        out.append(y)
        if y<b[5]:
            break
    return out


def summarize(run,rows):
    start,stop=rows[0][0],rows[-1][0]
    assert stop-start>F(35,100)
    assert all(a[0]<b[0] and a[1]<b[1] for a,b in zip(rows,rows[1:]))
    y=path(rows)
    yy=path(rows,0,4)
    diff=max(abs(a-b) for a,b in zip(y,yy,strict=True))
    assert diff<1.e-7
    exits=[len(path(rows,i))-1 for i in range(4)]
    assert all(0<i<len(rows)-1 and rows[i][0]-start<F(1,20) for i in exits)
    i=exits[0]
    return dict(run=run,count=len(rows),duration=float(stop-start),
                max_null_ratio=max(r[8] for r in rows),max_F=max(max(r[4]) for r in rows),
                first_below_R=rows[i][1],first_below_time=float(rows[i][0]-start),
                latest_R=max(rows[m][1] for m in exits),rk_change=diff)


def groups(path):
    runs=defaultdict(list)
    with path.open() as f:
        for row in csv.DictReader(f):
            runs[row['run']].append(rowdata(row))
    return runs


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--write']):
        raise SystemExit('Use python3 -IB transport.py [--write]')
    analytic()
    runs=groups(root/'jets.csv')
    assert len(runs)==6 and sum(map(len,runs.values()))==5732
    data=[summarize(*item) for item in runs.items()]
    for r in data:
        print(r['run'],r['count'],'max F %.8f, first below R %.7f, elapsed %.7f'%
              (r['max_F'],r['first_below_R'],r['first_below_time']))
    file=root/'transport.csv'
    if '--write' in sys.argv:
        with file.open('w',newline='') as f:
            w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(data)
    with file.open() as f:
        for row,saved in zip(data,csv.DictReader(f),strict=True):
            assert row['run']==saved['run']
            for key in row.keys()-{'run'}:
                assert abs(row[key]-float(saved[key]))<1.e-12
