"""Integer and rational bounds for an autonomous, single quantized pump.

Stored decimal mode coordinates are treated as exact inputs. No eigensolver
or floating-point estimate enters the comparison.
"""
from pathlib import Path
import csv, sys
from fractions import Fraction as F
from math import isqrt
from decimal import Decimal, localcontext

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Enable assertions')
S = 10**20
PARAM = {128: ('8.54','177.8','3.18'), 256: ('8','200','3.3'),
         512: ('7.41','222.55','3.46')}


def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


def costs(modes):
    # U(Y) = C + D Y² - sum n² sqrt(n²+100Y²)/2, rounded down
    C,D=-S//2,S//2
    variance=[0,0,0]
    for n,m in enumerate(modes,1):
        assert int(m['n'])==n
        r,j=F(m['re']),F(m['im'])
        norm=1-r*r-j*j
        assert norm>0
        q=((1+r)**2+j*j)/(2*n*norm)
        p=n*((1-r)**2+j*j)/(2*norm)
        C+=S*n*n*(p+n*n*q)//2
        D+=S*50*n*n*q//1
        for k,h in enumerate((n*n,n*n+40,None)):
            z=(40*q)**2 if h is None else (p+h*q)**2-h
            variance[k]+=S*n*n*z//2+1
    B=isqrt((max(variance)+S-1)//S)+1
    return F(C,S),F(D,S),B


def lower(data):
    M=len(data[0])
    assert all(len(v)==M for v in data)
    a,b,c=map(F,PARAM[M])
    D0=b-c*a
    assert 0<D0<230 and 0<c<4
    constants=[costs(v) for v in data]
    # Uniform upper bound on the second derivative on the inner interval.
    stop=F(2,5)
    N=1000
    f=lambda s:(a+b*s)/(1+c*s)
    bound=1250*sum(F(1,n) for n in range(1,M+1))
    bound+=stop*(6*c*c*D0+2*c*D0*f(stop))
    err=bound/(8*N*N)
    low=[[] for _ in constants]
    for i in range(int(stop*N)+1):
        s=F(i,N)
        w=f(s)
        v=D0/(1+c*s)**2
        roots=[isqrt(S*S*(n*n*N+100*i)//N) for n in range(1,M+1)]
        vac=F(sum(n*n*(r+1) for n,r in enumerate(roots,1)),2*S)
        for points,(C,D,B) in zip(low,constants):
            U=C+D*s-vac
            points.append(U+(w+2*s*v-s*w*w)/2)
            if s==stop:
                # Continue with constant log slope in |Y|. Cut the field
                # term by stop/s beyond stop. A tangent covers that tail.
                slope=sum((25*n*n*S*S)//r+1 for n,r in enumerate(roots,1))
                assert s*(D-F(slope,S)-F(1,2))>=U+(1-s)/2
                points.append(U-s*w*w/2)
    return [(min(v)-err,k[2]) for v,k in zip(low,constants)]


def gaussian(t):
    # Decimal.exp is correctly rounded. Work far below its precision.
    with localcontext() as ctx:
        ctx.prec=60
        v=(-Decimal(t.numerator)/Decimal(t.denominator)).exp()
        k=int(S*v)
    return F(k-1,S),F(k+2,S)


def upper():
    # Trial pump variance T and conditional field width sqrt(n²+100(d+L Y²)).
    T,L,d=F('0.0327'),F('.464'),F('.0193')
    N=1000
    last=1200
    total={M:F(0) for M in PARAM}
    norm=F(0)
    for i in range(last+1):
        y=F(i,N)
        t=y*y
        r=d+L*t
        l,h=gaussian(t/(2*T))
        if i:
            norm+=l/N
        if i<last:
            t1=F((i+1)**2,N*N)
            square=max(((1-L)*z-d)**2 for z in (t,t1))
            weight1=h*square/N
            weight2=h*t1/N
        else:
            # Gaussian tail integrals of 1, Y², Y⁴, respectively.
            I0=T*h/y
            I2=T*y*h+T*I0
            I4=T*y**3*h+3*T*I2
            weight1=(1-L)**2*I4+d*d*I0
            weight2=I2
        k1=S*S*100*t
        k2=S*S*100*r
        assert k1.denominator==k2.denominator==1
        m1,m2=int(k1),int(k2)
        A=B=0
        for n in range(1,max(PARAM)+1):
            freq=isqrt(n*n*S*S+m1)
            trial=isqrt(n*n*S*S+m2)
            A+=2500*n*n*S**4//(trial*(freq+trial)**2)+1
            B+=625*n*n*S**5//trial**4+1
            if n in total:
                total[n]+=(A*weight1+B*L*L*weight2)/S
    assert norm>0
    return {M:1/(8*T)+(T-1)/2+q/norm for M,q in total.items()}


def main():
    inputs=read('modes.csv')
    runs=read('start.csv')
    trial=upper()
    out=[]
    for M in PARAM:
        rows=[r for r in runs if int(r['M'])==M and r['g']=='10']
        data=[[m for m in inputs if m['run']==r['run']] for r in rows]
        assert len(rows)==(4 if M==256 else 2) and all(len(d)==M for d in data)
        for row,(x,B) in zip(rows,lower(data)):
            y=trial[M]
            budget=F(row['H'])
            # Outward decimal rounding to milli-units for the public table.
            lo=x*1000//1
            hi=-((-y)*1000//1)
            assert F(lo-hi,1000)>budget
            delta=F(lo-hi,1000)-budget
            floor_ppb=10**9*(delta/(2*B+F(lo,1000)+F(1,2)))**2//1
            assert floor_ppb>0
            out.append(dict(B=B,infidelity_ppb=floor_ppb,run=row['run'],lower_milli=lo,upper_milli=hi,
                            gap_milli=lo-hi,H=row['H']))
            print(row['run'],lo,hi,lo-hi,'milli-units')
    if '--write' in sys.argv:
        with (ROOT/'budget.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,out[0],lineterminator='\n')
            writer.writeheader()
            writer.writerows(out)
    else:
        assert [{k:str(v) for k,v in q.items()} for q in out]==read('budget.csv')


if __name__=='__main__':
    main()
