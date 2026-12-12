"""Rational Hermite bounds before the earlier n=3 wave crossing."""
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

HERE=Path(__file__).resolve().parent
COLS=('a','X1','X2','Y1','Y2','Z')
EPS=Q('2e-27')
LOW,HIGH=143000000,144000000
WINDOW=3200


def check(ok,label):
    if not ok:
        raise ArithmeticError(label)


def collect(archive,pulse,steps):
    import numpy as np
    model=run_path(str(archive/'study/drain.py'))
    wave=model['Damped'](320,60)
    wall=model['W']
    data=wall['launch'](steps,pulse,wave)['table']
    densities=np.sum(data[:,10:14]**2,axis=1)/(2*data[:,2]**4)
    k=int(np.flatnonzero(densities>=1.e-27)[0])
    k2=int(np.flatnonzero(densities>=1.e-25)[0])
    check(k>50 and k2>k+1 and max(densities[:k])<1.e-27 and
          max(densities[:k2])<1.e-25 and np.all(np.diff(data[:,0])>0),
          'first sampled upcrossings')
    def knot(row):
        cols=[0,8,9,10,11,12]
        return dict(t=float(row[0]),state=row[2:][cols].tolist(),
                    derivative=wall['rhs'](row[2:],row[1],wave)[cols].tolist())
    start=k-1
    while (data[k-1,0]-data[start,0])*LOW<=WINDOW:
        start-=1
    return dict(pulse=pulse,steps=steps,nu=wave.nu,cross_index=k,later_index=k2,
                first_index=start,knots=[knot(row) for row in data[start:k2+1]])



def bezier(left,right):
    """Bernstein coefficients in r=(t-t_l)/(t_r-t_l)."""
    a,b=Q(left['t']),Q(right['t'])
    dt=b-a
    check(dt>0,'knot order')
    controls=[]
    for x,y,dx,dy in zip(left['state'],right['state'],left['derivative'],
                         right['derivative'],strict=True):
        x,y,dx,dy=map(Q,(x,y,dx,dy))
        controls.append((x,x+dt*dx/3,y-dt*dy/3,y))
    check(len(controls)==6,'column count')
    return a,b,controls


def value(c,r):
    u=1-r
    return u**3*c[0]+3*u*u*r*c[1]+3*u*r*r*c[2]+r**3*c[3]


def slope(c,r):
    u=1-r
    return 3*(u*u*(c[1]-c[0])+2*u*r*(c[2]-c[1])+r*r*(c[3]-c[2]))


def hull(curve,t0,t1):
    """Coordinate and t-derivative bounds on a closed subinterval."""
    a,b,controls=curve
    check(a<=t0<t1<=b,'restricted interval')
    r0,r1=(t0-a)/(b-a),(t1-a)/(b-a)
    boxes=[]
    for c in controls:
        u,v=value(c,r0),value(c,r1)
        p=(u,u+(r1-r0)*slope(c,r0)/3,v-(r1-r0)*slope(c,r1)/3,v)
        deriv=[3*(y-x)/(t1-t0) for x,y in zip(p,p[1:])]
        boxes.append((min(p),max(p),min(deriv),max(deriv)))
    return boxes


def root(curve,epsilon):
    a,b,c=curve
    # On this last interval all four wave components increase, a decreases.
    ranges=hull(curve,a,b)
    check(ranges[0][0]>0 and ranges[0][3]<0 and
          all(row[0]>0 and row[2]>0 for row in ranges[1:5]),'strict crossing')
    def diff(r):
        return sum(value(x,r)**2 for x in c[1:5])-epsilon*value(c[0],r)**4
    left,right=Q(0),Q(1)
    check(diff(left)<0<diff(right),'root bracket')
    for _ in range(60):
        mid=(left+right)/2
        if diff(mid)>0:
            right=mid
        else:
            left=mid
    return a+(b-a)*left,a+(b-a)*right


def sqrt_out(x,upper=False):
    scale=10**20
    n=isqrt(x.numerator*scale**2//x.denominator)
    return Q(n+int(upper),scale)


L=Q('50e-6')/Q('1.973269804e-16')
HBAR=Q('6.582119569e-25')
LAM0,LAM1=Q('143106010.82'),Q('143106010.83')
MU0,MU1=Q('.90478743'),Q('.90478744')


def scales():
    lam4=Q('.303')**2*6*EPS*Q('2.435e18')**2*L**2
    check(LOW<LAM0 and LAM0**4<lam4<LAM1**4 and LAM1<HIGH,'lambda')
    check(MU0*LAM1<Q('.000511')*L<MU1*LAM0,'mu')


def certify(curves,later):
    tlo,thi=root(curves[-1],EPS)
    ulo,uhi=root(later,EPS*100)
    gap_lo,gap_hi=ulo-thi,uhi-tlo
    check(gap_lo>0,'crossing order')
    gap_s=(gap_lo*LAM0,gap_hi*LAM1)
    seconds=(gap_lo*L*HBAR,gap_hi*L*HBAR)
    bracket=hull(curves[-1],tlo,thi)
    a0,a1=bracket[0][:2]
    y0=[b[0] for b in bracket[3:5]]
    y1=[b[1] for b in bracket[3:5]]
    check(min(a0,*y0)>0,'positive normalization')
    nlo=sum(z*z for z in y0)
    nhi=sum(z*z for z in y1)
    tstart=tlo-WINDOW/LAM0
    check(curves[0][0]<tstart,'coverage')
    segs=[]
    for left,right,c in curves:
        l=max(left,tstart)
        r=min(right,thi)
        if r<=l:
            continue
        bounds=hull((left,right,c),l,r)
        check(all(z[0]>0 for z in bounds),'positive interpolated components')
        al,ah=bounds[0][0]/a1,bounds[0][1]/a0
        y=bounds[3:5]
        pl=sum(m*z[0] for m,z in zip(y0,y))
        ph=sum(m*z[1] for m,z in zip(y1,y))
        vl=sqrt_out(pl**2/(nhi*EPS*a1**4))
        vh=sqrt_out(ph**2/(nlo*EPS*a0**4),True)
        dp=sum(m*max(abs(z[2]),abs(z[3])) for m,z in zip(y1,y))
        dv=ah*dp/(LAM0*pl)
        da=ah*max(map(abs,bounds[0][2:]))/(LAM0*vl*a0)
        cap=(sum(z[1]**2 for z in bounds[1:5])/2+bounds[5][1])/(EPS*a0**4)
        segs.append([al,ah,vl,vh,dv,da,cap])
    rows=list(zip(*segs))
    envelope=[(min if i in [0,2] else max)(vals) for i,vals in enumerate(rows)]
    al,ah,vl,vh,dv,da,cap=envelope
    check(Q('.999999')<=al<=ah<=Q('1.000001') and Q('.85')<=vl<=vh<=Q('1.01')
          and dv<=Q('.00006') and da<=Q('2e-9') and cap<=Q('9'),'envelope')
    check(Q('.999999696')<al<=ah<Q('1.000000304') and Q('.8995')<vl<=vh<1
          and dv<Q('3.344e-5') and da<Q('1.055e-10') and cap<Q('7.609'),'tight margins')
    check(Q('8.429e-17')<seconds[0]<=seconds[1]<Q('8.450e-17'),'elapsed seconds')
    names=('alpha_lo','alpha_hi','v_lo','v_hi','dv_db_abs','dalpha_db_abs','pool_upper')
    return dict(pieces=len(segs),t_early=float(tlo),t_late=float(ulo),
                gap_t=float(gap_lo),gap_s=[float(v) for v in gap_s],
                gap_seconds=float(seconds[0]),**dict(zip(names,map(float,envelope))))


def recreate(archive):
    return {f'{p}-{n}':collect(archive,p,n) for n in (8192,16384) for p in (0,1)}


def prove(inputs):
    scales()
    check(inputs.keys()=={'0-8192','0-16384','1-8192','1-16384'},'all four inputs')
    result={}
    for key,case in inputs.items():
        check(key==str(case['pulse'])+'-'+str(case['steps']) and case['nu']==320000,
              'launch labels')
        knots=case['knots']
        k=case['cross_index']-case['first_index']
        curves=[bezier(a,b) for a,b in zip(knots,knots[1:])]
        check(0<k<len(curves)==case['later_index']-case['first_index'],'knot count')
        for _,_,controls in curves:
            for i,row in enumerate(controls):
                check(min(row)>0 and all((a>b if i==0 else a<b)
                      for a,b in zip(row,row[1:])),'strict monotonicity across both roots')
        result[key]=certify(curves[:k],curves[-1])
        tlo,thi=root(curves[k-1],EPS)
        ulo,uhi=root(curves[-1],EPS*100)
        lo,hi=(Q('72328.61'),Q('72328.62')) if case['pulse']==0 else (
            Q('72496.08'),Q('72496.09'))
        check(lo<(ulo-thi)*LAM0<=(uhi-tlo)*LAM1<hi,'narrow gap interval')
    return result


def compare(a,b):
    if isinstance(a,dict):
        check(a.keys()==b.keys(),'keys')
        for key in a:
            compare(a[key],b[key])
    elif isinstance(a,list):
        check(len(a)==len(b),'lengths')
        for x,y in zip(a,b):
            compare(x,y)
    elif isinstance(a,float):
        check(abs(a-b)<=5e-7*abs(b),'raw knot or display number')
    else:
        check(a==b,'input labels')


if __name__=='__main__':
    if len(sys.argv)>2:
        raise SystemExit('usage: early.py [prepared-cloud-5-root]')
    record=json.loads((HERE/'early.json').read_text())
    check(tuple(record['columns'])==COLS,'columns')
    bounds=prove(record['inputs'])
    compare(bounds,record['bounds'])
    if len(sys.argv)==2:
        inputs=recreate(Path(sys.argv[1]).resolve())
        compare(inputs,record['inputs'])
        bounds=prove(inputs)
        print('Recreated and checked all four launch histories.')
    print(json.dumps(bounds,indent=2,allow_nan=False))
