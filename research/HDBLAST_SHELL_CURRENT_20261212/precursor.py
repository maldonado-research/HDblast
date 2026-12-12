"""Check the passive n=3 interpolation before the first reference wave crossing."""
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
PATCH=run_path(str(HERE/'patch.py'))
check=PATCH['require']
COLS=('a','X1','X2','Y1','Y2','Z')
EPS=Q('2e-25')
LOW,HIGH=452000000,453000000


def collect(archive,pulse,steps):
    model=run_path(str(archive/'study/drain.py'))
    wave=model['Damped'](320,60)
    wall=model['W']
    data=wall['launch'](steps,pulse,wave)['table']
    densities=np.sum(data[:,10:14]**2,axis=1)/(2*data[:,2]**4)
    k=int(np.flatnonzero(densities>=PATCH['RSTAR'])[0])
    check(k>8 and max(densities[:k])<PATCH['RSTAR'] and np.all(np.diff(data[:,0])>0),
          'first sampled upcrossing')
    # Include two additional knots for the 8192-step inputs and three for the fine.
    extra=2 if steps==8192 else 3
    knots=[]
    for row in data[k-1-extra:k+1]:
        cols=[0,8,9,10,11,12]
        knots.append(dict(t=float(row[0]),state=row[2:][cols].tolist(),
                          derivative=wall['rhs'](row[2:],row[1],wave)[cols].tolist()))
    return dict(pulse=pulse,steps=steps,nu=wave.nu,cross_index=k,knots=knots)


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


def root(curve):
    a,b,c=curve
    # On this last interval all four wave components increase, a decreases.
    ranges=hull(curve,a,b)
    check(ranges[0][0]>0 and ranges[0][3]<0 and
          all(row[0]>0 and row[2]>0 for row in ranges[1:5]),'strict crossing')
    def diff(r):
        return sum(value(x,r)**2 for x in c[1:5])-EPS*value(c[0],r)**4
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


def prove(case,ref):
    check(case['nu']==320000 and case['steps']==ref['steps'] and
          case['pulse']==ref['pulse'],'input identity')
    curves=[bezier(a,b) for a,b in zip(case['knots'],case['knots'][1:])]
    tlo,thi=root(curves[-1])
    crossing=hull(curves[-1],tlo,thi)
    check(tlo-Q('1e-17') < Q(ref['t']) < thi+Q('1e-17'),'archived crossing time')
    # Include the neighboring floating-point reference choices for normalization.
    for row,stored in zip(crossing,[ref['a'],*ref['X'],*ref['Y'],ref['Z']],strict=True):
        check(row[0]*(1-Q('1e-11')) <= Q(stored) <= row[1]*(1+Q('1e-11')),
              'archived crossing state')
    tlo=min(tlo,Q(ref['t']))
    thi=max(thi,Q(ref['t']))
    check(curves[-1][0]<tlo<thi<curves[-1][1],'crossing knot range')
    bracket=hull(curves[-1],tlo,thi)
    a0=min(bracket[0][0],Q(ref['a']))
    a1=max(bracket[0][1],Q(ref['a']))
    y0=[min(bracket[i+3][0],Q(v)) for i,v in enumerate(ref['Y'])]
    y1=[max(bracket[i+3][1],Q(v)) for i,v in enumerate(ref['Y'])]
    check(min(a0,*y0)>0,'positive normalization')
    nlo=sum(z*z for z in y0)
    nhi=sum(z*z for z in y1)
    tstart=tlo-Q(1024,LOW)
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
        dv=ah*dp/(LOW*pl)
        da=ah*max(map(abs,bounds[0][2:]))/(LOW*vl*a0)
        cap=(sum(z[1]**2 for z in bounds[1:5])/2+bounds[5][1])/(EPS*a0**4)
        segs.append([al,ah,vl,vh,dv,da,cap])
    rows=list(zip(*segs))
    envelope=[(min if i in [0,2] else max)(vals) for i,vals in enumerate(rows)]
    al,ah,vl,vh,dv,da,cap=envelope
    check(Q('.99999')<=al<=ah<=Q('1.00001') and Q('.98')<=vl<=vh<=Q('1.01')
          and dv<=Q('.00004') and da<=Q('1e-9') and cap<=Q('8.3'),'envelope')
    check(Q('.99999999')<al<=ah<Q('1.00000004') and Q('.99011')<vl<=vh<1
          and dv<Q('9.76e-6') and da<Q('3.05e-11') and cap<Q('8.155'),'tight margins')
    names=('alpha_lo','alpha_hi','v_lo','v_hi','dv_db_abs','dalpha_db_abs','pool_upper')
    return dict(pieces=len(segs),**dict(zip(names,map(float,envelope))))


def certify(inputs):
    L=Q('50e-6')/Q('1.973269804e-16')
    lam4=Q('.303')**2*6*EPS*Q('2.435e18')**2*L**2
    check(LOW**4<lam4<HIGH**4 and LOW<PATCH['RATE']<HIGH,'lambda')
    refs=json.loads((HERE/'patch.json').read_text())['inputs']
    check(inputs.keys()==refs.keys()=={'0-8192','1-8192','0-16384','1-16384'},'all crossings')
    return {k:prove(row,refs[k]) for k,row in inputs.items()}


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
        raise SystemExit('usage: precursor.py [prepared-cloud-5-root]')
    doc=json.loads((HERE/'precursor.json').read_text())
    check(tuple(doc['columns'])==COLS,'archived column labels')
    result=certify(doc['inputs'])
    compare(result,doc['bounds'])
    if len(sys.argv)==2:
        archive=Path(sys.argv[1]).resolve()
        fresh={f'{p}-{n}':collect(archive,p,n) for n in (8192,16384) for p in (0,1)}
        compare(fresh,doc['inputs'])
        result=certify(fresh)
        print('Recreated and certified four sets of knots.')
    print(json.dumps(result,indent=2,allow_nan=False))
