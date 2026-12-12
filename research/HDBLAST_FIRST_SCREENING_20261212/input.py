"""Extract passive reference crossings and bracket external incident data for Cloud 8."""
from fractions import Fraction as Q
from math import hypot, isfinite, sqrt
from pathlib import Path
from runpy import run_path
import json
import sys

HERE=Path(__file__).resolve().parent
EXPS=(37,35,33,31,29,28,27,25)
COLS=('a','H','phi','u','gap_mass','X1','X2','Y1','Y2','Z')
EPS=Q('2e-25')
L=50e-6/1.973269804e-16
E0=sqrt(6)*2.435e18/L*sqrt(float(EPS))
OMEGA=sqrt(.303*E0)
RATE=L*OMEGA
MU=.000511/OMEGA


def check(ok,label):
    if not ok:
        raise ArithmeticError(label)


def extract(archive,pulse,steps):
    import numpy as np
    model=run_path(str(archive/'study/drain.py'))
    wall,wave=model['W'],model['Damped'](320,60)
    data=wall['launch'](steps,pulse,wave)['table']
    density=np.sum(data[:,10:14]**2,axis=1)/(2*data[:,2]**4)
    check(np.all(np.diff(data[:,0])>0) and wave.nu==320000,'launch setup')
    hit={}
    for e in EXPS:
        test=10.**-e
        k=int(np.flatnonzero(density>=test)[0])
        check(k>1 and max(density[:k])<test,'first sampled upcrossing')
        hit[str(e)]=k
    # Recover all knots in this interval. Use an extra bracket at each end.
    lo=hit['37']-2
    hi=int(np.searchsorted(data[:,0],data[hit['25'],0]+.0005))+1
    check(hi<len(data),'incident input extent')
    ids=[0,1,2,3,4,8,9,10,11,12]
    knots=[]
    for row in data[lo:hi+1]:
        rhs=wall['rhs'](row[2:],row[1],wave)
        knots.append([*row[2:][ids].tolist(),*rhs[ids].tolist()])
    return dict(pulse=pulse,steps=steps,B=wave.B,nu=wave.nu,first_index=lo,
                upper_index=hit,incident=data[:hi+1,:2].tolist(),
                first_state=data[0,2:][ids].tolist(),knots=knots)


def piece(row,k):
    # Piece ending at absolute launch knot k, in the local parameter h in [0,1].
    a,b=row['incident'][k-1:k+1]
    j=k-row['first_index']
    l,r=row['knots'][j-1:j+1]
    t0,t1=Q(a[0]),Q(b[0])
    dt=t1-t0
    check(dt>0 and len(l)==20 and len(r)==20,'piece layout')
    series=[]
    for x,y,dx,dy in zip(l[:10],r[:10],l[10:],r[10:]):
        x,y=Q(x),Q(y)
        series.append((x,x+dt*Q(dx)/3,y-dt*Q(dy)/3,y))
    return (t0,t1,Q(a[1]),Q(b[1]),series)


def value(c,h):
    u=1-h
    return c[0]*u**3+3*c[1]*h*u*u+3*c[2]*h*h*u+c[3]*h**3


def normalized(t,j,z):
    a,H,phi,u,gap,X1,X2,Y1,Y2,Z=z
    X2sum=X1*X1+X2*X2
    Y2sum=Y1*Y1+Y2*Y2
    d2=EPS*a**4
    dY=sqrt(float(d2*Y2sum))
    v=phi/Q('.0012')
    wave=(X2sum+Y2sum)/(2*a**4)
    e=Q('.01272')*v*v*(3-2*v)+u*u/2+wave+Z/a**4
    m=a**4*(H*H+1/a**2-e*(2+e))
    check(abs(m-gap)<Q('1e-5') and m>0,'mass projection')
    return dict(t=float(t),a=float(a),H=float(H),phi=float(phi),u=float(u),
                mass=float(m),gap_mass=float(gap),mass_correction=float(m-gap),j=float(j),
                X=[float(X1),float(X2)],Y=[float(Y1),float(Y2)],Z=float(Z),
                p=[float(y)/sqrt(float(Y2sum)) for y in (Y1,Y2)],
                x=[float(X1*Y1+X2*Y2)/dY,float(X2*Y1-X1*Y2)/dY],
                y=[sqrt(float(Y2sum/d2)),0.],prior_pool=float(Z/d2),
                wave_density=float(wave))


def threshold(row,e):
    k=row['upper_index'][str(e)]
    t0,t1,j0,j1,c=piece(row,k)
    target=Q(1,10**e)
    def diff(h):
        return sum(value(v,h)**2 for v in c[5:9])-2*target*value(c[0],h)**4
    lo,hi=Q(0),Q(1)
    check(diff(lo)<0<diff(hi),'threshold sign')
    for _ in range(64):
        mid=(lo+hi)/2
        if diff(mid)>0:
            hi=mid
        else:
            lo=mid
    l,r=t0+(t1-t0)*lo,t0+(t1-t0)*hi
    check(r-l<Q('2e-25'),'time bracket')
    mid=(lo+hi)/2
    result=normalized((l+r)/2,j0+(j1-j0)*mid,[value(v,mid) for v in c])
    check(abs(result['wave_density']/float(target)-1)<1e-14,'reference density')
    return result,(l,r)


def crossing_states(row):
    incident=row['incident']
    check(incident[0][0]==0 and all(a[0]<b[0] for a,b in zip(incident,incident[1:])),
          'strict launch ordering')
    contact=normalized(Q(0),Q(incident[0][1]),list(map(Q,row['first_state'])))
    states={'contact':contact}
    times={}
    for e in EXPS:
        states[str(e)],times[str(e)]=threshold(row,e)
    return states,times


def assemble(inputs):
    return dict(rate=RATE,mu=MU,omega_GeV=OMEGA,E0_GeV2=E0,epsilon=float(EPS),
                columns=COLS,inputs=inputs)


def verify_spline(row):
    inc=row['incident']
    start=row['first_index']
    check(len(inc)-start==len(row['knots']) and start>0,'time alignment')
    check(inc[0]==[0.,0.] and row['nu']==320000 and 5.20e9<row['B']<5.202e9,
          'passive inputs')
    flux=Q()
    for (ta,ja),(tb,jb) in zip(inc,inc[1:]):
        dt=Q(tb)-Q(ta)
        a,b=Q(ja),Q(jb)
        check(dt>0 and abs(b)<Q('4.785') and abs(b-a)<108000*dt,'incident bounds')
        flux+=dt*(a*a+a*b+b*b)/3
    check(Q('.01306')<flux<Q('.01313'),'incident integral')
    bounds=[(Q(l),Q(h)) for l,h in [('4.6996','4.6999'),('-.014','-.013'),
             ('.00039','.00076'),('.09','.14'),('9.42','9.47')]]
    for k in range(start+1,len(inc)):
        _,_,_,_,series=piece(row,k)
        for (lo,hi),v in zip(bounds,series):
            check(lo<min(v) and max(v)<hi,'Hermite range')
        check(all(x>y for x,y in zip(series[0],series[0][1:])),'contracting')
        for v in series[5:]:
            check(v[0]>0 and all(x<y for x,y in zip(v,v[1:])),'wave or drain')
    return flux


def verify_start(row,bracket):
    # Outward bounds for x_parallel, y_parallel and Z/(a*^4 epsilon) at r=1e-33.
    ta,tb,_,_,c=piece(row,row['upper_index']['33'])
    lo,hi=[(t-ta)/(tb-ta) for t in bracket]
    a0,a1=value(c[0],hi),value(c[0],lo)
    L,H=([value(v,t) for v in c[5:]] for t in (lo,hi))
    n0,n1=[v[2]**2+v[3]**2 for v in (L,H)]
    p0,p1=[v[0]*v[2]+v[1]*v[3] for v in (L,H)]
    d0,d1=EPS*a0**4,EPS*a1**4
    check(Q('1.109e-8')**2<p0**2/(n1*d1) and p1**2/(n0*d0)<Q('1.111e-8')**2,
          'magnetic projection')
    check(Q('9.99999993e-5')**2<n0/d1 and n1/d0<Q('1e-4')**2,'electric projection')
    check(Q('5.976e-8')<L[-1]/d1 and H[-1]/d0<Q('5.981e-8'),'prior pool')


def compare(x,y,raw=False):
    if isinstance(x,dict):
        check(x.keys()==y.keys(),'labels')
        for k,v in x.items():
            compare(v,y[k],raw)
    elif isinstance(x,(tuple,list)):
        check(len(x)==len(y),'length')
        for a,b in zip(x,y):
            compare(a,b,raw)
    elif isinstance(x,float):
        check(isfinite(x) and abs(x-y)<=(5.e-7 if raw else 1.e-13)*abs(y),
              'raw or derived value mismatch')
    else:
        check(x==y,'metadata')


def verify(doc):
    data=doc['inputs']
    compare({k:v for k,v in doc.items() if k!='inputs'},
            {k:v for k,v in assemble({}).items() if k!='inputs'})
    check(data.keys()=={'0-8192','0-16384','1-8192','1-16384'},'launch keys')
    length=Q('50e-6')/Q('1.973269804e-16')
    lam4=Q('.303')**2*6*EPS*Q('2.435e18')**2*length**2
    low,high=Q('452540941.06'),Q('452540941.07')
    check(low**4<lam4<high**4,'fixed time unit')
    roots={}
    for key,row in data.items():
        check(key==str(row['pulse'])+'-'+str(row['steps']),'case labels')
        flux=verify_spline(row)
        crossings,times=crossing_states(row)
        compare(crossings,row['crossings'])
        roots[key]=times
        verify_start(row,times['33'])
        first=crossings['contact']
        check(first['t']==first['phi']==first['u']==first['Z']==0 and
              first['p']==[0.,1.] and first['X'][0]>0 and first['X'][1]==0 and
              abs(first['wave_density']/1e-60-1)<1e-13,'contact state')
        check(Q(row['incident'][-1][0])-times['25'][1]>Q('.0005'),'incident coverage')
        gap=((times['25'][0]-times['33'][1])*low,(times['25'][1]-times['33'][0])*high)
        left,right=(831463,831464) if row['pulse']==0 else (833014,833015)
        check(left<gap[0]<=gap[1]<right,'gap in fixed s')
        print(key,'t33',crossings['33']['t'],'t25',crossings['25']['t'],
              'integral j^2',float(flux),'knots',len(row['incident']))
    for p in ('0','1'):
        for e in EXPS:
            a,b=roots[p+'-8192'][str(e)],roots[p+'-16384'][str(e)]
            check(max(a[1]-b[0],b[1]-a[0])<Q('1.5e-10'),'time refinement')


if __name__=='__main__':
    if len(sys.argv)>2:
        raise SystemExit('usage: input.py [prepared-cloud-5-root]')
    doc=json.loads((HERE/'input.json').read_text())
    verify(doc)
    if len(sys.argv)==2:
        archive=Path(sys.argv[1]).resolve()
        cases={}
        for key,ref in doc['inputs'].items():
            row=extract(archive,ref['pulse'],ref['steps'])
            compare(row,{k:v for k,v in ref.items() if k!='crossings'},True)
            row['crossings']=crossing_states(row)[0]
            cases[key]=row
        verify(assemble(cases))
        print('Recomputed and checked both launches at both resolutions.')
    print('Verified contact, 32 crossings and all incident intervals.')
