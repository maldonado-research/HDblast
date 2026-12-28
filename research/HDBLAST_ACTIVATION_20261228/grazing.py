"""Find a double zero of the receiver switching function in the B family.
Run from this directory with the JAX environment in README.md.
"""
from pathlib import Path
import sys,csv
import numpy as np
from scipy.optimize import brentq
import jax
sys.path.insert(0,str(Path(__file__).resolve().parent))
from paths import inputs,build,cut

def cubic(y,dt,k=9,v=11):
    a=y[:-1,k]
    b=dt*y[:-1,v]
    h=y[1:,k]-a
    e=dt*y[1:,v]
    return np.stack([a,b,3*h-2*b-e,b+e-2*h],axis=1)

def value(c,t):
    return c[0]+t*(c[1]+t*(c[2]+t*c[3]))

def slope(c,t):
    return c[1]+t*(2*c[2]+3*t*c[3])

def critical(c):
    # Only interior extrema can split a monotone interval.
    a,b,d=3*c[3],2*c[2],c[1]
    disc=b*b-4*a*d
    if disc<=0:
        return []
    h=-.5*(b+np.copysign(np.sqrt(disc),b))
    return sorted({t for t in ([h/a,d/h] if a else [d/h]) if 0<t<1})

def roots(c):
    # Search only steps for which the cubic Bezier convex hull includes zero.
    ctrl=np.array([c[:,0],c[:,0]+c[:,1]/3,c[:,0]+(2*c[:,1]+c[:,2])/3,c.sum(axis=1)])
    out=[]
    for i in np.flatnonzero((ctrl.min(axis=0)<=0)&(ctrl.max(axis=0)>=0)):
        p=c[i]
        ts=[0.,*critical(p),1.]
        for l,r in zip(ts,ts[1:]):
            if value(p,l)==0:
                out.append((i,l))
            elif value(p,l)*value(p,r)<0:
                out.append((i,brentq(lambda t:value(p,t),l,r)))
    return out

def valley(y,dt):
    c=cubic(y,dt)
    idx=np.flatnonzero((y[:-1,0]>3.09)&(y[1:,0]<3.24)&(y[:-1,11]<=0)&(y[1:,11]>0))
    assert len(idx)==1,idx
    i=int(idx[0])
    p=c[i]
    t=brentq(lambda t:slope(p,t),0.,1.)
    return i,t,value(p,t),(2*p[2]+6*t*p[3])/dt[i]**2

def write(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def event(y,dt,pos):
    i,t=pos
    R,C,X=[cubic(y,dt,k,v)[i] for k,v in [(0,12),(5,13),(9,11)]]
    return dict(i=i,t=t,u=np.sum(dt[:i])+t*dt[i],R=value(R,t),tau=value(C,t),
                vR=slope(R,t)/dt[i],clock=slope(C,t)/dt[i],vX=slope(X,t)/dt[i])

def summary(y,dt):
    i,t,x,acc=valley(y,dt)
    center=event(y,dt,(i,t))
    rs=roots(cubic(y,dt))
    assert len(rs) in (2,4)
    events=[event(y,dt,a) for a in rs]
    gap=lambda key: events[2][key]-events[1][key] if len(events)==4 else 0.
    return dict(xmin=x,Rmin=center['R'],tau_min=center['tau'],u_min=center['u'],
        first=events[0]['R'],last=events[-1]['R'],gapR=gap('R'),gapTau=gap('tau'),
        changes=len(rs),sampled=np.count_nonzero(np.diff(y[:,9]>0)),E=y[-1,10],
        defect=np.max(abs(y[:,6])),work=np.max(abs(y[:,8])))

def run(c,m,refine,out,full):
    out.mkdir(exist_ok=True,parents=True)
    solver=jax.jit(build(c,m))
    zero,s,w,d=inputs('B',c,m,refine)
    dt=np.asarray(d)
    def calc(r,seed=0.):
        xy=zero.at[0,9].set(float(seed))
        a,ok=solver(xy,s,w,d,cut*float(r))
        y=np.asarray(a)
        assert min(ok)>=0 and np.isfinite(y).all() and np.all(np.diff(y[:,0])>0)
        return y
    def score(r):
        return valley(calc(r),dt)[2]
    r=brentq(score,.91,.915,xtol=2.e-14)
    y=calc(r)
    i,t,x,acc=valley(y,dt)
    tag=f'{c}_{m}_{refine}'
    print('B fold',tag,r,i,t,x,acc,flush=True)
    assert abs(x)<1.e-10 and acc>0
    np.savez(out/f'critical_{tag}.npz',r=r,dt=dt,y=y)
    mid=event(y,dt,(i,t))
    rows=[]
    for order in ([4,5,6,7,8,9,10] if full else [5,6,8]):
        for sign in [-1,1]:
            dr=sign*10.**(-order)
            rows.append(dict(dr=dr,**summary(calc(r+dr),dt)))
    def diff(h):
        return sum(np.sign(a['dr'])*a['xmin'] for a in rows if abs(a['dr'])==h)/(2*h)
    xr=diff(1.e-6)
    coef=2*np.sqrt(-2*xr/acc)
    info=dict(cells=c,modes=m,refine=refine,r=r,x=x,**mid,acc=acc,xr=xr,xr5=diff(1.e-5),xr8=diff(1.e-8),
              CR=coef*mid['vR'],CT=coef*mid['clock'],E=y[-1,10],peak=np.max(abs(y[:,6])))
    print(info,flush=True)
    write(out/f'fold_{tag}.csv',[info])
    write(out/f'scan_{tag}.csv',rows)
    if full:
        pairs=[]
        for size in [.01,.001,.0001,1.e-5,1.e-6]:
            for eps in [size,-size]:
                pairs.append(dict(epsilon=eps,E0=10*eps**2/(1-(eps/10)**2),**summary(calc(r,eps),dt)))
        write(out/f'pairs_{tag}.csv',pairs)

if __name__=='__main__':
    c,m,refine,folder,*extra=sys.argv[1:]
    run(int(c),int(m),int(refine),Path(folder),'--full' in extra)
