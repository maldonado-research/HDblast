"""Two coherent Dirac passages on a prescribed kinetic history."""
import json
from pathlib import Path
from math import fsum, pi
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent


def check(ok,label):
    if not ok:
        raise ArithmeticError(label)


def dot(x,y):
    return np.sum(x*y,axis=-1)


def norm(x):
    return np.sqrt(dot(x,x))


def scale(a,x):
    return np.expand_dims(a,-1)*x


def vector(x,y,z):
    return np.stack(np.broadcast_arrays(x,y,z),axis=-1)


def frames(spline,s,k,l,m,derivative=False):
    # m includes the sign of the mass matrix in the spin block.
    A,a=np.moveaxis(spline(s),-1,0)
    b=A-k
    b1,a1=np.moveaxis(spline(s,1),-1,0)
    b2,a2=np.moveaxis(spline(s,2),-1,0)
    h=vector(l,m*a,b)
    h1=vector(0,m*a1,b1)
    h2=vector(0,m*a2,b2)
    w=norm(h)
    w1=dot(h,h1)/w
    n=scale(1/w,h)
    p=-a/(2*w**3)
    p1=p*(a1/a-3*w1/w)
    d=np.cross(h,h1)
    d1=np.cross(h,h2)
    u=scale(p,d)
    u1=scale(p1,d)+scale(p,d1)
    z=scale(-a/(2*w*w),np.cross(h,u1))
    v=n+u+z
    r=scale(1/norm(v),v)
    if not derivative:
        return r
    b3,a3=np.moveaxis(spline(s,3),-1,0)
    h3=vector(0,m*a3,b3)
    w2=(dot(h1,h1)+dot(h,h2)-w1**2)/w
    p2=p*(a2/a-6*(a1/a)*(w1/w)+12*(w1/w)**2-3*w2/w)
    d2=np.cross(h1,h2)+np.cross(h,h3)
    u2=scale(p2,d)+scale(2*p1,d1)+scale(p,d2)
    z1=scale(a1/a-2*w1/w,z)+scale(-a/(2*w*w),np.cross(h1,u1)+np.cross(h,u2))
    delta=scale(1/norm(v),z1-scale(dot(r,z1),r))
    r1=scale(2*w/a,np.cross(n,r))+delta
    gamma=(r[...,0]*r1[...,1]-r[...,1]*r1[...,0])/(2*(1+r[...,2]))
    g=w/a
    # Separate the large dynamical action and the small local correction.
    correction=-.5*g*dot(r-n,r-n)+gamma
    return g,correction,.5*norm(delta)


def column(r,south=False):
    # Unit spinor with Bloch direction r. Use the pole opposite the singularity.
    x,y,z=np.moveaxis(r,-1,0)
    if south:
        return np.stack((x-1j*y,1-z),axis=-1)/np.sqrt(2*(1-z))[...,None]
    return np.stack((1+z,x+1j*y),axis=-1)/np.sqrt(2*(1+z))[...,None]


def unitary(col):
    u,v=np.moveaxis(col,-1,0)
    return np.stack((col,np.stack((-v.conj(),u.conj()),axis=-1)),axis=-1)


def bernstein(spline,L,R):
    # On each piece, bound a cubic and its first three derivatives by
    # the Bernstein convex hull in local time. Last coordinate is (A,alpha).
    dt=(R-L)[:,None]
    f0=spline(L)
    f1=spline(R)
    d0=spline(L,1)
    d1=spline(R,1)
    # Obtain higher derivatives at midpoints to avoid endpoint roundoff
    # amplification on a short, clipped first or last piece.
    mid=.5*(L+R)
    d2=spline(mid,2)
    d3=spline(mid,3)
    f=np.stack((f0,f0+(dt/3)*d0,f1-(dt/3)*d1,f1))
    d=np.stack((d0,d0+.5*dt*(d2-.5*dt*d3),d1))
    dd=np.stack((d2-.5*dt*d3,d2+.5*dt*d3))
    return f,np.max(abs(d),axis=0),np.max(abs(dd),axis=0),abs(d3)


def defect_bound(spline,L,R,k,l,m,half=None):
    # Upper estimate of 1/2 integral |z'| for this piecewise cubic input.
    f,D1,D2,D3=bernstein(spline,L,R)
    b=f[:,:,0]-k
    bmin=np.min(b,axis=0)
    bmax=np.max(b,axis=0)
    if half is not None:
        bmin-=half
        bmax+=half
    amin=np.min(f[:,:,1],axis=0)
    a=np.max(f[:,:,1],axis=0)
    check(np.all((bmin>0)&(amin>0)),'positive bridge')
    b1,a1=D1.T
    b2,a2=D2.T
    b3,a3=D3.T
    w=np.sqrt(l*l+(m*amin)**2+bmin*bmin)
    H=np.hypot(b1,m*a1)
    I=np.hypot(b2,m*a2)
    w2=I+H**2/w
    p=a/(2*w**3)
    p1=p*(a1/a+3*H/w)
    p2=p*(a2/a+6*(a1/a)*(H/w)+12*(H/w)**2+3*w2/w)
    t=np.hypot(l,m*a)
    t2=abs(m)*np.hypot(l,bmax)
    d=t*b1+t2*a1
    d1=t*b2+t2*a2
    d2=t*b3+t2*a3+H*I
    u1=p1*d+p*d1
    u2=p2*d+2*p1*d1+p*d2
    z1=(a1+3*a*H/w)/(2*w)*u1+a/(2*w)*u2
    estimate=float(.5*np.dot(R-L,z1))
    if half is None:
        return estimate
    gap=p*d+a*u1/(2*w)
    gmax=np.hypot(t,bmax)/amin
    check(np.min(bmin/np.hypot(bmin,t)-gap)>.95,'bridge hemisphere')
    correction=.5*gmax*gap**2+(t/w+gap)*(2*gmax*gap+z1)/3.9
    return estimate,float(np.dot(R-L,correction))


def bridge(spline,si,sf,k,l,m,order):
    x=spline.x
    edges=np.r_[si,x[(si<x)&(x<sf)],sf]
    L,R=edges[:-1],edges[1:]
    bound=defect_bound(spline,L,R,k,l,m)
    q,w=np.polynomial.legendre.leggauss(order)
    s=.5*((R-L)[:,None]*q+(R+L)[:,None])
    wt=.5*(R-L)[:,None]*w
    g,dc,defect=frames(spline,s,k,l,m,True)
    angle=fsum((wt*g).ravel())
    adjust=fsum((wt*dc).ravel())
    measured=fsum((wt*defect).ravel())
    check(measured<=bound,'bridge estimate')
    return angle,adjust,measured,bound


def windows(spline,k,cut,max_ix):
    # Locate a positive crossing, then a negative crossing of the same label.
    x=spline.x
    A=spline(x)[:,0]
    peak=x[max_ix]
    check(max(A[0],A[-1])<k-cut<k+cut<A[max_ix],'two passages bracketed')
    def zero(lo,hi,target):
        return brentq(lambda t:spline(t)[0]-target,lo,hi)
    left=[zero(x[0],peak,k+b) for b in (-cut,0,cut)]
    right=[zero(peak,x[-1],k+b) for b in (cut,0,-cut)]
    return np.array([left,right])


def passages(spline,ts,k,l,m,rtol):
    # Matrix U on each finite window using local scaled time tau in [0,1].
    start,stop=ts[:,:,0],ts[:,:,2]
    delta=stop-start
    check(np.all(delta>0),'time order')
    def rhs(tau,state):
        A,a=np.moveaxis(spline(start+tau*delta),-1,0)
        b=A-k[:,None]
        c=l[:,None]+1j*m[:,None]*a
        u,v=state.reshape(2,*start.shape)
        fac=-1j*delta/a
        du=fac*(b*u+c.conj()*v)
        dv=fac*(c*u-b*v)
        return np.concatenate((du.ravel(),dv.ravel()))
    init=np.r_[np.ones(start.size),np.zeros(start.size)].astype(complex)
    sol=solve_ivp(rhs,(0.,1.),init,t_eval=[1.],method='DOP853',rtol=rtol,atol=.02*rtol)
    check(sol.success,'local propagation')
    col=sol.y[:,-1].reshape(2,*start.shape).transpose(1,2,0)
    defect=np.sum(abs(col)**2,axis=-1)-1
    U=unitary(col/np.sqrt(1+defect[...,None]))
    r0,r1,r2,r3=[frames(spline,s,k,l,m) for s in
                  (start[:,0],stop[:,0],start[:,1],stop[:,1])]
    incoming=column(-r0)
    outgoing=column(r3,south=True)
    first=unitary(column(r1)).conj().transpose(0,2,1)
    last=unitary(column(r2))
    c1=(first@U[:,0]@incoming[...,None])[...,0]
    c2=(outgoing[:,None,:].conj()@U[:,1]@last)[:,0,:]
    return c1,c2,float(np.max(abs(defect)))


def stitched(spline,labels,cut=4.,rtol=2.e-12,order=6):
    k,l,m=np.array(labels).T
    max_ix=np.argmax(spline(spline.x)[:,0])
    ts=np.array([windows(spline,t,cut,max_ix) for t in k])
    c1,c2,err=passages(spline,ts,k,l,m,rtol)
    rows=[]
    for j,label in enumerate(labels):
        s=ts[j]
        theta,corr,defect,bound=bridge(spline,s[0,2],s[1,0],*label,order)
        rot=np.exp(-1j*theta)*np.exp(-1j*corr)
        a,b=c1[j]*c2[j]
        p1,p2=abs(c1[j,0])**2,abs(c2[j,1])**2
        avg=p1+p2-2*p1*p2
        amp=2*abs(a*b)
        phase=np.angle(a*b.conjugate()*rot**2)
        P=abs(a*rot+b*rot.conjugate())**2
        check(abs(P-avg-amp*np.cos(phase))<1.e-12*avg,'interference identity')
        centers=s[:,1]
        alpha=spline(centers)[:,1]
        y=spline(centers,1)[:,0]*alpha
        ref=np.exp(-pi*(l[j]**2+(m[j]*alpha)**2)/abs(y))
        rows.append(dict(k=k[j],l=l[j],sign=int(np.sign(m[j])),times=centers.tolist(),
                         cut_times=s[:,[0,2]].tolist(),y=y.tolist(),lcfa=ref.tolist(),
                         p1=p1,p2=p2,average=avg,coherent=P,amplitude=amp,phase=phase,
                         action=theta,adjustment=corr,defect=defect,bound=bound))
    return rows,err


def bounds_on_bin(sp,central,mu):
    # Uniform longitudinal average of width .001, around the k nearest 900.
    # Analytic estimates use broad bounds checked on both histories.
    B,half,k=6.,.0005,central['k']
    check(central['l']==0 and 0<mu<.287,'spin bin')
    x=sp.x
    ix=np.argmax(sp(x)[:,0])
    lo,hi=[windows(sp,v,B,ix) for v in (k-half,k+half)]

    def split(left,right):
        t=np.r_[left,x[(x>left)&(x<right)],right]
        return t[:-1],t[1:]

    for sign,left,right in ((1,lo[0,0],hi[0,2]),(-1,hi[1,0],lo[1,2])):
        L,R=split(left,right)
        f,D1,D2,D3=bernstein(sp,L,R)
        check(np.min(f[:,:,1])>.9999 and np.max(f[:,:,1])<1.0001,'alpha range')
        check(np.min(sign*sp(L,1)[:,0]-D2[:,0]*(R-L))>.026 and
              max(D1[:,0])<.028,'crossing speeds')
        check(max(D2[:,0])<1.3e-6 and max(D3[:,0])<1.e-8 and
              max(np.max(d[:,1]) for d in (D1,D2,D3))<1.e-9,'crossing derivatives')
    L,R=split(lo[0,2],lo[1,0])
    f=bernstein(sp,L,R)[0]
    check(np.min(f[:,:,1])>.9999 and np.max(f[:,:,1])<1.0001,'bridge alpha')
    error,adjust=defect_bound(sp,L,R,k,0.,mu,half)
    # At fixed b, |dU/dk| <= integral |d(h/y)/dk| db.
    lipschitz=2*B*.287*1.e-9/(.026*.02599)+(B*B+2*B*.288)*1.301e-6/(.026*.02599**2)
    check(lipschitz+.02<3.1,'differentiated passage')
    smooth=3.1
    shortest,longest=hi[1,0]-hi[0,2],lo[1,0]-lo[0,2]
    speed=2*shortest*B/(1.0001*np.hypot(.288,B))
    curvature=2*(longest*.287**2*1.0001/B**3+2/(.9999*.026)+
                 2*6.1*(1.e-9/.9999+1.3e-6/.026)/.026**2)
    check(speed>230000 and curvature<400,'action derivatives')
    # Allow margin in the numerical center amplitudes.
    check(.0077<=np.sqrt(central['p1'])<=.0090 and
          .0077<=np.sqrt(central['p2'])<=.0090,'center amplitudes')
    r=.0091+half*smooth
    floor=2*.0076**2*(1-.0091**2)-2*smooth*r*half
    C=2*r*r
    Cp=4*smooth*r*(1+r)
    ibp=(C/half+Cp+C*400/230000)/230000
    corr=2*C*adjust
    residual=4*r*error+error**2
    return dict(speed=speed,curvature=curvature,max_defect=error,max_adjustment=adjust,
                min_mean=floor,by_parts=ibp,correction=corr,transport=residual,
                relative=(ibp+corr+residual)/floor)


def data(root,pulse,fine):
    tag='fine' if fine else ''
    s,A,alpha,y=np.load(root/f'trace{pulse}{tag}.npy',allow_pickle=False).T
    mu=json.loads((root/f'zero{pulse}.json').read_text())['mu']
    bs=np.load(root/f'birth{pulse}.npy',allow_pickle=False)
    ids=[np.argmin(abs(bs[:,0]-k)) for k in (800.,900.,1000.)]
    check(np.all(bs[ids,2]>0),'occupied rows')
    labels=[(bs[i,0],l,mu*sign) for i in ids for l in (0.,.08) for sign in (-1,1)]
    sp=CubicSpline(s,np.stack((A,alpha),axis=1),extrapolate=False)
    # Every passage cut and scan label lies within 790 < A < 1010.
    # Require one increasing and one decreasing crossing of each such A.
    L,R=s[:-1],s[1:]
    f,D1,D2,D3=bernstein(sp,L,R)
    peak=s[np.argmax(A)]
    sign=np.where(L<peak,1,-1)
    active=(np.min(f[:,:,0],axis=0)<1010)&(np.max(f[:,:,0],axis=0)>790)
    check(max(A[0],A[-1])<790<1010<max(A) and np.min(f[:,:,1])>.99 and
          np.all((sign*sp(L,1)[:,0]-D2[:,0]*(R-L))[active]>.015),
          'single crossing on each branch')
    err=float(max(abs(sp(s,1)[:,0]*alpha-y)))
    return sp,labels,mu,err,float(bs[ids[1]+1,0]-bs[ids[1],0])


def comparison(primary,control):
    def largest(fun):
        return float(max(fun(q,r) for q,r in zip(primary,control,strict=True)))
    return dict(max_coherent=largest(lambda q,r:abs(q['coherent']-r['coherent'])/q['average']),
                max_mean=largest(lambda q,r:abs(q['average']-r['average'])/q['average']),
                max_action=largest(lambda q,r:abs(q['action']-r['action'])))


def compute(root,pulse):
    sp,labels,mu,err,step=data(root,pulse,False)
    rows,norm_error=stitched(sp,labels,6.)
    print('main pulse',pulse,flush=True)
    report=dict(mu=mu,main=rows,main_slope_error=err,neighbor_spacing=step,
                bin=bounds_on_bin(sp,rows[5],mu),norm_error=norm_error)
    for tag,cut,rtol,order in [('short',4.,2.e-12,6),('loose',6.,2.e-10,10),
                               ('fine',6.,2.e-12,6)]:
        if tag=='fine':
            current,labels,mu,err,_=data(root,pulse,True)
            report['fine_slope_error']=err
        else:
            current=sp
        runs,drift=stitched(current,labels,cut,rtol,order)
        report[tag]=runs
        report[tag+'_norm_error']=drift
        report[tag+'_comparison']=comparison(rows,runs)
        print(tag,report[tag+'_comparison'],flush=True)
        if tag=='fine':
            report['fine_bin']=bounds_on_bin(current,runs[5],mu)
    # Roughly one oscillation from the temporal separation of the two zeros.
    center=rows[5]
    s1,s2=center['times']
    period=pi/(s2-s1)
    nearby=[(center['k']+period*j/16,0.,mu) for j in range(17)]
    scan,drift=stitched(sp,nearby,6.)
    relative=[q['coherent']/q['average'] for q in scan]
    report.update(period=period,scan=scan,scan_norm_error=drift,
                  min_ratio=min(relative),max_ratio=max(relative),
                  scan_mean=float(np.mean(relative[:-1])))
    return report


def direct_control():
    # Short smooth reversal for which direct integration of the whole
    # oscillatory interval remains affordable. Both signs have nonzero l.
    s=np.linspace(-800.,800.,201)
    a=1.+.08*np.sin(.003*s)
    A=8.-(s/155.)**2
    sp=CubicSpline(s,np.stack((A,a),axis=1))
    labels=[(0.,.05,sign*.28611890789888017) for sign in (-1,1)]
    rows,drift=stitched(sp,labels,4.)
    for row,(k,l,m) in zip(rows,labels,strict=True):
        start=row['cut_times'][0][0]
        stop=row['cut_times'][1][1]
        incoming=column(-frames(sp,start,k,l,m))
        outgoing=column(frames(sp,stop,k,l,m),True)
        def rhs(t,y):
            A,a=sp(t)
            b=A-k
            c=l+1j*m*a
            return -1j/a*np.array([b*y[0]+c.conjugate()*y[1],c*y[0]-b*y[1]])
        sol=solve_ivp(rhs,(start,stop),incoming,t_eval=[stop],method='DOP853',
                      rtol=2.e-12,atol=4.e-14)
        check(sol.success,'direct reversal')
        row['direct']=float(abs(outgoing.conj()@sol.y[:,-1])**2)
    return rows


def verify(d):
    check(len(d['control'])==2 and len(d['runs'])==2,'experiment count')
    for row in d['control']:
        check(abs(row['direct']-row['coherent'])<5.e-10,'synthetic comparison')
    for case in d['runs']:
        for name in ('main','short','loose','fine','scan'):
            rows=case[name]
            check(len(rows)==(17 if name=='scan' else 12),'passage count')
            for r in rows:
                check(0<r['p1']<.001 and 0<r['p2']<.001 and 0<=r['coherent']<.002,
                      'probability range')
                check(0<r['defect']<=r['bound']<(5.e-7 if name=='short' else 6.e-8),
                      'bridge transport')
                check(.93<r['amplitude']/r['average']<=1.0000001,'visibility')
                for j,n in enumerate(('p1','p2')):
                    check(abs(r[n]/r['lcfa'][j]-1)<5.e-6,'local probability')
            key='' if name=='main' else name+'_'
            check(case[key+'norm_error']<(5.e-8 if name=='loose' else 1.e-9),'unitarity')
        check(case['main_slope_error']<7.e-7 and case['fine_slope_error']<3.e-7,
              'potential slope checks')
        for name in ('bin','fine_bin'):
            z=case[name]
            check(z['relative']<.035 and z['max_defect']<4.e-8 and
                  z['max_adjustment']<.00065 and z['min_mean']>8.e-5,
                  'local averaging')
        for name in ('short','loose'):
            z=case[name+'_comparison']
            check(max(z['max_coherent'],z['max_mean'])<5.e-7,'integration change')
        z=case['fine_comparison']
        check(z['max_coherent']>.9 and z['max_mean']<1.e-5 and z['max_action']>25.,
              'trace sensitivity')
        check(case['min_ratio']<.01 and case['max_ratio']>1.99 and
              abs(case['scan_mean']-1)<.0001,'fringe scan')


def compare(now,saved):
    for run,ref in zip(now['runs'],saved['runs'],strict=True):
        for tag in ('main','short','loose','fine','scan'):
            for row,old in zip(run[tag],ref[tag],strict=True):
                for key in ('k','l','sign','times','cut_times','y','p1','p2','lcfa',
                            'average','amplitude','adjustment'):
                    np.testing.assert_allclose(row[key],old[key],rtol=3.e-7,atol=1.e-13)
                check(abs(row['coherent']-old['coherent'])<1.e-5*old['average'] and
                      abs(row['action']-old['action'])<1.e-6 and
                      abs(np.exp(1j*(row['phase']-old['phase']))-1)<1.e-5,
                      'replay of coherent history')
        for tag in ('bin','fine_bin'):
            np.testing.assert_allclose(run[tag]['relative'],ref[tag]['relative'],rtol=1.e-5)
    for r,t in zip(now['control'],saved['control'],strict=True):
        np.testing.assert_allclose(r['direct'],t['direct'],rtol=1.e-7)


if __name__=='__main__':
    import sys
    if len(sys.argv)>2:
        raise SystemExit('usage: recross.py [directory-with-traces]')
    root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE
    saved=json.loads((HERE/'recross.json').read_text())
    verify(saved)
    result=dict(runs=[compute(root,i) for i in (0,1)],control=direct_control())
    verify(result)
    compare(result,saved)
    print('Verified coherent passages, phase averages and short reversal control.')
