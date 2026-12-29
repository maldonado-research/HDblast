"""Recompute single-multiplet pulses using a two-coordinate cosine grid."""
import csv
import os
from pathlib import Path
import sys

os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.fft import dctn, idctn
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import LinearOperator, lobpcg

ROOT=Path(__file__).resolve().parent
OBS=('G','H','chi0','chi','purity0','purity','overlap','mean','Y2','Wtrace','Wr')


def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


def spectral(v,a):
    return idctn(a*dctn(v,norm='ortho'),norm='ortho')


def ground(y,q,w,K,V):
    """Smallest computed eigenpair at zero drive, using one preconditioned vector."""
    size=K.size

    def operator(fn):
        def apply(v):
            return fn(v.reshape(K.shape)).ravel()
        return LinearOperator((size,size),matvec=apply,dtype=float)

    h=operator(lambda v:spectral(v,K)+V*v)
    left=1/np.sqrt(V+45)
    center=1/(K+45)
    p=operator(lambda v:left*spectral(left*v,center))
    seed=np.exp(-y*y-.5*w*q*q).reshape(-1,1)
    energy,vec=lobpcg(h,seed,M=p,largest=False,maxiter=250,tol=2.e-10)
    G=energy[0]
    psi=vec[:,0].reshape(K.shape)
    assert np.linalg.norm((h@psi.ravel())-G*psi.ravel())<5.e-9
    assert np.linalg.norm(psi-psi[::-1])<1.e-8
    return G,psi


def work(drive,grid,moments,b):
    # Integrate trace work by parts because F vanishes at both endpoints.
    # Use a quadrature independent of the evolution stages.
    knots=np.unique(np.r_[drive.x,grid])
    a=knots[:-1]
    d=np.diff(knots)
    x,w=np.polynomial.legendre.leggauss(8)
    t=(a[:,None]+d[:,None]*(x+1)/2).ravel()
    weight=(w*d[:,None]/2).ravel()
    moment=CubicSpline(grid,moments)
    m,s=moment(t).T
    mp,sp=moment(t,1).T
    R,F=drive(t).T
    F=np.maximum(F,0)
    Rp=drive(t,1)[:,0]
    radial=R*F*(s-3*R*b*m+2*(R*b)**2)*Rp
    trace=-radial-.5*R**2*F*(sp-2*R*b*mp)
    return np.dot(weight,trace),np.dot(weight,radial)


def unsplit(psi,drive,K,V,b,grid,y,tol):
    """Direct method of lines, with no kinetic or potential splitting."""
    def rhs(t,z):
        v=z.reshape(psi.shape)
        R,F=drive(t)
        full=V+.5*max(0.,F)*(R*(y-R*b))**2
        return (-1j*(spectral(v,K)+full*v)).ravel()

    # Sample the moments in small batches while the integrator advances.
    state=psi.ravel().astype(complex)
    moments=[(np.sum(psi**2*y),np.sum(psi**2*y*y))]
    for block in np.split(grid[1:],12):
        a=grid[len(moments)-1]
        solution=solve_ivp(rhs,(a,block[-1]),state,method='DOP853',rtol=tol,
                           atol=1.e-3*tol,t_eval=block)
        assert solution.success
        state=solution.y[:,-1].copy()
        vals=(abs(solution.y)**2).reshape(*psi.shape,-1).sum(axis=1)
        moments.extend(zip(y.ravel()@vals,(y*y).ravel()@vals))
    return state.reshape(psi.shape),moments


def split(psi,drive,K,V,b,grid,y):
    dt=grid[1]-grid[0]
    # Adjacent kinetic half drifts commute. Combine each pair into one transform.
    a=1/(2-2**(1/3))
    c=1-2*a
    ek0=np.exp(-.5j*dt*a*K)
    inner=np.exp(-.5j*dt*(a+c)*K)
    lead=np.exp(-1j*dt*a*V)
    middle=np.exp(-1j*dt*c*V)
    parts=[(a,lead,inner),(c,middle,inner),(a,lead,ek0)]
    v=psi.copy()
    moments=[(np.sum(v**2*y),np.sum(v**2*y*y))]
    for t in grid[:-1]:
        v=spectral(v,ek0)
        for factor,ev,ek in parts:
            h=dt*factor
            R,F=drive(t+h/2)
            if F>0:
                d=y-R*b
                cost=.5*(R*d)**2
                v*=np.exp(-1j*h*F*cost)
            v*=ev
            v=spectral(v,ek)
            t+=h
        prob=np.sum(abs(v)**2,axis=1,keepdims=True)
        moments.append((np.sum(prob*y),np.sum(prob*y*y)))
    return v,moments


def solve(g,b,history,ny,nq,steps,L=6.,T=6.,tol=0.):
    # Cosine midpoints on -L < Y < L and 0 < q < T. The q state is even.
    y=L*((2*np.arange(ny)+1)/ny-1)[:,None]
    q=T*((np.arange(nq)+.5)/nq)[None,:]
    ky=.5*(np.pi*np.arange(ny)/(2*L))[:,None]**2
    kq=.5*(np.pi*np.arange(nq)/T)[None,:]**2
    K=ky+kq
    w=np.sqrt(1+(g*y)**2)
    U=.5*(w*w*q*q-w)
    V=U+.5*(y*y-1)
    G,psi=ground(y,q,w,K,V)
    edge=(abs(y)>.85*L)|(q>.85*T)

    def observe(v):
        vs=abs(v)**2
        vt=abs(dctn(v,norm='ortho'))**2
        H=np.sum(vs*V+vt*K)-G
        chi=np.sum(vs*U+vt*kq)
        reduced=v.conj().T@v
        purity=np.sum(abs(reduced)**2)
        leading=np.linalg.eigvalsh(reduced)[-1]
        return H,chi,purity,leading,np.sum(vs*y),np.sum(vs*y*y),vs[edge].sum()

    H0,chi0,purity0,lam0,_,_,edge0=observe(psi)
    assert abs(H0)<5.e-10
    times,R,F=history
    assert F[0]==F[-1]==0 and np.all(F>=0)
    drive=CubicSpline(times,np.column_stack((R,F)))
    grid=np.linspace(times[0],times[-1],steps+1)
    if tol:
        v,moments=unsplit(psi,drive,K,V,b,grid,y,tol)
    else:
        v,moments=split(psi,drive,K,V,b,grid,y)
    wt,wr=work(drive,grid,moments,b)
    assert abs(np.vdot(v,v)-1)<1.e-10
    H,chi,purity,lam,mean,Y2,edge1=observe(v)
    overlap=abs(np.vdot(psi,v))**2
    return dict(G=G,H=H,chi0=chi0,chi=chi,purity0=purity0,purity=purity,
                overlap=overlap,mean=mean,Y2=Y2,Wtrace=wt,Wr=wr,
                lam0=lam0,lam=lam,workdef=abs(H-wt-wr),edge=max(edge0,edge1))


def gaussian_floor(lam):
    d=max(0.,1-lam)
    return d/(1+d)


def generate():
    raw=read('pulses.csv')
    leaders={(s['run'],s['stage']):float(s['value']) for s in read('schmidt.csv') if s['i']=='0'}
    cases=[r for r in read('results.csv')
           if r['src']=='B' and r['tag']=='base' and int(r['M'])==1]
    assert len(cases)==10
    for case in cases:
        name=case['run']
        g,b=map(float,(case['g'],case['b']))
        data=[r for r in raw if r['run']==name]
        hist=np.array([[float(r[k]) for k in ('eta','R','F')] for r in data]).T
        grids=[('main',256,72,768,6.,6.,0.)]
        if g==10 and b==1:
            grids.extend([('mesh',192,64,768,6.,6.,0.),
                          ('steps',256,72,384,6.,6.,0.),
                          ('box',320,90,768,7.5,7.5,0.),
                          ('compact',120,32,768,4.5,3.,0.),
                          ('direct',120,32,768,4.5,3.,1.e-10)])
        for label,ny,nq,n,L,T,tol in grids:
            obs=solve(g,b,hist,ny,nq,n,L,T,tol)
            diff=max(abs(obs[k]-float(case[k])) for k in OBS)
            diff_lam=max(abs(obs[k]-leaders[name,w]) for k,w in [('lam','final'),('lam0','ground')])
            yield dict(run=name,grid=label,ny=ny,nq=nq,steps=n,L=L,T=T,tol=tol,
                       **obs,max_error=diff,lambda_error=diff_lam,
                       Gaussian0=gaussian_floor(obs['lam0']),Gaussian=gaussian_floor(obs['lam']))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Leave assertions enabled')
    regenerated=[]
    for row in generate():
        print(row['run'],row['grid'],row['H'],row['max_error'],row['lambda_error'],
              row['Gaussian'],row['workdef'],flush=True)
        regenerated.append(row)
    controls={r['grid']:r for r in regenerated if r['run']=='B10b1_base'}
    for key,bound in [('mesh',1.e-6),('box',1.e-8),('steps',5.e-8),('direct',5.e-8)]:
        ref=controls['compact' if key=='direct' else 'main']
        assert max(abs(controls[key][k]-ref[k]) for k in OBS+('lam','lam0'))<bound
    for r in regenerated:
        assert r['max_error']<4.e-6 and r['lambda_error']<1.e-7
        assert r['workdef']<1.e-7 and r['edge']<1.e-6
        assert r['H']>=0 and r['lam']**2<=r['purity']+1.e-10<=r['lam']+2.e-10
    if '--write' in sys.argv:
        with (ROOT/'independent.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,regenerated[0],lineterminator='\n')
            writer.writeheader()
            writer.writerows(regenerated)
    else:
        for r,t in zip(regenerated,read('independent.csv'),strict=True):
            for k,v in r.items():
                if isinstance(v,str):
                    assert t[k]==v
                else:
                    np.testing.assert_allclose(float(t[k]),v,rtol=1.e-7,atol=1.e-8)
