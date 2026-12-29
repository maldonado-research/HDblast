"""Four complete levels, all energy and number changes. Rebuild the pair detector."""
import sys,csv
from pathlib import Path
from math import ceil,sqrt
import numpy as np
from scipy.integrate import solve_ivp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from coupling import project,radial
from omission import tails


def table(name,rows):
    file=here/(name+'.csv')
    if '--write' in sys.argv:
        with file.open('w') as out:
            w=csv.DictWriter(out,rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with file.open() as f:
        for r,s in zip(csv.DictReader(f),rows,strict=True):
            for k,v in s.items():
                assert str(v)==r[k] or abs(float(r[k])-v)<5.e-9,(name,r[k],k,v)
    print(name,len(rows),'matched',flush=True)


def target(H,labels):
    v=np.zeros(len(H))
    v[labels[0,2,0,0]]=radial((2,0,0))
    return v


def evolve(data,T,theta,compare=False):
    E,W,labels,G=data
    e=target(E,labels)
    y=e.astype(complex)
    cut=int(max(E))
    degree=20
    nsteps=ceil((1+T*cut+theta*2.19*max(abs(W).sum(axis=1).A1))/5)+4
    h=1./nsteps
    defect=leakage=0.
    V=W.astype(complex)
    GG=G.astype(complex)
    Y=np.empty((degree+1,len(E)),complex)
    X=np.empty_like(Y)
    # Positive quadrature, exact for g(z)*Y(z)^*G Y(z) of degree <=46.
    z,w=np.polynomial.legendre.leggauss(24)
    z=(z+1)/2
    w=w/2
    powers=z[:,None]**np.arange(degree+1)
    for i in range(nsteps):
        a=i*h
        g=140*np.polynomial.polynomial.polypow([a*(1-a),h*(1-2*a),-h*h],3)
        Y[0]=y
        for k in range(degree+1):
            X[k]=V@Y[k]
            if k<degree:
                Y[k+1]=1j*h/(k+1)*(T*E*Y[k]+theta*(g[:min(k,6)+1]@X[k::-1][:7]))
        y=Y.sum(axis=0)
        gauss=w*140*((a+h*z)*(1-a-h*z))**3
        s=powers@Y
        q=np.sum(s.conj()*(GG@s.T).T,axis=1).real
        assert q.min()>-1.e-9
        leakage+=theta*h*sqrt(gauss.sum()*np.dot(gauss,np.maximum(q,0)))
        for k in range(7):
            loss=theta*(g[k:]@X[degree:degree+k-7:-1])
            if k==0:
                loss+=T*E*Y[-1]
            defect+=h*np.linalg.norm(loss)/(degree+k+1)
    normerr=abs(np.linalg.norm(y)-1)
    diff=-1.
    if compare:
        sol=solve_ivp(lambda t,v:-1j*(E*v+theta/T*140*(t/T*(1-t/T))**3*(V@v)),
                      [0,T],e.astype(complex),method='DOP853',atol=1.e-14,rtol=2.e-12)
        diff=np.linalg.norm(sol.y[:,-1]-y.conj())
        assert sol.success and diff<5.e-10
    assert normerr<defect+2.e-11 and defect<1.e-8
    meta=dict(cut=cut,T=T,area=theta,dim=len(E),steps=nsteps,leakage=leakage,
              defect=defect,normerr=normerr,forward_check=diff)
    return y,meta


def summarize(y,meta,labels):
    amps=[]
    odd=nonempty=0.
    for (x,b,c,d),s in labels.items():
        a=y[s]
        assert b%2==d%2
        if d:
            nonempty+=np.vdot(a,a).real
            if d%2:
                odd+=np.vdot(a,a).real
        elif x%2==0 and c%2==0:
            v=radial((b,c,0))@a
            amps.append(dict(cut=meta['cut'],T=meta['T'],area=meta['area'],
                             x=x,b=b,c=c,re=v.real,im=v.imag))
    meta.update(odd_from_pair=odd,fourth_from_pair=nonempty)
    return amps


def rebuild():
    rows=[]
    amp=[]
    for K in [20,24,26]:
        H,W,labels,d=project(K,4,True)
        G=tails(d,H,K)
        print('Tail form',G.nnz,flush=True)
        v=target(H,labels)
        assert abs(v@W@v-3)<1.e-10 and abs(np.linalg.norm(W@v)**2-648)<1.e-9
        assert abs((W[:,0].power(2)).sum()-237)<1.e-9 and abs(W[0,0])<1.e-12
        for T in [.15,.20,.30]:
            for area in [.001,.005,.015,.030]:
                y,m=evolve((H,W,labels,G),T,area,K==20)
                amp.extend(summarize(y,m,labels))
                rows.append(m)
                print(K,T,area,m['leakage'],m['odd_from_pair'],m['fourth_from_pair'],flush=True)
        del d,G,W
    table('four_error',rows)
    table('four_amplitude',amp)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rebuild()
