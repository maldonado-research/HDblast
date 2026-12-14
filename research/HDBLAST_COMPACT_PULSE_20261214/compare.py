"""Cross-check the local angular evolution against periodic and analytic controls."""
from math import pi
import numpy as np
from scipy.special import j0,roots_legendre

def flat(w,step):
    x,g=roots_legendre(96)
    u=(1+x)/2
    for n in [1,3,112,1024,2048,4096,6144]:
        z=n*w.RHO
        integ=g@(u*np.sin(u*z)*(1-u*u)**w.P)/(2*z)
        assert abs(integ-w.coeff(z))<2e-16
    errors=[]
    for m in [80,160,320,640]:
        t=np.linspace(0,w.T,m+1)
        h=t[1]
        d=h*100/199
        k=np.array([0.,89.])
        c=1+.3*np.sin(8*t)
        exact=t[:,None]/2*(t[:,None]/w.T)**3*(
            j0(t[:,None,None]*k[None,:,None]*(1-u))@(g*u**3))
        s=(t[:,None]/w.T)**3-c[:,None]*exact
        args=(step,np.ones((2*m+1,3)),c,s,h,d)
        green,_=w.impulse(*args,flat=True)
        if m==80:
            assert np.array_equal(green,w.impulse(*args,flat=True,full=True)[0])
        coeff=2*np.cos(d*np.arange(green.shape[1])[:,None]*k)
        coeff[0]=1
        result=np.einsum('ikm,km->im',green,coeff)
        errors.append(abs(result-exact).max(axis=0))
    print('Flat errors for k = 0, 89',np.array(errors),flush=True)
    ratio=np.array(errors[:-1])/errors[1:]
    assert np.all((3.8<ratio)&(ratio<4.2))

def peak(x):
    return np.linalg.norm(x,axis=-1).max()

def study(w,step,old,line,case,R,save):
    ds=[]; ps=[]; rows=[]; traces=[]
    for m in [500,1000,2000]:
        x=np.linspace(0,w.T,m+1)
        states=w.states(line,case,R,m)
        direct,(J,V,margin)=w.direct(step,states)
        spectral=w.periodic(old,states)
        if m==1000:
            higher=w.periodic(old,states,nmax=12288)
            copies=w.periodic(old,states,q=20,nmax=12288)
        ds.append(direct[::m//500])
        ps.append(spectral[::m//500])
        for j,receiver in enumerate(['near','far']):
            D=direct[:,j]; H=spectral[:,j]
            norm=peak(D)
            edge=w.ANGLES[j]-w.RHO
            # Last strict pre-front sample is determined by the rational
            # fractions edge/T = 3/25,23/25. The sample at the edge is excluded.
            stop=m*(3 if j==0 else 23)//25
            assert x[stop-1]+.042*.034**2*x[stop-1]**3<edge and abs(x[stop]-edge)<1e-15
            last_zero=1+stop*199//200
            assert np.all(D[:last_zero+1]==0)
            pre=peak(D[:stop])/norm
            assert pre<1e-14 and J<1.00074 and margin>.018
            rows.append(dict(case=case,R=R,receiver=receiver,M=m,peak=norm,
                             peak_j=int(np.argmax(np.linalg.norm(D,axis=1))),
                             grid_zero_through=last_zero,last_strict_pre=stop-1,
                             direct_pre=pre,periodic_pre=peak(H[:stop])/norm,
                             discrepancy=peak(D-H)/norm,J_max=J,V_max=V,courant_margin=margin))
            if m==1000:
                rows[-1].update(tail=peak(H-higher[:,j])/norm,copy=peak(higher[:,j]-copies[:,j])/norm)
            if m==2000 and save:
                for i in range(m+1):
                    traces.append(dict(receiver=receiver,j=i,x=x[i],direct_plus=D[i,0],
                                       direct_cross=D[i,1],periodic_plus=H[i,0],periodic_cross=H[i,1]))
        print("Completed",case,R,m,flush=True)
    checks=[]
    for j,receiver in enumerate(['near','far']):
        a,b,c=[d[:,j] for d in ds]
        v,y,z=[d[:,j] for d in ps]
        den=peak(c)
        factor=peak(a-b)/peak(b-c)
        extrap=peak((4*(c-z)-(b-y))/3)/den
        tail=rows[2+j].pop('tail')
        copy=rows[2+j].pop('copy')
        checks.append(dict(case=case,R=R,receiver=receiver,direct_change=peak(b-c)/den,
                           direct_factor=factor,periodic_change=peak(y-z)/den,
                           periodic_factor=peak(v-y)/peak(y-z),extrapolated_gap=extrap,
                           M1000_cutoff_change=tail,M1000_period_change=copy))
    return rows,checks,traces
