"""Evolve one detector backwards. Bound both time defect and occupation leakage."""
import csv,sys
from math import ceil
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from vertex import build

def evolve(data,T,area,degree=20,compare=False,stepfactor=1.):
    E,V,R,ids=data
    cut=int(E[-1])
    j=ids[0,2,0]
    nsteps=ceil(stepfactor*(1+T*cut+area*2.19*max(abs(V).sum(axis=1).A1))/5)+3
    h=1./nsteps
    y=np.zeros(len(E),complex)
    y[j]=1.
    leak=local=0.
    w=np.arange(1,degree+2)
    vr=V.astype(complex)
    rr=R.astype(complex)
    Y=np.empty((degree+1,len(E)),complex)
    X=np.empty_like(Y)
    for i in range(nsteps):
        a=i*h
        g=140*np.polynomial.polynomial.polypow([a*(1-a),h*(1-2*a),-h*h],3)
        Y[0]=y
        for k in range(degree+1):
            X[k]=vr@Y[k]
            if k<degree:
                Y[k+1]=1j*h/(k+1)*(T*E*Y[k]+area*(g[:min(k,6)+1]@X[k::-1][:7]))
        y=Y.sum(axis=0)
        moments=(1/(w[:,None]+np.arange(7)))@g
        assert min(moments)>0
        leak+=area*h*(moments@np.linalg.norm(rr@Y.T,axis=0))
        for k in range(7):
            defect=area*(g[k:]@X[degree:degree+k-7:-1])
            if k==0:
                defect+=T*E*Y[-1]
            local+=h*np.linalg.norm(defect)/(degree+k+1)
    diff=-1.
    if compare:
        init=np.zeros(len(E),complex)
        init[j]=1.
        sol=solve_ivp(lambda s,z:1j*(T*E*z+140*area*(s*(1-s))**3*(vr@z)),
                      [0,1],init,method="DOP853",atol=1.e-14,rtol=2.e-12)
        diff=np.linalg.norm(sol.y[:,-1]-y)
        assert sol.success and diff<2.e-10
    normerr=abs(np.linalg.norm(y)-1)
    meta=dict(cut=cut,T=T,area=area,dim=len(E),steps=nsteps,degree=degree,
              leakage=leak,defect=local,normerr=normerr,dopdiff=diff)
    print(*meta.values(),flush=True)
    assert normerr<local+1.e-11 and local<2.e-9
    amps=[dict(cut=cut,T=T,area=area,x=x,b=b,c=c,re=y[l].real,im=y[l].imag)
          for (x,b,c),l in ids.items()]
    return meta,amps

def record(name,rows):
    if '--write' in sys.argv:
        with (root/name).open('w') as f:
            wr=csv.DictWriter(f,rows[0],lineterminator='\n')
            wr.writeheader()
            wr.writerows(rows)
    with (root/name).open() as f:
        for new,old in zip(rows,csv.DictReader(f),strict=True):
            for k in new:
                if isinstance(new[k],str):
                    assert old[k]==new[k]
                    continue
                assert abs(float(old[k])-new[k])<3.e-10,(name,k,new[k],old[k])
    print(len(rows),name,'matched')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    report,results=[],[]
    for K in [24,32,40]:
        data=build(K,True)
        for length in [.15,.30]:
            for theta in [.005,.015,.030]:
                row,z=evolve(data,length,theta,compare=K==24)
                report.append(row)
                results.extend(z)
    record("residual.csv",report)
    record("amplitude.csv",results)
