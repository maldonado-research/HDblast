"""Replay the reflected-pair decomposition on the archived cold trajectories."""
from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import cumulative_trapezoid

ROOT=Path(__file__).resolve().parent
DATA=json.loads((ROOT/'base/base/input.json').read_text())
MASS=DATA['mu']
PREF=.303**2/(2*np.pi**3)
TIMES=[470400,525600]


def replay(path,labels,same,stride):
    use=path[(path[:,0]>=384000)&(path[:,0]<=max(TIMES))][::stride]
    v=dict(zip(labels,use.T,strict=True))
    s,a,w,y=(v[k] for k in ['s','alpha','y3','y12'])
    if not (np.all(y>0) and np.all(np.diff(a)<=0)):
        raise ArithmeticError('short field sign or contraction')
    # Exact potential identity for the modes retained in these runs.
    scale=path[0,labels.index('a')]*DATA['rate']
    A=v['x12']*scale/12
    B=v['x3']*scale/3
    h=s[1]-s[0]
    if not np.all(np.diff(s)==h) or not set(TIMES)<=set(s):
        raise ArithmeticError("sample clocks")
    i,j=np.tril_indices(len(s),-1)
    dA=A[i]-A[j]
    dB=B[i]-B[j]
    if not np.all(dA>0):
        raise ArithmeticError('short impulse')
    m=MASS*a
    mass=m[i]**2
    opposite=(w[i]*w[j]<0)
    dt=h/a[j]
    dt[j==0]*=.5
    # Current of a cold cohort is zero at birth, hence no diagonal terms.
    even=np.zeros_like(s)
    odd=np.zeros_like(s)
    cost=np.zeros_like(s)
    allowance=np.zeros_like(s)
    t,r=roots_legendre(24)
    for x,weight in zip((1+t)/2,r/2):
        beta=np.sqrt(11)*x**5
        l=np.sqrt(2*(x if same else 1-x))
        b=beta*y
        z=l*w
        # The smaller source histories are negligible in this replay.
        if np.pi*min(m)**2>90*max(abs(b)+abs(z)):
            continue
        P=beta*dA
        Z=l*dB
        for c in np.cos(np.pi*(np.arange(4)+.5)/8):
            mult=weight*l/4
            v2=b*b+z*z
            cross=2*c*b*z
            plus,minus=v2+cross,v2-cross
            qplus=PREF*np.exp(-np.pi*m*m/np.sqrt(plus))
            qminus=PREF*np.exp(-np.pi*m*m/np.sqrt(minus))
            cost+=mult*m*.5*(qplus*(z+b*c)+qminus*(z-b*c))
            qe=.5*(qplus*plus+qminus*minus)
            qo=.5*(qplus*plus-qminus*minus)
            norm=P*P+Z*Z+mass
            mix=2*P*Z*c
            up=(Z+P*c)/np.sqrt(norm+mix)
            down=(Z-P*c)/np.sqrt(norm-mix)
            amp=mult*dt*.5
            even+=np.bincount(i,amp*qe[j]*(up+down),minlength=len(s))
            odd+=np.bincount(i,amp*qo[j]*(up-down),minlength=len(s))
            allowance+=np.bincount(i,mult*dt*c*abs(qo[j])*opposite,minlength=len(s))
    powers=np.vstack([w*even,w*odd,w*cost,abs(w)*allowance,w*(even+odd+cost)/a])
    out=cumulative_trapezoid(powers,s,axis=1,initial=0)
    return out[:,np.searchsorted(s,TIMES)]


def main():
    paths=np.load(ROOT/'paths.npz')
    labels=paths['labels'].tolist()
    record=json.loads((ROOT/'results.json').read_text())
    print('case, stride, s, weighted even, weighted odd, weighted creation, allowance, ordinary work')
    for same in [True,False]:
        for p in [0,1]:
            key='main'+('same' if same else 'apart')+str(p)
            for stride in [2,1]:
                cols=replay(paths[key],labels,same,stride)
                for t,col in zip(TIMES,cols.T):
                    even,odd,cost,bound,work=col
                    ref=record[key]['checkpoints'][str(t)]['K3']
                    if not (even>0 and cost>0 and -odd<=bound and
                            ((bound>0 and odd<0 and work<0) if same else
                             (bound==0 and odd>0 and work>0))):
                        raise ArithmeticError('work signs or allowance')
                    if not abs(work/ref-1)<(.009 if stride==2 else .004):
                        raise ArithmeticError('independent replay mismatch')
                    print(key,stride,t,*['%.11g'%v for v in col],flush=True)


if __name__=='__main__':
    main()
