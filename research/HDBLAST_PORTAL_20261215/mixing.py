"""Uniform dissipation test for the split-mass, common-kinematics density matrix."""
import argparse
import csv
import importlib.util
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("flavor", HERE / "flavor.py")
f = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f)
N = 160
G = 5.1e-7
MU = .01
MASS = 1.2431333164088e12
MP = 2.435e18
NU = 4/7*10.75*(10.75/106.75)**(1/3)
Z = .001

def bounds(size,eta,spread):
    # Represent r=1+d using small offsets to retain the phase gaps.
    d=spread*(np.arange(size)/(size-1)-.5)
    r=1+d
    lo=1-spread/2
    u=np.sqrt(r)
    ratio=u[:,None]/u[None,:]
    gap=np.abs(d[:,None]-d[None,:])/eta
    np.fill_diagonal(gap,np.inf)
    inv=1/(lo*gap)
    rate=((1+spread/2)**2-1)/(2*lo**2)
    H=((r[:,None]+r[None,:])*inv).sum(axis=1)/(2*u)
    off=(np.outer(H,u)+np.outer(u,H)+ratio+ratio.T)*inv/2
    rows=(off*(1+ratio.T)).sum(axis=1)
    limit=max(1/r+rows)
    slope=2*rate*max(rows)
    pu2=sum(1/r+H**2)
    t=Z
    low=math.sqrt((1-.36*t*t)*(1-.04*t*t))*(1-.12*t*t)*(1-2*t/(1-.12*t*t))
    high=1+2*t
    constant=pu2*max(high-1,1-low)**2/(2*low)
    # Inspect the explicit matrix on a grid, including both cold rate extrema.
    J=np.outer(u,u)
    eye=np.eye(size)
    for w in np.linspace(0,1,9):
        A=d*(2+d)
        root=np.sqrt(1+A*(1-w))
        phase=A/(eta*(1+root))
        P=f.metric(phase,r)
        diff=P@J+J@P
        assert np.linalg.eigvalsh(P)[0]>0
        assert np.linalg.eigvalsh(P)[-1] <= limit*(1+1e-10)
        assert np.linalg.norm(P@u)**2 <= pu2*(1+1e-10)
        # Evaluate derivative using gap ratios, independently of the row envelope.
        dot=phase*A/(2*root*(1+root))
        gaps=phase[:,None]-phase[None,:]
        np.fill_diagonal(gaps,np.inf)
        di=-(dot[:,None]-dot[None,:])/gaps**2
        qdot=-((r[:,None]+r[None,:])*di).sum(axis=1)/(2*u)
        pprime=(np.outer(qdot,u)-np.outer(u,qdot))/(2*gaps)-P*((dot[:,None]-dot[None,:])/gaps)
        np.fill_diagonal(pprime,-(pprime.real*ratio.T).sum(axis=1))
        assert max(abs(np.linalg.eigvalsh(pprime)))<=slope*(1+1e-9)
        for K in (low,1.,high):
            diss=eye+.5*(K-1)*diff+(constant+slope*w)*K*J
            assert np.linalg.eigvalsh(diss)[0]>.499999
    return limit,slope,pu2,constant,limit+slope+constant

def cut(eta,spread):
    vals=np.array([bounds(j,eta,spread) for j in [53,54]])
    p,l,b,c,U=vals.max(axis=0)
    M=MU*MASS
    H=math.sqrt(math.pi**2*106.75/90*(1+.067454/NU))*(Z*M)**2/MP
    cp=eta*M/(2*H)
    kappa=math.sqrt(1-4*MU**2)
    cs=kappa*G*MASS/(2*H)
    beta=(G*MP/MASS)**2*24*math.pi**2/N
    assert cs>1 and cp>U and H/(G*MASS)*beta/kappa**2<1
    # Show G*/Y_c < 1e-200 using H >= Hmin and exp(-u) <= exp(-600).
    Hmin=math.pi*math.sqrt(106.75/90)*(Z*M)**2/MP
    s=1-1.5*Z
    xi=math.sqrt(1-s*s)
    v=s/Z
    assert v>600 and 1+4*Z+12*Z**2/xi<4 and 1/(-math.expm1(-.4))<4
    gain=(4*N/(2*math.pi**2)*(eta*M/Hmin)*2*4/(Z*xi**3)*30/(math.pi**2*106.75)*
          (4/3)*math.exp(-600)*sum(a/v**i for i,a in enumerate([1,4,12,24,24],1)))
    assert gain<1e-200
    js=2*(1+1e-200)/kappa/(cs-1)
    total=js+U*((1+2/kappa)*(1+1e-200)+js)/(cp-U)
    return [eta,spread,p,l,b,c,U,cp,js,total]

def main(write):
    rows=[cut(eta,spread) for eta in [1e-10,1e-8,1e-6,1e-4] for spread in [.0001,.01,.1]]
    path=HERE/'mixing.csv'
    fields='eta spread P_bound slope Pu_squared c W_bound decay_min scalar_area relative_growth'.split()
    if write:
        with path.open('w',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n')
            w.writerow(fields)
            for row in rows:
                w.writerow([format(v,'.13g') for v in row])
    with path.open() as fp:
        reader=csv.reader(fp)
        assert next(reader)==fields
        np.testing.assert_allclose(np.array(list(reader),float),rows,rtol=1e-10,atol=1e-16)
    print("Verified",len(rows),"mixed cases. Largest bound",max(row[-1] for row in rows))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
