"""Scatterer timing experiment in the reconstructed SUPPLY metric. Requires NumPy and SciPy."""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from math import exp, sqrt

sys.path.insert(0,str(Path(__file__).resolve().parent))
from primal import Gap

if not __debug__:
    raise SystemExit("Keep assertions enabled")


def reference(gap, start, Q, end, steps):
    # Solve in radar coordinates, retaining the wall history and removing A,C.
    def rhs(t, state):
        d, u, theta, q = state
        row, rate = gap.data(start+t), gap.data(start+t, 1)
        R, S, a = row[0], 1.125+row[2], -1.125+2*row[2]+3*row[30]
        dS, da = rate[2], 2*rate[2]+3*rate[30]
        F, FT, Fd = a*d, da*d, a
        G = np.log(R)-S*d-S*(a+S)*d*d/2
        GT = rate[0]/R-dS*d-(dS*(a+2*S)+S*da)*d*d/2
        Gd = -S-S*(a+S)*d
        W = exp(2*(G-F))*q*q
        return [u, -(1-u*u)*(Fd+u*FT)+W*(Gd+u*GT), q,
                q*((1+u*u)*FT+2*u*Fd+(W-2)*GT-2*u*Gd)]
    initial = [0.,.5,0.,sqrt(Q)/gap.data(start)[0]]
    r=solve_ivp(rhs,(0.,end),initial,method='DOP853',dense_output=True,
                max_step=end/steps, rtol=5e-14, atol=2e-16)
    assert r.success
    return r.sol


def tracks(gap, R, Q, end, steps, short, change=0.):
    # v is wall time at reception. z increases into the gap on constant-v rays.
    start = gap.t_of_R(R).item()
    gamma0 = 1/sqrt(.75-Q)
    ell = R*sqrt(Q)*gamma0
    def rhs(v, state):
        z,p,theta = state
        t=start+v
        r = gap.wall(t)[0]-z
        D,B,gamma = gap.metric(t,z)
        omega = 0.
        angular = r/D
        if change:
            # A local conformal comparison, equal through first order on the wall.
            D0 = exp(gap.wall(t)[2])
            diff = gap.wall(t,1)[2]
            omega = change*(D0*z)**2/2
            wz = change*D0**2*z
            gamma += 4*omega*diff + B*wz/D
            angular -= r*r*wz/D
        W = exp(-2*omega)
        speed = ell*W/(r*r*p)
        return [(B-W*(1+ell*ell*W/r**2)/p**2)/(2*D),
                -p*(gamma+angular*speed**2), speed]
    track=solve_ivp(rhs,(0.,end),[0.,1.5*gamma0,0.],method='DOP853',dense_output=True,
                    max_step=end/steps,rtol=5e-14,atol=2e-16)
    assert track.success
    ref=reference(gap,start,Q,end,steps)
    for i in range(6):
        v=.048/2**i if short else end*(6-i)/6
        z,p,theta=track.sol(v)
        # Trace the ingoing light ray back to its wall emission. Step only
        # within the gap by choosing depth as the independent variable.
        def light(depth, state):
            D,B,_=gap.metric(start+state[0],depth)
            return [2*D/B]
        pulse=solve_ivp(light,(z,0.),[v],method='DOP853',max_step=z/4,rtol=5e-14,atol=2e-16)
        assert pulse.success
        w=pulse.y[0,-1]
        assert 0<w<v and p>0
        T=(v+w)/2
        h=(v-w)/2
        h0,_,theta0,_=ref(T)
        yield v,w,T,h,h0,theta,theta0


def rows(folder, radii, degree, steps, end, controls, case, short, massive):
    for tag in ('pilot','mesh'):
        gap=Gap(folder/(tag+'_'+case+'_gap.npz'),degree)
        if short:
            end=.048
        for R in radii:
            t=gap.t_of_R(R).item()
            wall=gap.data(t)
            ceiling, A, a=gap.reference(t)
            P=wall[29]
            L=(A-ceiling)/2
            E=(wall[35]+wall[36])/2-P
            C=2*E-1-wall[3]/R**4
            assert abs(2*L-(A-3*C+6*P-4))<1e-13
            changes = [-.6*L] if massive else ([0.,-L/2,-L] if controls else [0.])
            for delta in changes:
                first=tracks(gap,R,0.,end,steps,short,delta)
                second=tracks(gap,R,.5,end,steps,short,delta)
                for i,(x,y) in enumerate(zip(first,second,strict=True)):
                    v,w,T,h,h0,_,_=x
                    _,w2,T2,h2,h02,theta,th0=y
                    yield dict(grid=tag,R=R,comparison='massive' if massive else ['wave','zero','negative'][round(-2*delta/L)],
                               i=i,A=A+delta,C=C-delta,P=P,L=L+2*delta,
                               v=v,w=w,w2=w2,T=T,T2=T2,h=h,h0=h0,h2=h2,h02=h02,
                               theta=theta,th0=th0)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path)
    ap.add_argument('--radii',nargs='+',type=float,default=[4.,4.375,4.75])
    ap.add_argument('--short',action='store_true')
    ap.add_argument('--case',choices=['disabled','centered','offset'],default='centered')
    ap.add_argument('--end',type=float,default=.108)
    ap.add_argument('--degree',type=int,default=5)
    ap.add_argument('--steps',type=int,default=24)
    ap.add_argument('--massive',action='store_true')
    ap.add_argument('--controls',action='store_true')
    writer=None
    for row in rows(**vars(ap.parse_args())):
        if writer is None:
            writer=csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator='\n')
            writer.writeheader()
        writer.writerow(row)
