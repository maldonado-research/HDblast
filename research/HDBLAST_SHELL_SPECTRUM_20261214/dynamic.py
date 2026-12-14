"""Scalar descent with the same finite channel and an optional local radiation fluid."""
import csv
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from math import sqrt,exp,pi,log
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

HERE=Path(__file__).resolve().parent
def load(name):
    spec=spec_from_file_location(name,HERE/(name+'.py'))
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

c=load('cosmology')
line=load('afterturn').archive()

def gamma(p,g):
    x=min(max((p-line.D)/line.W,0.),1.)
    return g*x*x*(3-2*x)

def track(case,m,g=0.,fine=False,R=-.3):
    pre,drive=line.pulse(case,fine)
    cutoff=pre[7,-1]
    y=np.r_[pre[:,-1],0.]
    y[7]=line.inputs[case]['incident'][-1][0]
    grids=(pre[7],np.linspace(cutoff,.05,2001 if fine else 1001),np.linspace(.05,2.,4001 if fine else 2001))
    steps=(cutoff/160,.00025,.024)
    old=[None]*3
    turns=[]
    errs=[]
    # Solve on pieces of the conformal clock so every echo boundary is a step boundary.
    for k in range(25):
        waves=[]
        for i,(nodes,step) in enumerate(zip(grids,steps)):
            hit=False
            if k==0 and i==0:
                states=pre
            else:
                def rate(x,st):
                    alpha=exp(st[0])
                    q=line.rhs(st[:9],m,back=R*float(old[i](x)) if k else 0.)
                    out=[v*alpha for v in q[:7]]+[alpha,q[-1]*alpha]
                    damp=gamma(st[2],g)*st[3]
                    out[3]-=alpha*damp
                    out[4]+=alpha*damp*st[3]
                    out.append(alpha*(damp*st[3]-4*st[1]*st[9]))
                    return out
                def crossing(x,st):return st[1]
                def change(x,st):return st[0]-(4 if fine else 3.5)
                change.terminal=True
                sol=solve_ivp(rate,(nodes[0],nodes[-1]),y,method='DOP853',
                              dense_output=True,events=(crossing,change),rtol=2e-12 if fine else 2e-10,
                              atol=2e-15 if fine else 2e-13,max_step=step/(2 if fine else 1))
                assert sol.success
                y=sol.y[:,-1]
                if sol.status:
                    hit=True
                    nodes=np.append(nodes[nodes<sol.t[-1]-1e-10],sol.t[-1])
                states=sol.sol(nodes)
                turns.extend(sol.y_events[0])
                assert len(turns)<=1
                assert line.a0**2*exp(2*y[0])>=y[5] or y[1]>=0
            fn,_,res,_,_=line.record(nodes,states[:9],m,drive if not k and not i else 0.,
                                                old[i],R if k else 0.)
            # line.record differentiates the outgoing signal before the extra drag.
            if g and (k or i):
                fn=CubicHermiteSpline(nodes,fn(nodes),fn(nodes,1)-np.exp(2*states[0])*states[3]*np.array([gamma(p,g) for p in states[2]]))
            errs.append(res)
            waves.append(fn)
            if hit:
                assert len(turns)==1 and k>0
                return finish(case,m,g,R,fine,k,old[2],nodes[-1],y,turns[0],max(errs))
        old=waves
    raise AssertionError

def finish(case,m,g,R,fine,k,old,x,y,bounce,err):
    # Now use proper time with the positive gravity constraint and d=M/a^4.
    # The remaining conformal advance never reaches another echo on this sample.
    assert .05<x<2
    n,H,p,u,r,M,E,t,G,fluid=y
    def rhs(t,q,raw=False):
        n,p,u,r,d,x,fluid=q
        w=exp(-n)
        e0,der=line.potential(p,m)
        e=e0+.5*u*u+r+fluid
        L=(w/line.a0)**2
        H=sqrt(e*(2+e)+d-L)
        assert .05<=x<=2
        back=R*float(old(x))
        h=w**3*(u-2*back*w)
        b=line.port(p)
        out=(b*u)**2
        if raw:return H,e,H*H+L-2*d-(1+e)*(3*u*u+4*(r+fluid))-out
        friction=gamma(p,g)
        return H,u,-(3*H+friction+b*b)*u-der-h,-4*H*r+h*u,-4*H*d+2*(1+e-H)*out,w,-4*H*fluid+friction*u*u
    def end(t,q):return rhs(t,q,True)[2]
    end.direction=-1
    end.terminal=True
    q=[n,p,u,r-fluid,M*(exp(-n)/line.a0)**4,x,fluid]
    assert end(t,q)>0
    kw=dict(method='DOP853',rtol=1e-11 if fine else 1e-9,atol=[1e-14,1e-14,1e-14,1.e-190,1.e-150,1.e-14,1.e-22],max_step=.45 if fine else .9)
    sol=solve_ivp(rhs,(t,3000),q,events=end,dense_output=True,**kw)
    assert sol.status==1
    n,p,u,r,d,f,fluid=sol.y[:,-1]
    assert x<f<2
    t=sol.t[-1]
    H,e,acc=rhs(t,sol.y[:,-1],True)
    row=dict(case=case,m=m,g=g,bounce=bounce[7],N=n-bounce[0],end=t,radius=line.a0*exp(n),energy=e,r_frac=r/e,bulk=d/(2*e),fluid_frac=fluid/e,s=2*k+f)
    assert err<1.e-10 and abs(acc)<1e-12 and min(r,e,d)>0
    if g:
        # A radiation-like fluid requires an additional thermalization assumption.
        early=sol.sol
        left=sol.t[0]
        sol=solve_ivp(rhs,(t,t+30/g),sol.y[:,-1],dense_output=True,**kw)
        assert sol.success
        n,p,u,r,d,f,fluid=sol.y[:,-1]
        H,e,acc=rhs(sol.t[-1],sol.y[:,-1],True)
        assert x<f<2
        L=1e-8
        dof=106.75
        T=(6*c.MPL**2*(c.HC/L)**2*fluid*30/(pi*pi*dof))**.25
        rh=c.hot(.01,T,dof)[0]
        margin=n+log(line.a0*L/rh)
        K=.01*exp(-2*margin)
        n25,_,_,_,_,_,f25=sol.sol(t+25/g)
        drift=4*(n-n25)+log(fluid/f25)
        assert abs(drift)<2e-8 and fluid/e>.99999999 and d/(2*e)<1e-12
        warm=dict(case=case,m=m,g=g,late_time=sol.t[-1],late_fluid=fluid/e,late_dark=d/(2*e),
                  T_GeV=T,margin=margin,implied_K=K)
        pivots=[]
        if m==.03:
            # Compare a cold vacuum estimate at two lengths. No bath fluctuations here.
            from scipy.optimize import brentq
            for length in (L,L*exp(-2*margin)):
                curv=K*L/length
                index=.05*c.radius(curv)/c.MPC
                def horizon(tau):
                    state=early(tau)
                    return line.a0*exp(state[0])*rhs(tau,state,True)[0]-index
                tau=brentq(horizon,left,t)
                state=early(tau)
                Hstar,_,_=rhs(tau,state,True)
                speed=state[2]
                A=Hstar**4*(c.HC/length)**2/(24*pi*pi*c.MPL**2*speed**2)
                pivots.append(dict(case=case,m=m,g=g,length_m=length,K=curv,kR=index,
                    remaining=row['N']+bounce[0]-state[0],H=Hstar,u=speed,
                    damping_ratio=g/(3*Hstar),vacuum_proxy=A))
        return row,warm,pivots
    return row,None,[]

def close(a,b):
    assert a.keys()==b.keys()
    for key,v in a.items():
        if isinstance(v,str):
            assert v==b[key]
        else:
            assert np.isclose(float(v),float(b[key]),rtol=2.e-6,atol=0),(key,v,b[key])

def run(write):
    if not __debug__:
        raise SystemExit("Enable assertions")
    growth,heating,pivots=[],[],[]
    for case in ['0-16384','1-16384']:
        for m,g in [(.05,0.),(.03,0.),(.02,0.),(.05,.01),(.03,.01)]:
            coarse=track(case,m,g)
            row,warm,pairs=track(case,m,g,True)
            close(row,coarse[0])
            assert row['N']>14 and row['r_frac']<1e-16
            growth.append(row)
            if g:
                close(warm,coarse[1])
                assert (warm['margin']>0)==(m==.03)
                heating.append(warm)
                for a,b in zip(pairs,coarse[2],strict=True):
                    close(a,b)
                    assert a['vacuum_proxy']<1e-40
                    pivots.append(a)
            print(case,m,g,'N',row['N'],flush=True)
    for name,rows in [('growth',growth),('heating',heating),('pivot',pivots)]:
        path=HERE/(name+'.csv')
        if write:
            with path.open('w') as f:
                writer=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)
        with path.open() as f:
            for row,earlier in zip(rows,csv.DictReader(f),strict=True):
                close(row,earlier)
        print('Checked',name,len(rows),flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    run(parser.parse_args().write)
