"""Charged bath with dissipation proportional to the chemical affinity."""
from math import exp, log, sqrt, pi
import onsager_check
import numpy as np
from scipy.integrate import solve_ivp
from refit import History, read, hubble, histories, MPL, HC, PIVOT, TARGET
from scipy.optimize import brentq
from hierarchy import density
from exit_test import NU, joint
from persistence import G


def solve(B,tp,t0,length=None):
    z0,u0,w0,A0=B.state(tp)
    H0=hubble(z0,u0,w0)
    Q0=B.g/(3*H0)
    def rhs(N,y):
        z,u,lw,t,S=y
        H=hubble(z,u,w0*exp(lw))
        w=w0*exp(lw)
        Q=Q0*exp(.5*lw)*G(t)/G(t0)
        x=sqrt(3*Q)*u/(2*sqrt(w))
        h=((1+2*t)*x-3*t)/(1-t)
        return (-B.m*u/H,B.m*z/H-3*u-2*sqrt(3*Q*w)*h,4*(x*h-1),
                6*t*(1+2*t)/(1-t)*h*(1-x),3*h*h)
    def end(N,y):
        return y[0]**2-2*y[1]**2-2*w0*exp(y[2])
    def turn(N,y):
        return y[1]
    end.direction=-1
    turn.direction=-1
    turn.terminal=True
    sol=solve_ivp(rhs,(0.,500.),(z0,u0,0.,t0,0.),method='DOP853',events=(end,turn),
                  dense_output=True,max_step=.05,rtol=2.e-11,atol=1.e-14)
    assert sol.status==1 and all(len(e)==1 for e in sol.t_events)
    N,zero=[e[0] for e in sol.t_events]
    z,u,lw,t,S=sol.y_events[0][0]
    assert np.all((sol.y[3]>0)&(sol.y[3]<1)) and np.all(np.diff(sol.y[4])>=-1.e-10)
    entropy=3*sol.t+.75*(sol.y[2]-np.log((1+2*sol.y[3])/(1+2*t0)))
    assert np.max(np.abs(sol.y[4]-entropy))<1.e-8
    scalar=.5*(z*z+u*u)
    delta=NU*w0*exp(lw)/scalar
    _,_,wc,Ac=B.state(B.cut)
    shift=Ac-A0-N+.25*log(wc/scalar)
    check=onsager_check.check(B,tp,t0)
    for label,value in [('N_end',N),('N_zero',zero),('t_end',t),
                        ('t_zero',sol.y[3,-1]),('entropy_zero',sol.y[4,-1])]:
        assert abs(check[label]/value-1)<1.e-7
    if length is not None:
        assert tp==0
        def details(state):
            zp,up,lp,cp,_=state
            wp=w0*exp(lp)
            Hp=hubble(zp,up,wp)
            Qp=Q0*exp(.5*lp)*G(cp)/G(t0)
            # At fixed C=1000, determine temperature and the surface gravity.
            TL=(4*wp*ell**2*density(cp)/1000.)**.25/pi
            return Hp,Qp,TL
        ell=length*MPL/HC
        logk=B.logk(length,PIVOT)-shift
        def horizon(y):
            return A0+y+log(details(sol.sol(y))[0])-logk
        assert horizon(0)<0<horizon(N)
        at=brentq(horizon,0,N)
        Hp,Qp,TL=details(sol.sol(at))
        T0=details(sol.sol(0))[2]
        F0=sqrt(1500*t0/(Q0*(1+2*t0)))/(1-t0)
        vals=np.array([details(v) for v in sol.y.T])
        assert abs(horizon(at))<1e-8
        assert F0>10
        beta=w0*exp(lw)/(scalar+w0*exp(lw))
        bounds=joint(beta,t)
        gain=.25*log(bounds['joint_visible']/(1-beta))
        at_joint=brentq(lambda y:horizon(y)-gain,0,N)
        Hj,_,Tj=details(sol.sol(at_joint))
        assert at_joint>=at and abs(horizon(at_joint)-gain)<1e-8
        bounds.update(joint_remaining=N-at_joint,joint_X_pivot=Tj/Hj)
        return dict(case=B.row['case'],stretch=B.row.get('stretch',1),g=B.g,
                    L_m=length,N_end=N,N_pivot=at,remaining=N-at,H_pivot=Hp,
                    K=B.K(length)*exp(2*shift),delta_exit=delta,X_pivot=TL/Hp,
                    Q_pivot=Qp,alpha_max=max(vals[:,0]/(2*pi*vals[:,2])),
                    F_over_kappa_initial=F0,kappa_max_ratio=max(vals[:,2])/T0,
                    r_reference=2*(Hp/ell)**2/(pi*pi*TARGET),t_turn=sol.y[3,-1]) | bounds
    return dict(g=B.g,initial_t=t0,remaining=N,N_turn=zero,
                t_end=t,t_turn=sol.y[3,-1],entropy_log_end=S,
                entropy_log_turn=sol.y[4,-1],delta_exit=delta,new_k_mpc=.05*exp(shift))


def run():
    data=[]
    for row in read('match'):
        if row['case']!='0-16384' or row['m']!=.02 or row['n']!=7:
            continue
        B=History(row)
        for c in read('calibration'):
            if c['start']!=5 or any(c[k]!=row[k] for k in ('case','m','g','n')):
                continue
            tp=B.clock(B.logk(c['L_m']),1.)
            r=solve(B,tp,1/9)
            data.append(dict(thermal=int(c['thermal']))|r)
    return data


def remap():
    outputs=[]
    old=list(read('calibration'))
    for B in histories():
        if 'stretch' in B.row:
            length=next(r['L_m'] for r in read('joint') if all(r[k]==B.row[k] for k in ('case','stretch','g')))
        else:
            length=next(r['L_m'] for r in old if r['thermal']==0 and r['start']==5
                        and all(r[k]==B.row[k] for k in ('case','g','n')))
        outputs.append(solve(B,0,1/9,length))
    return outputs


def vary(reference):
    """Vary the initial charge, adjusting F to keep the same Q at the match."""
    outputs=[]
    for B,row in zip(histories(),reference,strict=True):
        assert B.row['case']==row['case'] and B.g==row['g']
        assert B.row.get('stretch',1)==row['stretch']
        if B.g!=.30:
            continue
        last=row
        for q in (.35,.375,.4,.45,.5,.55,.6):
            result=solve(B,0,q*q,row['L_m'])
            # F at fixed initial H, Q, w and C scales as q/(1+2q^2)^(3/4).
            ratio=sqrt(G(q*q)/G(1/9))
            direct=(result['F_over_kappa_initial']/row['F_over_kappa_initial']
                    *(density(q*q)/density(1/9))**.25)
            assert abs(ratio-direct)<1e-11
            assert result['joint_delta_floor']<last['joint_delta_floor']
            assert result['joint_X_pivot']<last['joint_X_pivot']
            assert result['F_over_kappa_initial']>12 and result['kappa_max_ratio']<1.2
            outputs.append(dict(q_initial=q,F_relative=ratio)|result)
            last=result
    return outputs
