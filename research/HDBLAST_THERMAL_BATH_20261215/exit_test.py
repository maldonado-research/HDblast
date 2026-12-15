"""Entropy limits and the last time to redirect scalar heating."""
from math import exp, log, pi
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

GV = 106.75
GDEC = 10.75
CREF = GV/(45*pi*pi)
NU = (4/7)*GDEC*(GDEC/GV)**(1/3)


def entropy(C,t):
    gamma = (CREF/C)**0.25
    def margin(f):
        return gamma*f**.75 + (1-f)**.75 - (1+2*t)**(-.75)
    def growth(f):
        return (gamma*f**.75 + (1-f)**.75)**(-4/3)/(1+2*t)
    peak = CREF/(C+CREF)
    assert margin(peak) > 0
    limit = 1. if margin(1.)>=0 else brentq(margin, peak, 1., xtol=1e-15)
    assert margin(limit)>-1.e-9
    target = NU/(NU+.3)
    assert peak < target
    return dict(C=C,charge2=t,visible=limit,delta_neff_min=NU*(1-limit)/limit,
                growth_full=max(1.,growth(1.)),growth_point3=max(1.,growth(target)),
                dust_log_full=max(0.,log(growth(1.))))


def entropy_table():
    rows = [entropy(C,t) for C in (1.,10.,100.,1000.,1.e4,1.e6) for t in (0.,.25,.5,.9,1.)]
    assert all(r['delta_neff_min']>.8745 for r in rows if r['C']>=1000)
    return rows


def threshold(delta):
    return delta/(delta+NU)


def joint(beta,t,C=1000.,target=.2):
    """Redistribute scalar and bath at fixed total energy at the acceleration endpoint."""
    assert 0<beta<1 and 0<t<1 and C>0
    gamma=(CREF/C)**.25
    peak=CREF/(C+CREF)
    def capacity(f):
        return (1+2*t)*(gamma*f**.75+(1-f)**.75)**(4/3)
    def margin(f):
        return capacity(f)-beta
    tested=1-threshold(target)
    assert peak<min(tested,1-beta)
    f=1. if margin(1.)>=0 else brentq(margin,1-beta,1.,xtol=1e-15)
    out=NU*(1-f)/f
    # Check the original entropy inequality directly in neutrino units.
    ratio=out/NU
    diff=gamma+ratio**.75-(beta*(1+ratio)/(1+2*t))**.75
    assert diff>=-1.e-11 and (out==0 or abs(diff)<1.e-11)
    assert (out>target)==(margin(tested)<0)
    return dict(t_end=t,beta_end=beta,beta_max_point2=capacity(tested),joint_visible=f,
                joint_delta_floor=out,growth_point2=max(1.,beta/capacity(tested)))


def switch(B):
    """All prior radiation decouples, and all subsequent heat goes to the visible bath."""
    end,cut=B.end,B.cut
    z,u,w,A=B.state(cut)
    def fraction(t):
        zi,ui,wi,Ai=B.state(t)
        return (wi/w)*exp(4*(Ai-A))
    def neff(beta):
        return NU*beta/(1-beta)
    beta_end=fraction(end)
    results=[]
    for delta in (.05,.1,.2,.3,.5,1.):
        target=threshold(delta)
        assert fraction(0)<target<1
        t=brentq(lambda tt: fraction(tt)-target,0,cut,xtol=1.e-11)
        n=B.state(t)[3]-B.log_end
        assert abs(neff(fraction(t))-delta)<1.e-9
        # Integrate the visible source independently. Normalize at the cut.
        def rhs(time, y):
            z1,u1,w1,A1=B.state(time)
            return [B.g*u1*u1*exp(4*(A1-A))/w]
        check=solve_ivp(rhs,(t,cut),[0.],rtol=2e-9,atol=2e-13,method='DOP853',
                        max_step=min(1.5/B.m,(cut-t)/400))
        assert check.success and abs(check.y[0,-1]-(1-target))<2e-6,(n,check.y[0,-1],target)
        results.append(dict(g=B.g,delta=delta,beta=target,n=n,time=t,at_end=beta_end,
                            delta_at_end=neff(beta_end),K_factor=(1-target)**(-.5),
                            visible_integral=check.y[0,-1]))
    return results
