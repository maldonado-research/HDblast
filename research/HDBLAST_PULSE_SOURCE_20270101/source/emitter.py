"""A regular core, static emitter, passive receiver and finite pulse. SciPy."""
import argparse
import csv
from math import exp, log, sqrt, tanh, sin, pi, isclose
from pathlib import Path
from scipy.integrate import solve_ivp

E, W, EDGE, F = 1.8, .8, .02, .03
GAMMA = .05
BASE = (.039, .96, 10.)
ROOT = Path(__file__).resolve().parent


def power(m, w, frac):
    a = sqrt(1+E*E)
    d = sqrt(a*a-m/E**2)
    cap = 2*E*d*d*(a-d)*(4*d-2*a+1/a)
    pulse = sin(.5*pi*max(0.,min(1.,w/EDGE,(W-w)/EDGE)))**2
    return cap*frac*pulse, d


def run(params=BASE, refine=False, direct=True, regress=False, coherence=1.):
    assert 0 <= coherence <= 1
    D, frac, gamma = params
    def state(y):
        t,N,h,x,v,r,m,w,tau = y
        z = .5*exp(-N)
        b = tanh(x/F)
        rho = .5*v*v + D*b*b + r
        energy = 2*rho+rho*rho+m*z**4
        H = sqrt(energy-z*z) if direct else h
        q = 1+rho+H
        P, d = power(m,w,frac)
        speed = z/q
        L = sqrt(P*z**5/(2*q*q))
        hdot = z*z - 2*m*z**4 - (1+rho)*(3*v*v+4*r) - L*L
        rhs = (1, H, hdot, v, 2*coherence*sqrt(gamma)*L-(3*H+GAMMA+gamma)*v-2*D*b*(1-b*b)/F,
               (L-coherence*sqrt(gamma)*v)**2+(GAMMA+(1-coherence**2)*gamma)*v*v-4*H*r, -P*speed, speed, d*speed)
        return rhs, (t,N,H,x,v,r,m,w,tau,H*H+hdot,2*r/energy,z*z/H**2,energy)
    def acceleration(_,y): return state(y)[1][9]
    def turn(_,y): return y[4]
    def high(_,y): return state(y)[1][10]-.99
    def stop(_,y): return y[2]-.01
    stop.terminal=True
    def retarded(_,y):
        dy, _ = state(y)
        return [a/dy[7] for a in dy]
    def time(_,y): return state(y)[0]
    y = [0.,0.,.5,0.,0.,0.,8.,0.,0.]
    settings = dict(method='DOP853' if direct else 'RK45',
                    rtol=2e-12 if refine else 2e-10,
                    atol=1e-15 if refine else 1e-13)
    out = {}
    crosses = []
    residual = 0.
    for end in (EDGE,W-EDGE,W,300.):
        on = end <= W
        if on and direct:
            func,begin,limit,step = retarded,y[7],end,.006
            terminate = ()
        elif on:
            def edge(_,y): return y[7]-end
            edge.terminal = True
            func,begin,limit,step = time,y[0],8.,.01
            terminate = (edge,stop)
        else:
            func,begin,limit,step = time,y[0],end,.15
            terminate = (stop,) if regress else ()
        sol=solve_ivp(func,(begin,limit),y,events=(acceleration,turn,high,*terminate),
                      max_step=step/(2 if refine else 1),**settings)
        assert sol.success, sol.message
        assert sol.y[6].min()>0 and sol.y[5].min()>=-1e-16
        for z in sol.y.T:
            data=state(z)[1]
            residual=max(residual, abs(z[2]*z[2]+.25*exp(-2*z[1])-data[-1]))
        y=sol.y[:,-1]
        if regress and y[2]<=.01001:
            return {'slow':state(y)[1]},residual
        if on: assert abs(y[7]-end)<1e-10
        for i,label in enumerate(('acc','turn','rad')):
            for point in sol.y_events[i]:
                if point[0]<1e-9: continue
                data=state(point)[1]
                if label=='acc':
                    crosses.append(data)
                elif label=='turn' and 'turn' not in out:
                    out['turn']=data
                elif label=='rad':
                    out['rad']=data
        if end==W:out['off']=state(y)[1]
    out['cut']=state(y)[1]
    # Identify the longest continuous accelerating interval. Acceleration
    # starts negative and can change sign repeatedly near or after exit.
    assert len(crosses)>=2
    candidates = list(zip(crosses[::2],crosses[1::2]))
    out['start'],out['exit']=max(candidates,key=lambda p:p[1][1]-p[0][1])
    assert out['cut'][9]<0 and out['cut'][10]>.9999
    return dict(sorted(out.items(),key=lambda item:item[1][0])),residual


def check(write):
    # Source bound uses the maximum w-duration for a wall pulse of length .05.
    assert 8*exp(-79/15*.025)>7 and 15/79*log(8/.54658)>.509
    assert power(8.,0.,.96)[0]==power(1.,W,.96)[0]==0.
    fields='event t N H phi v r m w tau acc share K E'.split()
    fine, error=run(refine=True)
    alt, delta=run(refine=True,direct=False)
    assert fine.keys()==alt.keys()
    assert error<1e-10 and delta<1e-10
    assert 63.7 < fine['exit'][1]-fine['start'][1] < 63.701
    assert .9336 < fine['off'][6] < .9337 and fine['off'][6]==fine['cut'][6]
    for k,y in fine.items():
        print(k, ' '.join(f'{a:.10g}' for a in y))
    print('residuals',error,delta)
    for k in fine:
        for i in (0,1,2,3,4,5,6,7,8,10,11):
            assert isclose(alt[k][i],fine[k][i],rel_tol=1e-5,abs_tol=2e-7), (k,i,alt[k][i],fine[k][i])
    path=ROOT/'events.csv'
    if write:
        with path.open('w', newline='') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(fields)
            for k,row in fine.items():
                writer.writerow([k,*row])
    with path.open(newline='') as f:
        reader=csv.reader(f)
        assert next(reader)==fields
        for row,(k,z) in zip(reader,fine.items(),strict=True):
            assert k==row[0]
            for x,n in zip(row[1:],z,strict=True):
                assert isclose(float(x),n,rel_tol=2e-7,abs_tol=1e-10)
    print('accelerating e-folds',fine['exit'][1]-fine['start'][1])
    for depth,target in zip((.04,.041,.042),(33.7043,14.6054,4.0555)):
        p = depth,.96,10.
        z,_=run(p)
        gain = z['exit'][1]-z['start'][1]
        assert abs(gain-target)<.001
        print(p,gain)
    for p in [(.039,0.,10.),(.039,.96,0.),(.044,.96,10.)]:
        z,_=run(p,direct=False,regress=True)
        assert z['slow'][0]<2.52 and z['slow'][9]<0
        print(p,'H=.01',z['slow'][0])
    for eta,target in zip((.999,.998,.99,.98,.95),(61.4118,59.1889,43.5845,28.7707,5.6211)):
        z,_=run(coherence=eta)
        gain=z['exit'][1]-z['start'][1]
        assert abs(gain-target)<.001 and abs(z['off'][6]-fine['off'][6])<1e-9
        print('coherence',eta,gain)
    print('Source comparisons passed')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    check(parser.parse_args().write)
