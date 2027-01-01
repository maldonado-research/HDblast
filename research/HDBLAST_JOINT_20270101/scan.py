"""Search fixed filter and drag settings using local wall dynamics."""
import csv
import sys
from math import exp, sqrt, pi, tanh, isclose
from pathlib import Path
from scipy.integrate import solve_ivp
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from drive import source, E, CORE, EDGE, STOP, WIDTH, DEPTH, TAU, DRAG
from screen import rates, ELL, G, TEMP

HA=.12886
HC=.01


def run(d,g,thermal,independent=False):
    assert d>0 and g>0
    sqrt_g=sqrt(g)
    def state(y):
        n,H,w,m,field,v,r,B,U,f,p=y[:11]
        z=.5*exp(-n)
        u=tanh(field/WIDTH)
        e=.5*(v*v+d*(p*p+f*f)+TAU*B*B/g)+DEPTH*u*u
        rho=e+r
        S=1+rho
        if not independent:
            U+=E*E*(CORE*CORE-m*m)*z**4
            H=sqrt(rho*(2+rho)+U-z*z)
        mass,dm,l=source(w,m,z,S+H,not independent)
        I=l*l
        O=(p-l)**2
        Q=(f-B/sqrt_g)**2+DRAG*v*v
        J,P=thermal(d,r)
        dilution=3*(v*v+d*p*p)+4*r
        delta=H*dilution
        force=2*sqrt_g*f-g*v-B
        dh=z*z-2*U-S*dilution-I-O-P
        if independent:
            du=2*S*(O+J-I)-2*H*(I+O+P)-4*H*U
        else:
            du=2*((S-H)*O+S*J-H*P)-4*H*y[8]
        rhs=(H,dh if independent else 0.,z/(S+H),dm,v,
             B-(3*H+DRAG)*v-2*DEPTH*u*(1-u*u)/WIDTH,
             Q-4*H*r-J,force/TAU,du,(p-f)/d,(2*l-p-f)/d-3*H*p,
             I,O,J,Q,delta,3*H*d*p*p,f*f)
        return rhs,H**2+dh,U,rho,e,mass
    def accel(t,y): return state(y)[1]
    def end(t,y): return state(y)[0][0]-HC
    def mark(t,y): return state(y)[0][0]-HA
    def cap(t,y): return 98-y[0]
    end.terminal=cap.terminal=True
    end.direction=mark.direction=-1
    t=0.
    y=np.zeros(18)
    y[1]=.5
    if independent:
        y[3],y[8]=8.,.5
    else:
        y[3]=sqrt(CORE*CORE-8/E**2)
    ac=[]
    marks=[]
    assert accel(t,y)<0
    maxerr=0.
    for edge in (EDGE,STOP-EDGE,STOP,None):
        def seam(t,y): return y[2]-edge
        seam.terminal=True
        events=[accel,mark,end,cap]
        if edge: events.append(seam)
        result=solve_ivp(lambda t,y:state(y)[0],(t,430.),y,
                         method='Radau' if independent else 'LSODA',
                         events=events,rtol=1e-10 if independent else 3e-12,
                         atol=2e-14 if independent else 2e-15,
                         max_step=.005 if edge else (.14 if independent else .05))
        assert result.success and not len(result.t_events[3])
        ac.extend(result.y_events[0])
        marks.extend(result.y_events[1])
        for point in result.y.T:
            n,_,_,_,_,_,r,_,_,f,p=point[:11]
            i,o,j,h,loss,friction,forward=point[11:]
            rhs,_,U,rho,e,mass=state(point)
            H=rhs[0]
            assert r>=-2.e-12 and U>=-2.e-12 and H>0 and mass>0
            maxerr=max(maxerr,abs(H*H+.25*exp(-2*n)-rho*(2+rho)-U),
                       abs(rho+loss+o+j-i),abs(.5*d*(p*p+f*f)+o+friction+forward-i))
        t,y=result.t[-1],result.y[:,-1]
        if edge:
            assert abs(y[2]-edge)<1.e-10
        else:
            assert len(result.t_events[2])==1
    assert maxerr<2.e-10 and len(ac)%2==0 and len(marks)>0
    gain=max(b[0]-a[0] for a,b in zip(ac[::2],ac[1::2]))
    early=marks[-1]
    assert early[0]>ac[-1][0]
    U_a,_,e_a=state(early)[2:5]
    W=exp(4*(y[0]-early[0]))*y[6]/early[6]
    share=2*y[6]/(HC**2+.25*exp(-2*y[0]))
    # Conditional geometry checks at fixed ell, no refit of the fluctuation spectrum.
    R0=(2*exp(y[0])*TEMP*y[6]**.25*(G*11/43)**(1/3)
        *1.973269804e-16/3.0856775814913673e22/(2.72548*8.617333262e-14))
    curvature=(299792.458/70/R0)**2
    chi=.20*R0/(2*ELL**(2/3))
    return dict(d=d,gamma=g,gain=gain,W=W,share=share,K=curvature,chi=chi,
                reflection=y[12]/y[11],through=y[17]/y[11],cut_t=t,cut_N=y[0],
                cut_r=y[6],mark_R=2*exp(early[0]),mark_r=early[6],mark_U=U_a,
                mark_e=e_a,incident=y[11],heat=y[14],thermal=y[13])


def passes(row):
    return (row['gain']>60 and row['W']>.99 and row['share']>.99
            and row['K']<.001 and row['chi']<1)


def compare(a,b):
    for key in a:
        assert isclose(float(a[key]),float(b[key]),rel_tol=2e-6,abs_tol=2e-11),(key,a[key],b[key])


def check(write):
    hot=rates(True)
    other=rates(False)
    rows=[]
    settings=[(d,12) for d in [.02,.025,.03,.034,.0345,.035,.0355,.036,.0365,.037,.04,.05]]
    settings.extend((.035,g) for g in [10,11,11.9,11.95,12.05,12.1,13])
    for d,g in settings:
        row=run(d,g,hot)
        if (d,g) in [(.035,12),(.02,12),(.05,12)]:
            compare(row,run(d,g,other,True))
        if (d,g)==(.035,12):
            assert row['mark_U']<4.5e-7 and row['mark_e']<1e-9
            assert row['mark_R']>1e26 and .00826<row['mark_r']<.00827
            assert passes(row) and .0025<row['reflection']<.0026
        row['all_five']=int(passes(row))
        rows.append(row)
        print(*(row[k] for k in ('d','gamma','gain','W','share','K','chi','all_five')),flush=True)
    path=HERE/'scan.csv'
    if write:
        with path.open('w',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open(newline='') as stream:
        for row,saved in zip(rows,csv.DictReader(stream),strict=True):
            compare(row,saved)


if __name__=='__main__':
    if not __debug__:
        sys.exit('Enable assertions')
    check('--write' in sys.argv)
