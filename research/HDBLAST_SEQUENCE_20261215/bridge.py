"""Late conversion bounds with nonempty incoming modes and signed occupation changes."""
import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
PREV=HERE.parent/'HDBLAST_CROSSING_20261215'
N=160
G=5.1e-7
M=2.435e18
BNU=(4/7)*10.75*(10.75/106.75)**(1/3)
KEY=('case','stretch','drag','q0')


def require(cond,msg):
    if not cond:
        raise ValueError(msg)


def read(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def key(r):
    return tuple(r[k] for k in KEY)


def table():
    starts={key(r):r for r in read(PREV/'crossings.csv') if float(r['drag'])==.30}
    bounds=[r for r in read(HERE/'proof.csv') if r['trial']=='upper' and r['passages']=='64']
    require(len(bounds)==len(starts)==40,'64 passages')
    out=[]
    for r in bounds:
        star=starts[key(r)]
        w=float(star['hidden'])
        m=float(star['mass_GeV'])
        y65=math.sqrt(w*(1+BNU/float(r['flash_max'])))/float(r['a_max'])**2
        b=N/(24*math.pi**2)*(m/M)**2
        for q in (20,50,100):
            y=G*q
            require(y65>.00199>y, 'switch')
            d=float(r['flash_max'])*(1+y+y*y)
            h=d/(d+BNU)
            c=b/y**2
            for f in (0.,.1,.5,.9,1.):
                e=f*(1-h)
                rem=(1-f)*(1-h)
                minimum=rem+c/4*math.expm1((4/3)*math.log1p(3*e/c))
                # Direct integral of the field floor in the radiation trace.
                x=(1+3*e/c)**(1/3)
                total=1-h+(e+c/3)*(x-1)-c/12*(x**4-1)
                require(math.isclose(total,minimum,rel_tol=1e-11),'trace bound')
                cap=BNU*h/minimum
                need=(BNU+cap)/(BNU+.1)
                require(cap<.06746 and need<.9891, 'sufficient visible fraction')
                out.append(dict(zip(KEY,key(r)))|dict(start=q,scalar_min=f,
                    y65_min=y65,delta_switch_max=d,hidden_max=h,capacity=c,
                    radiation_min=minimum,delta_max=cap,sufficient_visible=need))
    return out


def simulate(r,phase,method,step):
    # Artificial, finite band of inherited states with f=0.9, containing
    # all initial nonhidden radiation. Normalize densities by y_i^2.
    h,c,q=r['hidden_max'],r['capacity'],r['start']
    e=r['scalar_min']*(1-h)
    gas=1-h-e
    top=.25*math.log1p(4*gas/(.9*c))
    # Evolve log(a^3 E), total a^4 y^2, and the total daughter ledger.
    def evolve(begin,end,z,f):
        def rhs(n,z):
            ell,T,R=z
            a=math.exp(n)
            D=math.exp(ell+n)
            tau=D/(q*c*a*a*math.sqrt(T))
            p=-math.expm1(-tau)
            change=p*(1-2*f)+2*phase*math.sqrt(f*(1-f)*p*(1-p))
            require(-f-1e-12<=change<=1-f+1e-12,'Pauli')
            source=c*a**4*change
            return [-source/D,D,source]
        run=solve_ivp(rhs,[begin,end],z,method=method,rtol=3.e-11,atol=3.e-13,
                      max_step=step)
        require(run.success and np.min(run.y[2])>=-1.e-8,'shell integration')
        closure=np.max(abs(run.y[1]-np.exp(run.y[0]+run.t)-run.y[2]-h))
        return run.y[:,-1],closure

    z,first=evolve(0.,top,[math.log(e),1.,gas],.9)
    # End with H/Gamma0 below 0.04 so the residual can be bounded.
    end=.5*math.log(q*400)
    require(top<end, 'band edge')
    state,last=evolve(top,end,z,0.)
    D=math.exp(state[0]+end)
    y=math.sqrt(state[1])*math.exp(-2*end)
    tau=D/(q*c*math.exp(2*end)*math.sqrt(state[1]))
    alpha=-math.expm1(-tau)/tau/(q*y)
    require(q*y<.04 and alpha>2 and D/(alpha-1)<1.e-8,'remaining integral')
    require(max(first,last)<1.e-8,'energy conservation')
    require(state[1]-h>=r['radiation_min'],'lower bound')
    require(z[2]<gas,'first band must return energy')
    return [math.exp(top),z[2],math.exp(z[0]),state[1]-h,BNU*h/(state[1]-h)]


def compare(name,rows,write):
    path=HERE/name
    if write:
        with path.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            for r in rows:
                writer.writerow({k:v if isinstance(v,str) else format(v,'.14g') for k,v in r.items()})
    for r,s in zip(rows,read(path),strict=True):
        require(list(r)==list(s),'columns')
        for k,v in r.items():
            require(v==s[k] if isinstance(v,str) else
                    math.isclose(float(s[k]),v,rel_tol=1.e-8,abs_tol=1.e-14),k)
    print('Verified',len(rows),name)


def main(write):
    limits=table()
    compare('bridge.csv',limits,write)
    for f in (0.,.1,.5,.9,1.):
        sample=[r for r in limits if r['scalar_min']==f]
        print(f,'maxima',max(r['delta_max'] for r in sample),
              max(r['sufficient_visible'] for r in sample))
    test=[]
    labels=('edge','gas_edge','scalar_comoving_edge','radiation_cut','delta_cut')
    spread=0
    for q in (20,50,100):
        for f in (.5,.9):
            r=max((r for r in limits if r['start']==q and r['scalar_min']==f),
                  key=lambda r:r['delta_max'])
            for phase in (-1,0,1):
                fine=simulate(r,phase,'DOP853',.012)
                other=simulate(r,phase,'RK45',.006)
                spread=max(spread,max(abs(x/y-1) for x,y in zip(fine,other)))
                test.append({k:r[k] for k in (*KEY,'start','scalar_min')}|
                            dict(phase=phase)|dict(zip(labels,fine)))
    print('Signed-source integrator difference',spread)
    require(spread<1.e-7,'second integrator')
    compare('occupied.csv',test,write)


if __name__=='__main__':
    main('--write' in sys.argv)
