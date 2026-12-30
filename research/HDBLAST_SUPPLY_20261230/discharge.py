"""Autonomous release with a quartic kinetic term. Adapted from HDBLAST_PROBE_20261229/switch.py."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.fft import dst
from scipy.interpolate import CubicSpline
sys.path.insert(0,str(Path(__file__).resolve().parent))
from collect_wave import grids, cases, Four, Shifted, gate, scale, stroke, save
from switch import moments

def law(s,g0,width):
    x=min(1.,max(s/width,0.))
    return g0*(1-x)**3*(1+3*x+6*x*x),-30*g0*x*x*(1-x)**2/width

class LostSpeed(ArithmeticError):
    """First split step without a positive kinetic momentum."""

def solve(wave,u,v,D,width,nr,fraction=1.):
    levels=np.arange(1,wave.M+1)**2
    y2=wave.s
    qsum=np.zeros(wave.dims)
    for i,(q,_,_,_) in enumerate(wave.rad):
        qsum+=q.reshape([len(q) if i==k else 1 for k in range(wave.M)])
    qsum=qsum.reshape(-1)
    g0=wave.g
    initial=np.sqrt(levels+g0*g0*y2[:,None])@levels
    alpha=1/(2-2**(1/3))
    h0=.12/nr
    dt=h0*np.array([alpha,1-2*alpha,alpha])
    ops=[]
    for h in (dt[0]/2,(dt[0]+dt[1])/2):
        radial=[(v1.T*np.exp(-1j*h*e))@v1 for q,v1,e,f in wave.rad]
        ops.append((np.exp(-1j*h*wave.t)[:,None],radial))

    def drift(a,j):
        phase,m=ops[j]
        a=dst(phase*dst(a,type=1,norm='ortho',axis=0),type=1,norm='ortho',axis=0)
        return wave.mix(a,m)

    def potential(s):
        g,g_s=law(s,g0,width)
        omega=np.sqrt(levels+g*g*y2[:,None])
        delta=.5*((g*g-g0*g0)*y2[:,None]*qsum+(initial-omega@levels)[:,None])
        return g,g_s,omega,delta

    # The global phase from -gG/g0 is immaterial, its force is essential.
    coeff=scale*fraction
    kap=4*coeff/3
    p=kap*v**3
    pmin=p
    s=0.
    assert abs(coeff*v**4-D)<1e-8
    u=u.astype(complex)
    rows=[]
    def sample(t):
        g,_,_,delta=potential(s)
        H=np.vdot(u,wave.H0(u)+delta*u).real-g*wave.G/g0
        B=coeff*(p/kap)**(4/3)
        rows.append(dict(t=t,s=s,g=g,p=p,D=B,H=H,defect=H+B-total))
    total=wave.observe(u)['H']+D
    sample(0.)
    for k in range(2*nr):
        u=drift(u,0)
        for j,h in enumerate(dt):
            s+=.5*h*np.cbrt(p/kap)
            g,g_s,omega,delta=potential(s)
            w=abs(u)**2
            slope=g*(y2@(w@qsum-.5*w.sum(axis=1)*((1/omega)@levels)))-wave.G/g0
            p-=h*g_s*slope
            pmin=min(pmin,p)
            if p<=0:
                raise LostSpeed(rows[-1],s,p)
            u*=np.exp((-1j*h)*(wave.V+delta))
            s+=.5*h*np.cbrt(p/kap)
            u=drift(u,int(j<2))
        sample((k+1)*h0)
        if s>width+2*h0*np.cbrt(p/kap):
            break
    assert s>width and all(b['s']>a['s'] for a,b in zip(rows,rows[1:]))
    T=CubicSpline([r['s'] for r in rows],[r['t'] for r in rows])(width).item()
    return u,rows,T,pmin

def release(folder,tag,case,width=stroke,factor=1,fraction=1.,record=False):
    key=tag+'_'+case
    _,N,L,dims,_,nr=grids[tag]
    wave=(Shifted if tag=='shift' else Four)(10,N,L,dims)
    with np.load(folder/(tag+'_disabled.npz')) as f:
        wave.u=f['u']
        wave.G=float(f['G'])
    with np.load(folder/(key+'.npz')) as f:
        state=f['u']
        d=f['d']
        assert abs(wave.V-f['V']).max()<1e-10
    wall=next(csv.DictReader((folder/(key+'_wall.csv')).read_text().splitlines()))
    eta,H,D,v=map(float,(wall[k] for k in ('eta','H','D','speed')))
    D*=fraction
    before=wave.observe(state)
    assert abs(before['H']-H)<1e-8
    u,path,T,pmin=solve(wave,state,v,D,width,nr*factor,fraction)
    end=wave.observe(u)
    free=end['free']
    a=wave.basis(u,True).reshape(N,*dims)
    m=list(moments(wave,u))
    step=path[1]['t']
    finish=eta+T
    if eta+path[-1]["t"]>d[-1,10]:
        raise TimeoutError(T,eta,d[-1,10])
    row=CubicSpline(d[:,10],d)(finish)
    work=D-path[-1]['D']
    r=dict(run=key,D=D,H=H,stroke=width,T=T,step=step,etaEnd=finish,Rend=row[0],
           kend=row[1],mend=row[3],rhoEnd=row[2],W=work,left=D-work,
           minD=min(vv['D'] for vv in path),pmin=pmin,
           fixedDuration=width/v,free=free,K=end['K'],purity=end['purity'],
           balance=free+end['K']-H-work,maxDef=max(abs(vv['defect']) for vv in path),
           norm=abs(np.linalg.norm(u)**2-1),quench=before['free']+before['K']-H,
           edge=np.sum(abs(a[[0,-1]])**2))
    for z in m:
        n=z['n']
        r['E'+str(n)]=n*n*(z['P']+n*n*z['Q']-n)/2
        r['tail'+str(n)]=np.linalg.norm(a.take(-1,axis=n))**2
    assert abs(sum(r['E'+str(n)] for n in range(1,5))-free)<1e-8
    print(key,*[round(r[k],7) for k in ('D','H','T','W','left','free','K','maxDef','tail4')],flush=True)
    if record:
        save(folder/(key+"_moments.csv"),[dict(run=key,**z) for z in m])
    return r,path

if __name__=='__main__':
    if not __debug__ or len(sys.argv)<3:
        raise SystemExit('python3 -B discharge.py CACHE GRID [GRID ...]')
    folder=Path(sys.argv[1])
    for tag in sys.argv[2:]:
        for case in cases:
            r,path=release(folder,tag,case,record=True)
            save(folder/(r['run']+'_result.csv'),[r])
            save(folder/(r['run']+'_path.csv'),path)
