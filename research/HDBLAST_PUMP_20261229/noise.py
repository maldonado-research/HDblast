"""Fluctuations of quadratic observables on the common mean-field path."""
import os, sys, csv
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0,str(Path(__file__).resolve().parent))
from probe import initial, evolve, read, ROOT
import numpy as np
from scipy.special import roots_legendre


def evaluate(row,z):
    g,x,p,E,H,L=map(float,[row[k] for k in ('g','x','p','E','H','eta')])
    n=np.arange(1.,len(z)+1)
    w,a,b=initial(n,z,x,g)
    sample=evolve(n,a,b,x,p,g,L,5.e-14)
    nu=abs(b)**2
    D=n*n
    var0=2*(D*w*w)@(nu*(1+nu))
    p0=np.exp(-.5*D@np.log1p(nu))
    assert 0<H<4 and abs(H-2*w[0])>.01
    # Only one pair at n=1 can lie in the nonzero, below-budget sector.
    p2=.5*p0*nu[0]/(1+nu[0]) if H>2*w[0] else 0.
    tail=1-p0-p2
    frac_above=1-2*w[0]*p2/E
    v0=w*a*b
    u0=(a+b)/np.sqrt(2*w)
    assert abs(2*D@abs(v0)**2-var0)<1.e-11
    first_rms=abs(g*g*x*p)*np.sqrt(2*D@abs(u0)**4)

    def integrate(order):
        s,q=roots_legendre(order)
        t=np.r_[.5*L*(1+s),L]
        f,y,h,Et,Ht=sample(t)
        u=f*a+f.conj()*b
        om=np.sqrt(D[None,:]+(g*y[:,None])**2)
        wt=.5*L*q*g*g*y[:-1]*h[:-1]
        v=wt@(u[:-1]**2)
        mean=wt@((abs(u[:-1])**2-.5/om[:-1])@D)
        assert abs(mean-(Et[-1]-E))<1.e-8 and abs(Ht[-1]-H)<2.e-8
        # Final energy aa coefficient comes from integrating its derivative.
        v1=v0+v
        n1=.5*np.expm1(.5*np.log1p(4*abs(v1/om[-1])**2))
        assert abs((D*om[-1])@n1-Et[-1])<1.e-8
        p04=np.exp(-.5*D@np.log1p(n1))
        assert abs(H-2*om[-1,0])>.01
        p24=.5*p04*n1[0]/(1+n1[0]) if H>2*om[-1,0] else 0.
        return np.array([mean,np.sqrt(2*D@abs(v)**2),np.sqrt(2*D@abs(v1)**2),
                         p04,1-p04-p24,1-2*om[-1,0]*p24/Et[-1]])
    ans=integrate(128)
    np.testing.assert_allclose(ans,integrate(96),rtol=1.e-7,atol=1.e-10)
    mean,rms,last,empty,over,frac=ans
    return dict(run=row['run'],H=H,E=E,p0=p0,over=tail,above_share=frac_above,
                energy_sd=np.sqrt(var0),power_sd=first_rms,change=mean,change_sd=rms,
                final_sd=last,final_p0=empty,final_over=over,final_above_share=frac)


if __name__=='__main__':
    inputs=read('modes.csv')
    rows=[]
    for row in read('start.csv'):
        z=np.array([complex(float(m['re']),float(m['im'])) for m in inputs if m['run']==row['run']])
        rows.append(evaluate(row,z))
    if '--write' in sys.argv:
        with (ROOT/'noise.csv').open('w',newline='') as f:
            out=csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    else:
        for r,t in zip(rows,read('noise.csv'),strict=True):
            assert r['run']==t['run']
            for k in list(r)[1:]:
                np.testing.assert_allclose(r[k],float(t[k]),rtol=1.e-7,atol=1.e-10)
    print('Power and integrated noise',len(rows))
