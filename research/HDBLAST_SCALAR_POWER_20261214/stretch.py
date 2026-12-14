"""Stretch the archived pulses at fixed integrated squared amplitude."""
from fractions import Fraction as F
from math import ceil, exp, isqrt, sqrt
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
def load(prior):
    spec=spec_from_file_location("descent",prior/"dynamic.py")
    descent=module_from_spec(spec)
    spec.loader.exec_module(descent)
    return descent

def port_bound():
    """Upper Riemann sum on 0 <= phi <= 268e-6. Integer checks of the tenth powers."""
    total=0
    for i in range(6700):
        x=i/25
        cap=ceil(95000*(x*x+.01)**(-.1)/(1+(x/69)**2))+1
        # cap/1000 bounds b at x=i/25, with x=10^6 phi.
        assert cap**10*(4*i*i+25)*(1725**2+i*i)**10 >= 2500*(95000*1725**2)**10
        total+=cap
    assert F(total,25*10**9)<F('0.00420')
    # b(69e-6)>20 and b(268e-6)<2.
    assert 20**10*(69**2*100+1)*(69**2+69**2)**10 < 100*(95*69**2)**10
    assert 2**10*(268**2*100+1)*(69**2+268**2)**10 > 100*(95*69**2)**10

def check_input(line,case):
    """Bound the prefix integrals with exact rational arithmetic on binary64 inputs."""
    record=line.inputs[case]
    a,H,p,u=map(F,record['first_state'][:4])
    assert F('4.6999')<a<F('4.7001') and -F('.000046')<H<-F('.000045')
    assert p==u==0
    E=I=X=F(0)
    t0,j0=map(F,record['incident'][0])
    assert t0==j0==0
    early=False
    prefix=None
    for datum in record['incident'][1:]:
        t,j=map(F,datum)
        h=t-t0
        assert h>0
        E+=h*(j0*j0+j0*j+j*j)/3
        I+=h*(j0+j)/2
        if not prefix:
            Z=(2*10**20)*E
            X+=h*F(isqrt(Z.numerator//Z.denominator)+1,10**10)
            if t<=F('.00024') and E>F('.00025'):
                early=True
            if t>=F('.00123'):
                prefix=(t,E,I,X)
        t0,j0=t,j
    assert early and prefix is not None
    T,C,J,X=prefix
    assert T<F('.001231') and F('.0125')<C<F('.01272')
    assert X<F('.000134') and t0<F('.00614')
    upper,lower=(('.013069','.003659') if case=='0-16384' else ('.013122','.003712'))
    assert E<F(upper) and J>F(lower)
    assert F('.00420')**2<2*F('.002970')**2
    loss=(F(lower)-F('.002970'))**2/F('.001231')
    assert F(upper)-loss<F('.01272')
    return dict(case=case,prefix=float(T),E_prefix=float(C),J_prefix=float(J),
                speed_integral_upper=float(X),E_total=float(E),return_lower=float(loss))

def run_one(descent,case,stretch,g,refine):
    """Knot-aligned RK4 during the drive. DOP853 from cutoff to first echo."""
    line=descent.line
    m=.02
    data=line.inputs[case]
    a,H,p,u=data['first_state'][:4]
    y=(0.,H,p,u,0.,data['crossings']['contact']['mass'],0.,0.,0.,0.,0.,0.)
    def rate(y,j):
        z=line.rhs(y[:9],m,j)
        f=descent.gamma(y[2],g)*y[3]
        return (z[0],z[1],z[2],z[3]-f,z[4]+f*y[3],*z[5:],
                (j-line.port(y[2])*y[3])**2,
                (3*y[1]+exp(-3*y[0]))*y[3]**2+f*y[3],f*y[3]-4*y[1]*y[11])
    def step(y,h,i,j):
        def add(k,dt):
            return tuple(v+dt*d for v,d in zip(y,k))
        k=rate(y,i)
        l=rate(add(k,h/2),(i+j)/2)
        o=rate(add(l,h/2),(i+j)/2)
        z=rate(add(o,h),j)
        return tuple(v+h*(i+2*j+2*r+s)/6 for v,i,j,r,s in zip(y,k,l,o,z))
    incoming=0.
    pk=p
    t0,j0=data['incident'][0]
    for t,j in data['incident'][1:]:
        width=(t-t0)*stretch
        incoming+=width*(j0*j0+j0*j+j*j)/(3*stretch)
        count=refine*max(1,ceil(width/2.e-5))
        for q in range(count):
            i=(j0+(j-j0)*q/count)/sqrt(stretch)
            end=(j0+(j-j0)*(q+1)/count)/sqrt(stretch)
            y=step(y,width/count,i,end)
            pk=max(pk,y[2])
        t0,j0=t,j
    cutoff=t0*stretch
    assert pk<line.D and y[7]<2 and y[11]==0
    scalar=line.potential(y[2],m)[0]+y[3]**2/2
    assert abs(incoming-y[9]-y[10]-scalar)<1.e-9
    def rhs(t,y):
        return rate(y,0.)
    def echo(t,y):
        return y[7]-2
    echo.terminal=True
    def crest(t,y):
        return y[2]-line.D
    crest.direction=1
    sol=solve_ivp(rhs,[cutoff,2.2],y,method='DOP853',events=(echo,crest),
                  rtol=2.e-10 if refine==1 else 2.e-12,atol=2.e-13 if refine==1 else 2.e-15,
                  max_step=.01/refine)
    assert sol.status==1
    end=sol.y[:,-1]
    n,H,p,u,r,M,E,s,G,B,loss,f=end
    U=line.potential(p,m)[0]+u*u/2
    e=U+r
    assert abs(e-E)<1.e-9 and abs(H*H+(a*exp(n))**-2-e*(2+e)-M/(a*exp(n))**4)<1.e-9
    assert abs(incoming-B-loss-U)<1.e-9 and abs(G-exp(4*n)*(r-f))<1.e-9
    assert len(sol.t_events[1])==(1 if stretch==1 else 0)
    return dict(case=case,stretch=stretch,g=g,cutoff=cutoff,incident=incoming,
                returned_at_cut=y[9],scalar_at_cut=scalar,
                crest_time=sol.t_events[1][0] if stretch==1 else 0.,
                echo_time=sol.t[-1],phi_at_echo=p)

def calculate(descent):
    line=descent.line
    port_bound()
    bounds=[]
    rows=[]
    for case in ('0-16384','1-16384'):
        bounds.append(check_input(line,case))
        print('Proof constants checked',case,flush=True)
        for stretch in (1,2,3,4,5,8,10,20,30):
            # All g values give identical dynamics before the first crest.
            for g in ((.01,.03,.1,.3) if stretch==1 else (.03,)):
                coarse=run_one(descent,case,stretch,g,1)
                fine=run_one(descent,case,stretch,g,2)
                assert all(abs(fine[k]-coarse[k])<1.e-7 for k in fine if k!='case')
                rows.append(fine)
                print('Tested',case,stretch,g,fine['returned_at_cut'],fine['scalar_at_cut'],fine['crest_time'],fine['phi_at_echo'],flush=True)
    return bounds,rows

if __name__=='__main__':
    import argparse,csv
    p=argparse.ArgumentParser()
    p.add_argument('prior',type=Path,nargs='?',default=HERE.parent/'HDBLAST_SHELL_SPECTRUM_20261214')
    p.add_argument('--write',action='store_true')
    args=p.parse_args()
    if not __debug__:raise SystemExit('Enable assertions')
    for name,table in zip(('stretch_bounds','stretch'),calculate(load(args.prior))):
        path=HERE/(name+'.csv')
        if args.write:
            with path.open('w') as f:
                writer=csv.DictWriter(f,list(table[0]),lineterminator='\n')
                writer.writeheader()
                writer.writerows(table)
        with path.open() as f:
            for a,b in zip(table,csv.DictReader(f),strict=True):
                assert a.keys()==b.keys() and a['case']==b['case']
                assert all(abs(float(b[k])-a[k])<1e-8 for k in a if k!='case')
