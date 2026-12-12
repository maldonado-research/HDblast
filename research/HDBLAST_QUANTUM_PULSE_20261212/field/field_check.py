"""Field-scale follow-up to HDblast 25134675. Requires its prepared inputs."""
from concurrent.futures import ProcessPoolExecutor
import json
from math import factorial
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

L=50e-6/1.973269804e-16
field_unit=sqrt(6)*2.435e18/L
charge=.303
threshold=1e-25

def certificate():
    length=Q('50e-6')/Q('1.973269804e-16')
    upper,lower,q=Q('4.71'),Q('4.69'),Q('.303')
    ratio=(upper/lower)**2
    x,y=Q('.0071'),Q('.9999')
    E_min=Q('1.05259e-5')
    assert ratio*(Q('1e-17')+3*Q('.011')/lower)<x
    assert y*y<1-x*x
    assert E_min**2 < y*y*6*(Q('2.435e18')/length)**2*Q('2e-25')
    limit=560
    assert limit**2*q*E_min>1
    assert Q('1e-60')<Q('2e-25')*y*y*Q('3e-18')**2
    rate=(Q('5.202e9')+3)*x+400000
    bound=ratio-1+ratio*rate*limit/(y*length*lower)
    assert bound<Q('.0264')
    assert 7*limit**2<(lower*length*Q('1.25e-9'))**2
    wider=ratio-1+ratio*rate*Q('1.5')*limit/(y*length*lower)
    assert wider<Q('.0352')
    kernel=Q('1.634')
    assert kernel**2>Q(8,3) and 2*kernel*wider<Q('.116')
    assert 2*kernel*x/y<Q('.024')
    assert Q('.499')**2 < (1-Q('.024')**2)/4
    assert Q('.499')*Q('1.5')**2>1
    assert 56*(2*Q('1.5')*limit)**2 < (lower*length*Q('1.1e-8'))**2
    assert wider-(ratio-1)<Q('.0267')
    assert Q('.5')/ratio-kernel*Q('.0267')>Q('.452')
    assert kernel*x/y<Q('.012')
    assert 56*(Q('1.5')*limit)**2<(y*lower*length*Q('5.3e-9'))**2
    assert (Q('.452')-Q('5.3e-9'))**2-Q('.012')**2>Q('.451')**2
    assert Q('.451')*Q('1.5')**2>1
    D=Q('.7499')
    assert Q('.75')-(x/y)**2>D
    m=Q('.000511')
    pi=Q('3.141593')
    assert lower*length*q*q*m/(2*pi**3)>899040
    assert pi*m*m/(q*E_min)<Q('.25722')
    u=Q('.2971')
    assert u*u*D>Q('.25722')**2
    low=899040*D*sum((-u)**j/factorial(j) for j in range(6))
    assert low>500000
    return dict(one_scale=float(bound),wider=float(wider),nu_floor=float(low))

def run(job):
    source,mix,nu,n=job
    model=run_path(str(source/'study/drain.py'))
    W=model['W']
    w=model['Damped'](nu,60)
    table=W['launch'](n,mix,w)['table']
    # Rows start with receiver time, signed incident wave, and eight shell variables.
    v=table[:,10:14]
    density=np.sum(v*v,axis=1)/(2*table[:,2]**4)
    k=np.flatnonzero(density>=threshold)[0]
    assert k>0 and np.all(density[:k]<threshold)
    def scaled(z):
        return np.sum(z[8:12]**2)/(2*z[0]**4*threshold)-1
    t,z=W['interpolate'](table,k,scaled,w)
    assert abs(scaled(z))<1e-8
    a,H,phi,u=z[:4]
    X,Y=z[8:10],z[10:12]
    assert max(abs(table[:k+1,2]*table[:k+1,5]))<1
    assert min(table[:k+1,2])>4.69 and max(table[:k+1,2])<4.71
    assert abs(a*u)<=1 and 4.69<a<4.71 and t<.011 and w.B<5.202e9
    rms=field_unit*np.linalg.norm(Y)/a**2
    inv_scale=1/sqrt(charge*rms)
    yp=(w.B*a*u-3)*X-w.nu*Y
    temporal=inv_scale*np.linalg.norm(yp/a-2*H*Y)/L/np.linalg.norm(Y)
    spatial=inv_scale*sqrt(7)/(L*a)
    return dict(pulse=mix,nu=w.nu,resolution=n,first_wave_time=t,
                peak_au_to_bracket=max(abs(table[:k+1,2]*table[:k+1,5])),
                E_rms_GeV2=rms,scale_GeV_inverse=inv_scale,
                temporal_slope=temporal,spatial_gradient=spatial,
                step_in_proxy_times=(table[k,0]-table[k-1,0])*L/inv_scale)

def summary(rows):
    paired=list(zip(rows[0::2],rows[1::2]))
    assert len(paired)==30 and all(a['nu']==b['nu'] and a['pulse']==b['pulse']
        and (a['resolution'],b['resolution'])==(4096,8192) for a,b in paired)
    fine=rows[1::2]
    s={k:[float(min(r[k] for r in fine)),float(max(r[k] for r in fine))] for k in fine[0] if k not in ('pulse','nu','resolution')}
    s['max_slope_relative_change']=float(max(abs(a['temporal_slope']/b['temporal_slope']-1) for a,b in paired))
    s['max_time_change']=float(max(abs(a['first_wave_time']-b['first_wave_time']) for a,b in paired))
    return s

if __name__=='__main__':
    print('Conditional bound',certificate())
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    if len(sys.argv)==1:
        rows=json.loads(Path(__file__).with_name('field_check.json').read_text())['runs']
    else:
        source=Path(sys.argv[1]).resolve()
        jobs=[(source,pulse,nu,n) for pulse in (0,1) for nu in run_path(str(source/'study/drain.py'))['RATES'] for n in (4096,8192)]
        with ProcessPoolExecutor(max_workers=4) as pool:
            rows=list(pool.map(run,jobs))
        Path(sys.argv[2]).write_text(json.dumps(dict(summary=summary(rows),runs=rows),indent=2)+'\n')
    print(json.dumps(summary(rows),indent=2))
