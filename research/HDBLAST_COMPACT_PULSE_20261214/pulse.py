"""Local angular pulse and separate periodic calculation."""
from ctypes import CDLL, c_int, c_double
from importlib.util import module_from_spec,spec_from_file_location
from math import comb,factorial,pi
from pathlib import Path
from subprocess import run
import numpy as np
from scipy.special import spherical_jn
HERE=Path(__file__).resolve().parent
PAST=HERE.parent/'HDBLAST_ANGULAR_RESOLUTION_20261214'
if not __debug__:
    raise SystemExit('Keep assertions enabled.')

def load(name,path=HERE):
    spec=spec_from_file_location(name,path/(name+'.py'))
    module=module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

bg=load('background',PAST)
waves=load('waves',PAST)
T=5/47
ANGLES=np.array([1/47,5/47])
P=12
RHO=.4/47
DURATION=.024

def coeff(z):
    return 2**P*factorial(P)*spherical_jn(P+1,z)/np.asarray(z)**(P+1)

NORMAL=1/(4*pi*RHO**3*coeff(RHO))

def build(directory):
    path=Path(directory)/'direct.so'
    run(['g++','-std=c++17','-O3','-fPIC','-shared','-ffp-contract=off',
         str(HERE/'direct.cpp'),'-o',str(path)],check=True)
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    method=CDLL(str(path)).impulse
    method.argtypes=[c_int,c_double,c_double]+[ptr]*5+[c_int,c_int]
    method.restype=c_int
    return method

def impulse(step,shell,c,s,h,d,flat=False,full=False):
    m=len(c)-1
    assert shell.shape==(2*m+1,3) and s.shape==(m+1,2) and 0<m<=5000
    args=[np.ascontiguousarray(v,dtype=np.float64) for v in (shell,c,s)]
    out=np.empty((m+1,2*m+2,2),float)
    limits=np.zeros(3)
    assert step(m,h,d,*args,out,limits,int(flat),int(full))==0
    assert np.isfinite(out).all() and limits[2]>.005
    return out,limits

def drive(states):
    shell,c,t=states
    tau=t[::2]
    a=shell[::2,0]
    v=np.clip(2*tau/DURATION-1,0.,1.)
    w=(1-v)**6*(1+6*v+21*v**2+56*v**3+126*v**4+252*v**5)
    f=3*a**2.5*w*(tau/a)**6/720
    return np.column_stack([f,f*tau/(7*a)])

def apply(alpha,F):
    """Angular factors applied to derivatives of sin(chi) times a scalar field."""
    c=1/np.tan(alpha)
    s=[1,-c,1+2*c**2,-5*c-6*c**3,5+28*c**2+24*c**4]
    D=[sum(comb(k,j)*s[k-j]*F[j] for j in range(k+1))/np.sin(alpha)
       for k in range(5)]
    plus=D[4]+2*c*D[3]-(3*c*c+2)*D[2]+c*(3*c*c+5)*D[1]
    cross=-D[3]-c*D[2]+(c*c-1)*D[1]
    return np.stack([cross,plus],axis=-1)/2

def profile(alpha,x):
    u=x/RHO
    left=np.maximum(0,1-u)
    right=np.maximum(0,1+u)
    def diff(k):
        return sum(comb(k,i)*(-1)**i*factorial(P)**2/
                   (factorial(P-i)*factorial(P-k+i))*left**(P-i)*right**(P-k+i)
                   for i in range(k+1))
    f=[diff(k) for k in range(5)]
    W=[NORMAL*RHO**(1-k)*(u*f[k]+(k*f[k-1] if k else 0)) for k in range(5)]
    return apply(alpha,W)

def direct(step,states,ratio=100/199):
    shell,c,t=states
    m=(len(t)-1)//2
    h=T/m
    d=h*ratio
    green,limits=impulse(step,shell,c[::2],drive(states),h,d)
    trace=[]
    for alpha in ANGLES:
        k=np.arange(green.shape[1])
        k=k[np.abs(alpha-k*d)<RHO]
        assert min(k)>0
        weight=profile(alpha,alpha-k*d)
        v=np.einsum('ikm,km->im',green[:,k,:],weight)
        assert np.all(v[:(int(min(k))+1)//2+1]==0)
        trace.append(v)
    return np.stack(trace,axis=1)[:,:,::-1]/shell[::2,0,None,None]**1.5,limits

def periodic(step,states,q=24,nmax=6144):
    # Independently propagate only harmonics of an odd 2*pi/q periodic copy.
    shell,c,t=states
    assert 2*pi/q>2*T+RHO+.000001 and q>=3
    n=np.arange(q,nmax+1,q,dtype=float)
    lam=np.repeat(n*n-1,2)
    src=np.tile(drive(states),(1,len(n)))
    f=waves.solve(step,T,shell,c[::2],lam,src).reshape(len(c[::2]),len(n),2)
    weights=coeff(RHO*n)/coeff(RHO)*q*n/(2*pi*pi)
    trace=[]
    for alpha in ANGLES:
        v=apply(alpha,[weights*n**k*np.sin(n*alpha+k*pi/2) for k in range(5)])
        trace.append(np.einsum('ikm,km->im',f,v))
    return np.stack(trace,axis=1)[:,:,::-1]/shell[::2,0,None,None]**1.5

def states(line,case,R,m):
    return bg.background(line,case,R,np.linspace(0,T,2*m+1))
