"""Double-null tensor evolution and S^3 angular reconstruction."""
from ctypes import CDLL, c_int, c_double
from math import comb,pi
from pathlib import Path
from subprocess import run
import numpy as np
from scipy.integrate import quad
from scipy.special import j0

HERE=Path(__file__).resolve().parent
THETA=np.array([1/47,5/47])
LENGTH=THETA[1]

def build(directory):
    binary=Path(directory)/'wave.so'
    run(['g++','-std=c++17','-O3','-fPIC','-shared','-ffp-contract=off',
         str(HERE/'characteristic.cpp'),'-o',str(binary)],check=True)
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    step=CDLL(str(binary)).trace
    step.argtypes=[c_int,c_int,c_double,c_int]+[ptr]*5
    step.restype=c_int
    return step

def solve(step,length,shell,c,lam,drive,flat=False):
    n,m=len(c)-1,len(lam)
    assert shell.shape==(2*n+1,3) and drive.shape==(n+1,m) and n>0 and m>0
    arr=[np.ascontiguousarray(q,dtype=np.float64) for q in (shell,c,lam,drive)]
    out=np.empty_like(arr[-1])
    assert step(n,m,length/n,int(flat),*arr,out)==0
    assert np.isfinite(out).all()
    return out

def control(step):
    # Analytical Neumann-to-value response on the flat massive half-line.
    mass=np.array([0.,9.,57.])
    L=.29
    def f(x): return (x/L)**3
    def exact(t,m):
        return quad(lambda x:f(x)*j0(m*(t-x)),0,t,epsabs=2e-14)[0]
    errors=[]
    for n in [80,160,320,640]:
        x=np.linspace(0,L,n+1)
        ref=np.array([[exact(t,m) for m in mass] for t in x])
        c=1+.3*np.sin(8*x)
        drive=f(x[:,None])-c[:,None]*ref
        result=solve(step,L,np.ones((2*n+1,3)),c,mass**2,drive,True)
        errors.append(np.max(abs(result-ref)))
    print('Flat massive half-line, maximum absolute errors',errors)
    assert np.all((np.array(errors[:-1])/errors[1:]>3.85)&(np.array(errors[:-1])/errors[1:]<4.15))

def projectors(limit,angles=THETA):
    # Evaluate the two parallel-frame components of the helicity projector.
    factors=[]
    for ell in range(2,limit+1):
        k=np.arange(ell-1)
        w=[comb(ell+2-int(m),4) for m in k]
        norm=comb(ell+3,5)
        assert sum(w)==norm and 3*sum(v*(ell-2*i) for i,v in enumerate(w))==2*(ell+1)*norm
        factors.append((np.array(w,dtype=float)/norm)@np.exp(1j*np.outer(ell-2*k,angles)))
    return np.array(factors)

def evolve(step,background,limit):
    # Solve radial profiles once per degree. The two signs of curl share this transfer.
    shell,c,t=background
    n=np.arange(3,limit+2,dtype=float)
    a=shell[::2,0]
    tau=t[::2]
    duration=.08
    # The common cutoff has five continuous derivatives at both joins.
    u=np.clip(2*tau/duration-1,0.,1.)
    taper=(1-u)**6*(1+6*u+21*u**2+56*u**3+126*u**4+252*u**5)
    drive6=3*a**2.5*taper*(tau/a)**6/720
    drive7=drive6*tau/(7*a)
    drive=np.tile(np.column_stack([drive6,drive7]),(1,len(n)))
    result=solve(step,LENGTH,shell,c[::2],np.repeat(n*n-1,2),drive)
    field=result/a[:,None]**1.5
    scale=(n*n-4)*n*(n*n-1)/(10*pi*pi)
    return field[:,::2]*scale,field[:,1::2]*scale*n

def traces(fields,fac,degree,window):
    assert window in ('sharp','smooth') and 2<=degree<=len(fac)+1
    n=np.arange(3,degree+2,dtype=float)
    weights=np.ones_like(n) if window=='sharp' else (1-(n/(degree+2))**2)**4
    modes=fac[:degree-1]*weights[:,None]
    odd,even=fields
    plus=even[:,:degree-1]@modes.real
    cross=-odd[:,:degree-1]@modes.imag
    return np.stack([plus,cross],axis=-1)

def scalar_check(factors):
    """Differentiate the Gegenbauer recurrence. Compare the scalar and spin sums."""
    x=np.cos(THETA).astype(np.longdouble)
    y=np.sqrt(1-x*x)
    seq=np.zeros((5,len(x)),dtype=x.dtype)
    seq[0]=1
    old=seq*0
    largest=0.
    for ell in range(1,len(factors)+2):
        next_seq=2*x*seq-old
        for k in range(1,5):
            next_seq[k]+=2*k*seq[k-1]
        old,seq=seq,next_seq
        n=ell+1
        if ell==1:
            assert np.max(abs(seq[2:]))==0
            continue
        P=(y**4*seq[4]-8*x*y**2*seq[3]+(12*x*x-6)*seq[2])*n
        X=y*(y**2*seq[3]-4*x*seq[2])*n
        p=(n*n-4)*n*(n*n-1)
        coeff=(P/n-1j*X)*(2.5/p)
        largest=max(largest,float(max(abs(coeff-factors[ell-2]))))
    print('Largest complex mismatch of angular kernels',largest)
    assert largest<5e-10
