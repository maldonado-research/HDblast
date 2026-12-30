"""Rank-changing contractions in four populated, separately radial multiplets."""
from itertools import product
import math
import numpy as np


def transfer(d,l,r,k):
    """From radial index k+r to harmonic rank l, radial index k."""
    a=math.prod(k+t for t in range(1,r+1))
    b=math.prod(k+d/2+t for t in range(r,l))
    den=math.prod(d/2+t for t in range(l))
    return math.comb(l,r)*np.sqrt(math.factorial(l)*a*b/den)


def branch(a,order):
    dims=a.shape[1:]
    shifts=list(product(*(range(l+1) for l in order)))
    gram=np.zeros((len(shifts),len(shifts)),complex)
    # The pump is a spectator. Sum inner products over pump slices.
    step=max(1,65536//math.prod(dims))
    for start in range(0,a.shape[0],step):
        states=a[start:start+step]
        u=np.zeros((len(shifts),*states.shape),complex)
        for amp,shift in zip(u,shifts):
            if any(size<=r for size,r in zip(dims,shift)):
                continue
            dest=(slice(None),)+tuple(slice(0,size-r) for size,r in zip(dims,shift))
            src=(slice(None),)+tuple(slice(r,None) for r in shift)
            amp[dest]=states[src]
            for n,(l,r,size) in enumerate(zip(order,shift,dims),1):
                if l:
                    shape=[1]*5
                    shape[n]=size
                    amp*=transfer(n*n,l,r,np.arange(size)).reshape(shape)
        v=u.reshape(len(shifts),-1)
        gram+=v.conjugate()@v.T
    assert np.linalg.eigvalsh(gram)[0]>=-1.e-12*max(1.,np.trace(gram).real)
    return shifts,gram


def radius_moment(a,order,coord):
    # Independent calculation from radial position squared. Form powers
    # before cutting back, including paths that leave and re-enter the grid.
    b=a
    for n,(l,z) in enumerate(zip(order,coord),1):
        if not l:
            continue
        m=a.shape[n]
        k=np.arange(m+l)
        off=z*z*2*np.sqrt(k[1:]*(k[:-1]+n*n/2))
        R=np.diag(abs(z)**2*(4*k+n*n))+np.diag(off,1)+np.diag(off.conj(),-1)
        power=np.linalg.matrix_power(R,l)[:m,:m]
        b=np.moveaxis(np.tensordot(power,b,axes=(1,n)),0,n)
    return np.vdot(a,b)


def check(a,order,shifts,gram,freqs):
    # Equal-time contraction against a traceless tensor of norm one.
    d=math.prod(math.factorial(l)/math.prod(n*n+2*k for k in range(l))
                for n,l in enumerate(order,1))
    for t in (0.,.219):
        u=[(math.cos(n*t)-1j*f/n*math.sin(n*t))/math.sqrt(2*f)
           for n,f in enumerate(freqs,1)]
        v=np.array([math.prod(z**j*z.conjugate()**(l-j) for z,l,j in zip(u,order,s))
                    for s in shifts])
        value=np.vdot(v,gram@v)
        target=d*radius_moment(a,order,u)
        assert abs(value-target)<5.e-10*max(1.,abs(target)),(value,target)


def rows(run,a,freqs):
    """Yield CSV rows given normalized pump × four reference-pair amplitudes."""
    a=np.asarray(a,dtype=complex)
    freqs=tuple(map(float,freqs))
    assert a.ndim==5 and len(freqs)==4 and all(0<f<math.inf for f in freqs)
    assert abs(np.vdot(a,a).real-1)<1.e-7
    fcols={f'f{n}':v for n,v in enumerate(freqs,1)}
    for channel in ('1234','2224','2334','2444'):
        order=tuple(channel.count(str(n)) for n in range(1,5))
        shifts,gram=branch(a,order)
        check(a,order,shifts,gram,freqs)
        codes=[''.join(map(str,s)) for s in shifts]
        for i,left in enumerate(codes):
            for j in range(i,len(codes)):
                z=gram[i,j]
                yield dict(run=run,channel=channel,**fcols,left=left,right=codes[j],
                           real=z.real,imag=z.imag)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rng=np.random.default_rng(1349)
    x=rng.normal(size=(2,4,4,4,4))+1j*rng.normal(size=(2,4,4,4,4))
    assert len(list(rows('test',x/np.linalg.norm(x),(1.4,2.7,3.1,5.6))))==286
    print('Four independent equal-time moment checks passed at two delays')
