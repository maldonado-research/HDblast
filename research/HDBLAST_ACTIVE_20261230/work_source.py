"""Fourier coefficients of the freely evolved quartic on four radial multiplets."""
from collections import defaultdict
from math import sqrt
import sys
import numpy as np


def gram(a, freqs):
    # Columns are 1 and the harmonics of each squared radius acting on a.
    basis = [(0,0)] + [(n,h) for n in range(1,5) for h in (-2*n,0,2*n)]
    G = np.zeros((len(basis),)*2, dtype=complex)
    batch = max(1, 200000//a[0].size)
    for offset in range(0, len(a), batch):
        state = a[offset:offset+batch]
        X = np.empty((len(basis),state.size), complex)
        X[0] = state.ravel()
        for n,f in enumerate(freqs,1):
            k = np.arange(state.shape[n])
            A,B = (1+f/n)/sqrt(8*f),(1-f/n)/sqrt(8*f)
            s = np.moveaxis(state,n,0)
            shape = (len(k),)+(1,)*(a.ndim-1)
            diag = (4*k+n*n).reshape(shape)*s
            step = (2*np.sqrt((k+1)*(k+n*n/2))).reshape(shape)
            down,up = np.zeros_like(s),np.zeros_like(s)
            down[:-1] = s[1:]*step[:-1]
            up[1:] = s[:-1]*step[:-1]
            # Raising past the top has support orthogonal to every retained vector
            # and to every other level's overflow. Add its exact Gram separately.
            tail = up.shape[0]
            added = 4*tail*(tail-1+n*n/2)*np.vdot(s[-1],s[-1]).real
            why = np.array([B*B,2*A*B,A*A])
            pos = 3*n-2
            G[pos:pos+3,pos:pos+3] += added*np.outer(why,why)
            for i,(x,y,z) in enumerate(((A*B,A*A,B*B),
                                        (A*A+B*B,2*A*B,2*A*B),
                                        (A*B,B*B,A*A))):
                X[pos+i] = np.moveaxis(x*diag+y*down+z*up,0,n).ravel()
        G += X.conj()@X.T
    np.testing.assert_allclose(G,G.conj().T,rtol=1.e-11,atol=1.e-10)
    return basis,G


def vertex(a,freqs):
    basis,G = gram(a,freqs)
    m = defaultdict(complex)
    for i,(n,h) in enumerate(basis):
        m[n,h] = G[0,i]
    # Level 4 can contribute directly, or through correlated or uncorrelated
    # products of a low and high squared radius.
    V = {name:defaultdict(complex) for name in ('low','four','product','covariance')}
    V['low'][0],V['four'][0],V['product'][0] = 27,12,36
    for i,(n,h) in enumerate(basis[1:],1):
        low = n<=3
        part = 'low' if low else 'four'
        V[part][h] -= (18 if low else 12)*m[n,h]
        V['product'][h] -= (12 if low else 18)*m[n,h]
        for j,(p,k) in enumerate(basis[1:],1):
            if n>p:
                continue
            if n==p:
                V[part][k-h] += 3*n*n/(n*n+2)*G[i,j]
            elif p<4:
                V['low'][k-h] += 6*G[i,j]
            else:
                z = m[n,h].conjugate()*m[p,k]
                V['product'][k-h] += 6*z
                V['covariance'][k-h] += 6*(G[i,j]-z)
    return V


def quadrature(a,freqs,t):
    # Independent coordinate evaluation. One extra Jacobi node on each
    # multiplet suffices for every radial power up through the second.
    radii = []
    transform = []
    for n,f in enumerate(freqs,1):
        k = np.arange(a.shape[n]+1)
        off = 2*np.sqrt(k[1:]*(k[:-1]+n*n/2))
        d,U = np.linalg.eigh(np.diag(4*k+n*n)+np.diag(off,1)+np.diag(off,-1))
        u = (np.cos(n*t)-1j*f/n*np.sin(n*t))/sqrt(2*f)
        transform.append((U.T*(u/u.conjugate())**k)[:,:-1])
        shape = [1]*4
        shape[n-1] = len(d)
        radii.append((d*abs(u)**2).reshape(shape))
    shape = tuple(sz+1 for sz in a.shape[1:])
    prob = np.zeros(shape)
    batch = max(1,200000//prob.size)
    for offset in range(0,len(a),batch):
        y = a[offset:offset+batch]
        for n,U in enumerate(transform,1):
            y = np.moveaxis(np.moveaxis(y,n,-1)@U.T,-1,n)
        prob += np.sum(abs(y)**2,axis=0)
    assert abs(prob.sum()-1)<1.e-10
    low,high = sum(radii[:3]),radii[3]
    # On one level E(phi_n^4 | R_n) − 3 R_n^2 = −6 R_n^2/(n^2+2).
    def normal(r,z,pieces):
        return np.sum(prob*(3*(r-z)**2-sum(6*x*x/(n*n+2) for n,x in pieces)))
    left = normal(low,3,enumerate(radii[:3],1))
    right = normal(high,2,[(4,high)])
    total = normal(low+high,5,enumerate(radii,1))
    prod = 6*np.sum(prob*(low-3))*np.sum(prob*(high-2))
    return dict(low=left,four=right,product=prod,covariance=total-left-right-prod)


def rows(run,a,freqs):
    """Yield CSV dictionaries for one launch in the four reference pair bases."""
    assert a.ndim==5 and len(freqs)==4 and all(f>0 for f in freqs)
    norm = np.linalg.norm(a)
    assert abs(norm-1)<1.e-8
    a = np.asarray(a,complex)/norm
    V = vertex(a,freqs)
    for t in (0.,.073,.287):
        for part,ref in quadrature(a,freqs,t).items():
            value = sum(q*np.exp(1j*w*t) for w,q in V[part].items())
            assert abs(value-ref)<2.e-9*(1+abs(ref)),(run,t,part,value,ref)
    for part,modes in V.items():
        for w in range(0,17,2):
            z = .5*(modes[w]+modes[-w].conjugate())
            assert abs(modes[w]-z)<1.e-9*(1+abs(z))
            yield dict(run=run,part=part,w=w,real=z.real,imag=z.imag)


def selftest():
    # Top-index amplitudes probe boundary terms. The fourth frequency need
    # not match the physical frequency, even when the lower levels are empty.
    rng = np.random.default_rng(144)
    for shape in ((2,1,1,1,1),(3,4,3,2,5)):
        a = rng.normal(size=shape)+1j*rng.normal(size=shape)
        a /= np.linalg.norm(a)
        list(rows('random',a,(4.,7.,2.,8.)))
    e = np.ones((1,)*5,complex)
    vac = list(rows('empty',e,(1.,2.,3.,4.)))
    assert max(abs(r['real'])+abs(r['imag']) for r in vac)<1.e-12
    a = rng.normal(size=(2,3,4,5,1))+1j*rng.normal(size=(2,3,4,5,1))
    a /= np.linalg.norm(a)
    z = list(rows('control',a,(3.2,2.7,9.,4.)))
    assert max(abs(r['real'])+abs(r['imag']) for r in z if r['part']!='low')<1.e-11
    print('Radial quartic, boundary terms and empty level controls verified')


if __name__=='__main__':
    if not __debug__ or len(sys.argv)>1:
        raise SystemExit('Run python3 -IB work_source.py for synthetic controls')
    selftest()
