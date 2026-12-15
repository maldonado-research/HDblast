"""Positive gain, loss and free-energy tests for stress.md."""

import numpy as np
from scipy.linalg import expm
from scipy.special import expit, xlogy

rng = np.random.default_rng(4407)
def gram(n):
    z = rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return z@z.conj().T/n

def kernel(x):
    return 2*np.sqrt(np.outer(x,x))/(x[:,None]+x)

def jordan(x, R):
    return (x[:,None]+x)*R/2

def free(F,h,T):
    y = np.clip(np.linalg.eigvalsh(F),0,1)
    return np.real(h@np.diag(F))+T*np.sum(xlogy(y,y)+xlogy(1-y,1-y))

h = np.array([1.,2.])
v = np.sqrt(h)
r = np.outer(v,v)
z = np.array([3*np.sqrt(2),-2])/np.sqrt(22)
assert abs(z@jordan(h,r)@z+1/11)<1e-14
assert abs(np.linalg.det(jordan(np.array([1/5,1/17]),r*kernel(h)))+406/65025)<1e-14

for _ in range(40):
    n = 7
    h = rng.uniform(.1,3,n)
    T = rng.uniform(.2,1.5)
    f = expit(-h/T)
    R = gram(n)*kernel(h)*kernel(f)*kernel(1-f)
    for x in (h,f,1-f):
        assert np.linalg.eigvalsh(jordan(x,R))[0]>-1e-12
    F = gram(n)
    F /= 1.01*np.linalg.eigvalsh(F)[-1]
    t = .8
    V = expm(-t*(1j*np.diag(h)+R/2))
    ref = np.diag(f)
    out = ref+V@(F-ref)@V.conj().T
    floor = np.linalg.eigvalsh(R)[0]
    assert np.linalg.eigvalsh(out)[0]>-1e-12
    assert np.linalg.eigvalsh(out)[-1]<1+1e-12
    assert free(out,h,T)-free(ref,h,T) <= np.exp(-t*floor)*(free(F,h,T)-free(ref,h,T))+1e-12
print("40 thermal covariance tests passed")
