"""Verify thermal power and full-space symmetry for warm.md."""

from functools import reduce
import numpy as np
from scipy.special import expit

rng = np.random.default_rng(9234)
b = 3
n = 2**b
Id = np.eye(n)
def star(x):
    return x.conj().T

def kernel(x):
    return 2*np.sqrt(np.outer(x,x))/(x[:,None]+x)

def outer_ops(m):
    return sum(m[i,j]*star(a[i])@a[j] for i in range(b) for j in range(b))

a = [reduce(np.kron,[np.diag([1,-1])]*i+[
    np.array([[0,1],[0,0]])]+[np.eye(2)]*(b-i-1)) for i in range(b)]
h = np.array([0.6,1.1,2.])
y = rng.normal(size=(b,b))+1j*rng.normal(size=(b,b))
seed = y@star(y)
for T in (0.1,0.7,5.0):
    f = expit(-h/T)
    g = 1-f
    d = np.sqrt(f*g)
    S = np.diag(np.exp(-np.diag(outer_ops(np.diag(h)))/(2*T)))
    C = np.sqrt(np.outer(f,f))+np.sqrt(np.outer(g,g))
    M = C*((h*d)[:,None]+h*d)/((d[:,None]+d)*np.sqrt(np.outer(h,h)))
    alpha = 1/(1+max(0,-np.linalg.eigvalsh(M)[0]))
    assert np.linalg.eigvalsh((1-alpha)*np.eye(b)+alpha*M)[0]>-1e-12
    if T == 0.1:
        assert alpha == 1
    x = h/(2*T)
    u = np.cosh(x)/x
    r = np.sqrt(2*T*x**3/np.cosh(x))
    pick = (u[:,None]+u)/(np.sinh(x)[:,None]+np.sinh(x))
    gram = 2*np.sinh((x[:,None]+x)/2)/(x[:,None]+x)
    assert np.linalg.eigvalsh(pick)[0]>-1e-11
    assert np.linalg.eigvalsh(gram)[0]>-1e-11
    for X in (seed*kernel(h),seed*((1-alpha)*np.eye(b)+alpha)):
        A = X*np.sqrt(np.outer(f,f))
        B = X*np.sqrt(np.outer(g,g))
        R = A+B
        H = R*(d[:,None]-d)/(d[:,None]+d)/(2j)
        L = R/2+1j*H
        W = star(L)@np.diag(h)+np.diag(h)@L
        assert np.linalg.eigvalsh(W)[0]>-1e-11
        if np.allclose(X,seed*kernel(h)):
            assert np.allclose(W,seed*np.outer(r,r)*pick*gram)
            assert np.linalg.eigvalsh((h[:,None]+h)*R/2)[0]>-1e-11
        assert np.max(abs(L@np.diag(f)+np.diag(f)@star(L)-A))<1e-12
        def jump(O):
            return sum(B[i,j]*star(a[i])@O@a[j]+A[i,j]*a[j]@O@star(a[i])
                       for i in range(b) for j in range(b))
        K = jump(Id)/2+1j*outer_ops(H)
        def action(O):
            return jump(O)-star(K)@O-O@K
        assert np.max(abs(action(Id)))<1e-12
        assert np.max(abs(K@S-S@star(K)))<1e-12
        assert np.max(abs(action(outer_ops(y))-
               (Id*np.trace(A@y)-outer_ops(star(L)@y+y@L))))<1e-11
        cols = [(S@action(o)@S).ravel() for o in np.eye(n*n).reshape(-1,n,n)]
        matrix = np.array(cols).T
        assert np.max(abs(matrix-star(matrix)))<1e-11
print("Six full-space tests passed")

def projected_tests():
    from math import hypot, sqrt
    maximum = 5*54*1e-4*.01*1.00005*(hypot(.25/.002,.5/.0099995)+1/(4*sqrt(2)*.002))
    assert maximum < .061
    print('Uniform warm cap', maximum)
    count = 0
    for block in (3, 53, 54):
        for spread in (.1, 1e-4, 1e-7):
            mass = .01*np.linspace(1-spread/2,1+spread/2,block)
            for momentum in (0, .01, .5):
                energies = np.hypot(mass,momentum)
                rates = 1e-4*mass**2/energies
                total = rates.sum()
                v = np.sqrt(rates/total)*np.exp(1j*rng.normal(size=block))
                project = np.outer(v,v.conj())
                q = np.eye(block)-project
                sigma = np.linalg.norm(q@(energies*v))
                for temp in (.001, .002, .1):
                    e = energies/temp
                    log_d = -.5*e-np.logaddexp(0.,-e)
                    g = expit(e)
                    f = expit(-e)
                    seed = total*project*kernel(energies)
                    gain = seed*np.sqrt(np.outer(f,f))
                    rate = gain+seed*np.sqrt(np.outer(g,g))
                    drift = rate*expit(log_d[:,None]-log_d[None,:])
                    # Full Pauli range from the support function of the matrix interval.
                    slope = np.linalg.eigvalsh(q@drift+star(drift)@q)
                    offset = np.trace(q@gain).real
                    lo = offset-slope[slope>0].sum()
                    hi = offset-slope[slope<0].sum()
                    cap = total*(hypot(.25/temp,.5/energies.min())+1/(4*sqrt(2)*temp))
                    assert max(abs(lo),abs(hi)) <= sigma*cap + 1e-13*total
                    count += 1
    print('Checked projected rates',count)


if __name__ == '__main__':
    projected_tests()
