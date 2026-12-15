"""Growing matched shell. Exact rational bounds and independent finite tests."""
from fractions import Fraction as F
import numpy as np


def interval():
    # r=sin^2(pi/64), bounded by alternating sine sums at bounds on pi.
    a, b = F('3.14159265358979')/64, F('3.14159265358980')/64
    lo = a-a**3/6+a**5/120-a**7/5040
    hi = b-b**3/6+b**5/120
    return lo**2, hi**2


def aligned(r, B):
    """Mean / f and post-epoch occupation of the flat direction / f."""
    y, w = 0., 0.
    for b in range(B+1):
        k = 2**b
        w /= 2
        increase = (1-w)*(-np.expm1(k*np.log1p(-r)))
        y += increase
        w += increase
    return y, w


def sweep(r, B):
    k = 2**B
    return k*r*(1-((1-r)/2)**(B+1))/(1-(1-r)/2)


def randomized(r, B):
    y = 0.
    for b in range(B+1):
        k = 2**b
        y += (k-y)*(-np.expm1(k*np.log1p(-r/k)))
    return y


def matrices(r, B, same):
    """Traced covariance, without using the scalar recurrences."""
    c = np.zeros((1,1))
    h = np.ones((1,1))
    for b in range(B+1):
        k = 2**b
        if b:
            c = np.pad(c, [(0,k//2),(0,k//2)])
            h = np.block([[h,h],[h,-h]])/np.sqrt(2)
        for u in h:
            if same:
                u = h[0]
            p = np.outer(u,u)
            a = np.eye(k)+(np.sqrt(1-r)-1)*p
            c = a @ c @ a + r*p
        target = aligned(r,b)[0] if same else sweep(r,b)
        np.testing.assert_allclose(c.trace(), target, atol=2.e-11, rtol=0.)
    return c


def check_random(r):
    # Enumerate every sign vector at each size and average its action.
    c = np.zeros((1,1))
    for b in range(4):
        k = 2**b
        if b:
            c = np.pad(c, [(0,k//2),(0,k//2)])
        u = (2*np.array(list(np.ndindex((2,)*k)))-1)/np.sqrt(k)
        p = u[:,:,None]*u[:,None,:]
        a = np.eye(k)+(np.sqrt(1-r)-1)*p
        for _ in range(k):
            c = (a @ c @ a + r*p).mean(axis=0)
        np.testing.assert_allclose(c.trace(), randomized(r,b), atol=2.e-12, rtol=0.)


def checks():
    a,b = interval()
    assert F('.00240763666') < a < b < F('.00240763667')
    assert F('.00480370') < 2*a/(1+a) < 2*b/(1+b) < F('.00480372')
    for r in [np.sin(np.pi/64)**2, .5]:
        print('r, epoch, slots, aligned, swept, average random, aligned upper')
        for epoch in (4, 10, 15, 20):
            y,w = aligned(r,epoch)
            assert y <= 1+epoch/2+1.e-12
            print(r, epoch, 2**epoch, y, sweep(r,epoch), randomized(r,epoch), 1+epoch/2)
        for same in (True, False):
            c = matrices(r,6,same)
            assert np.linalg.eigvalsh(c).min() > -1.e-12
            assert np.linalg.eigvalsh(c).max() < 1+1.e-12
        check_random(r)
    # At epoch 20 the density is above the rounded margin, the bound uses
    # a geometric tail estimate after 21 terms.
    assert 2*a/(1+a)*(1-F(1,2)**21)*2**20 > 5037


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    checks()
