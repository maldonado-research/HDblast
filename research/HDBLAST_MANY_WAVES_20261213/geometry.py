"""Independent numerical diagnostics of the angular weight."""
import numpy as np
from scipy.special import comb
npt=257
x,w=np.polynomial.legendre.leggauss(36)
chi=2*np.pi*np.arange(npt)/npt
rng=np.random.default_rng(82)
for M in range(2,6):
    j=np.arange(1,M+1)
    s=(2*j+1)*comb(2*j,j)/((j+1)*4**j)
    a=np.where(j==M,1,1.3)
    z=np.exp(1j*j[:,None]*chi)
    yz=np.exp(1j*(j[:,None]-1)*chi)
    gram=np.zeros((2*M,2*M))
    for xx,ww in zip(x,w):
        b=xx*np.sqrt(2*s)*j*np.sqrt(1-xx**2)**(j-1)
        v=np.r_[b[:,None]*yz,-1j*b[:,None]*yz]
        p=np.sqrt(2*s)*np.sqrt(1-xx**2)**j
        u=np.r_[p[:,None]*z.real,p[:,None]*z.imag]
        gram+=ww/(2*npt)*((v@v.conj().T).real+u@u.T)
    assert np.max(np.abs(gram-np.eye(2*M)))<1e-12
    print('M',M,'gram error',np.max(np.abs(gram-np.eye(2*M))))
    for q in range(30):
        b=rng.normal(size=M)+1j*rng.normal(size=M)
        lg=np.real(np.sqrt(2*a)*b.conj()@z)
        weight=1+.6*np.cos(2*M*chi-2*np.angle(b[-1]))
        assert abs(np.mean(lg**2*weight)-1.3*np.sum(abs(b)**2))<1e-11
        B=abs(np.sqrt(a)*rng.normal(size=M)*j@yz)**2
        assert abs(np.mean(B*weight**(7/3))-np.mean(B)*np.mean(weight**(7/3)))<1e-10
print('Every angular comparison passed.')
