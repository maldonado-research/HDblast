"""Independent time and group quadrature. Vary just the phase of the n=1 squeeze."""
from pathlib import Path
import sys
import numpy as np
from scipy.fft import dst
from scipy.special import roots_legendre
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rates import histories, save_check, rows, root, unit


def integrate(z, L, count):
    # Exact SU(2) class integral for polynomials up to degree 4(M-1).
    n = np.arange(1.,len(z)+1.)
    size = 2*len(z)
    sn = np.sin(np.arange(1,size)*np.pi/size)
    x,w = roots_legendre(count)
    s = (1+x)/2
    weights = L/2*w*140*(s*(1-s))**3
    p = np.exp(1j*L*(s[:,None]-1)*n)
    modes = (p+p.conj()*z.conj())/np.sqrt(1-abs(z)**2)
    total = np.zeros((2,2),complex)
    p0 = 0.j
    for i in range(count):
        # F_n(t_i) conj(F_n(t_j)) for every j, n. Keep the n=1 leg separate.
        c = modes[i]*modes.conj()
        c[:,0] = 0.
        C = dst(c,type=1,n=size-1,axis=1)/2
        cube = (C**3/sn).sum(axis=1)*(2/size)
        phi = np.stack([p[:,0],p[:,0].conj()],axis=1)
        total += weights[i]*np.outer(phi[i], (weights*cube) @ phi.conj())
        v = dst(p[i]*p.conj(),type=1,n=size-1,axis=1)/2
        p0 += weights[i]*np.sum(weights*((v**4/sn**2).sum(axis=1)*(2/size)))
    G = total*2/(3*unit**2)
    assert np.allclose(G,G.conj().T,rtol=1e-10,atol=1e-14) and min(np.linalg.eigvalsh(G))>0
    a = abs(z[0])
    D = 1-a*a
    center = (G[0,0].real + a*a*G[1,1].real)/D
    radius = 2*a*abs(G[0,1])/D
    cross = 2*(z[0]*G[0,1]).real/D
    assert abs(p0.imag) < 1e-10*p0.real
    return np.array([center+cross,center-cross,center-radius,center+radius,p0.real/(6*unit**2)])


def main():
    out = []
    for grid,src,case,r,L,z in histories():
        q, = [x for x in rows(root/"switching.csv") if (x["grid"],x["src"],x["case"],int(x["cutoff"]))==(grid,src,case,len(z))]
        order = int(40+1.4*len(z)*L)
        data = integrate(z,L,order)
        assert np.allclose(integrate(z,L,order+17),data,rtol=2e-9,atol=3e-13)
        full,flip,lo,hi,p0 = data
        assert np.isclose(full,float(q["odd_full"]),rtol=2e-10,atol=1e-14)
        assert np.isclose(p0,float(q["vacuum_p"]),rtol=2e-10,atol=1e-14)
        assert 0 < lo <= full < float(q["odd_vacuum"]) < flip <= hi
        out.append(dict(grid=grid,src=src,case=case,order=order,original=full,flipped=flip,
                        minimum=lo,maximum=hi,ratio=flip/full,vacuum_p=p0))
        print(src,case,flip/full,flush=True)
    save_check("rotation.csv",out)


if __name__=="__main__":
    main()
