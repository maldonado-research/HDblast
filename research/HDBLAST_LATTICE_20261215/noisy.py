"""Independent memory resets on a two-site, single-bond quantum system."""
from pathlib import Path
from runpy import run_path
from math import sqrt

base = run_path(str(Path(__file__).with_name("dimer.py")))
import numpy as np
from scipy import sparse
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

T = base["T"]
J = .005
I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])


def rotations(s):
    u = (Z+X)/sqrt(2)
    v = (Z+(2*s-1)*X+sqrt(1-(2*s-1)**2)*Y)/sqrt(2)
    return u, v


def local(s, ell, r):
    """Single-site complex Liouvillian from all four Pauli conjugations."""
    u, v = rotations(s)
    H = np.zeros((10,10),complex)
    for k, j, a in ((1,0,u), (2,0,v), (3,1,v), (3,2,u), (4,3,ell*I)):
        H[2*k:2*k+2,2*j:2*j+2] = a
    H += H.conj().T
    G = -1j*(np.kron(H,np.eye(10))-np.kron(np.eye(10),H.T))
    for a in (I,X,Y,Z):
        p = np.kron(np.eye(5),a)
        G += (r/4)*(np.kron(p,p.conj())-np.eye(100))
    rho = np.diag([.5,.5]+8*[0.])
    result = (expm(T*G)@rho.ravel()).reshape(10,10)
    assert abs(result.trace()-1) < 1e-12 and abs(np.trace(result@H)) < 1e-12
    return np.repeat([0,.5,.5,1,1],2)@result.diagonal().real


def reset(n, bit):
    """Projection on one maximally mixed memory bit in row-major coordinates."""
    i, j = np.divmod(np.arange(n*n), n)
    match = ((i^j)&bit) == 0
    same = i[match]*n+j[match]
    flip = (i[match]^bit)*n+(j[match]^bit)
    p = sparse.csr_matrix((np.full(2*len(same),.5),
                           (np.r_[same,same],np.r_[same,flip])),shape=(n*n,n*n))
    assert (p-p.T).nnz == (p@p-p).nnz == 0
    return p


def check_action(L,D,rot,h):
    # Test the full action in the original complex basis on a pure probe.
    n = len(h)
    z = np.arange(n)
    wave = np.exp(1j*z**2)/sqrt(n)
    rho = np.outer(wave, wave.conj())
    seed = (rot.conj().T@rho@rot).ravel()
    coherent = rot@(L@seed).reshape(n,n)@rot.conj().T
    noisy = rot@(D@seed).reshape(n,n)@rot.conj().T
    target = -2*rho
    for p in (I,X,Y,Z):
        for block in (np.kron(p,I), np.kron(I,p)):
            u = np.kron(np.eye(n//4),block)
            target += (u@rho@u.conj().T)/4
    assert np.max(abs(coherent+1j*(h@rho-rho@h))) < 1e-12
    assert np.max(abs(noisy-target)) < 1e-12


def dimer(system, s, ell, j):
    initial, V, S, K, measures = system
    # At J=0 retain only configurations with the original local flavor charges.
    mask = (measures[3] == 0) if j == 0 else np.ones(len(initial),bool)
    n = int(mask.sum())
    assert n == (100 if j == 0 else 276)
    interaction = V + ell*S
    h = interaction+j*K
    assert h[mask,:][:,~mask].nnz == 0
    h = h[mask,:][:,mask].toarray()
    occ = measures[:,mask]
    q = initial[mask]
    rho0 = q @ q.conj().T / 4
    # Both memory rotations can be brought into the real xz plane.
    u,v = rotations(s)
    B = np.linalg.eigh(u)[1][:,::-1].astype(complex)
    cross = (B.conj().T@v@B)[0,1]
    B[:,1] *= cross.conjugate()/abs(cross)
    assert np.max(abs(B.conj().T@v@B - (s*Z+sqrt(1-s*s)*X))) < 1e-13
    # Give odd occupation parity a phase i. This makes -iH real antisymmetric.
    bits = [b for b in range(1<<12) if base["allowed"](b)]
    odd = np.array([(b>>6).bit_count() for b in bits])[mask[::4]]
    exponent = odd + np.rint(4*occ[0,::4]+2*occ[4,::4]).astype(int)
    rot = np.kron(np.diag((1j)**(exponent%2)), np.kron(B,B))
    a = -1j*rot.conj().T@h@rot
    assert np.max(abs(a.imag)) < 1e-13 and np.max(abs(a+a.T)) < 1e-13
    a = a.real
    a[abs(a)<1e-14] = 0
    a = sparse.csr_matrix(a)
    # L rho = a rho + rho a^T for the coherent part.
    eye = sparse.eye(n)
    L = sparse.kron(a,eye,format="csr") + sparse.kron(eye,a,format="csr")
    D = reset(n,1)+reset(n,2)-2*sparse.eye(n*n,format="csr")
    check_action(L,D,rot,h)
    seed = (rot.conj().T@rho0@rot).real.ravel()
    trace = np.eye(n).ravel()
    assert np.max(abs(D@trace))+np.max(abs(L@trace)) < 1e-13
    for r in (.1,1.):
        v = expm_multiply(T*(L+r*D),seed)
        rho = rot@v.reshape(n,n)@rot.conj().T
        eig = np.linalg.eigvalsh(rho)
        assert eig[0] > -1e-11 and np.max(abs(rho-rho.conj().T)) < 1e-11
        f, rest, loss, move, diverted = occ@rho.diagonal().real
        hop = np.trace(K[mask,:][:,mask]@rho)
        work = np.trace(interaction[mask,:][:,mask]@(rho0-rho))/8
        reset_power = -r*np.trace(V[mask,:][:,mask]@rho)/8
        out = rest+j*hop.real/8
        residual = max(abs(rho.trace()-1),abs(hop),abs(work),abs(reset_power),
                       abs(out-loss-work),abs(out-f))
        assert residual < 1e-11
        if j == 0:
            err = abs(out-local(s,ell,r))
            assert err < 1e-11 and move == 0
            residual = max(residual,err)
        else:
            assert move > 1e-7
        yield r, out, move, diverted, residual


def main():
    worst = 0.
    print("row J ell r F_out P_displaced N_d/4")
    for tag,s in (("A",.75),("B",.25)):
        system = base["model"](s)
        for j in (0.,J):
            gains = {}
            for ell in (0,1):
                for r,out,move,diverted,resid in dimer(system,s,ell,j):
                    print(tag,j,ell,r,*(f"{a:.10f}" for a in (out,move,diverted)),flush=True)
                    worst = max(worst,resid)
                    gains[r] = gains.get(r,0)+(2*ell-1)*out
            assert (.345 < gains[.1] < .346 if tag == "A" else -.281 < gains[.1] < -.280)
            assert .094 < gains[1.] < .103
            for r,g in gains.items():
                print("gain",tag,j,r,f"{g:+.10f}")
    print("largest diagnostic residual",worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
