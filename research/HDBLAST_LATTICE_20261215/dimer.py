"""Two sites and one undirected bond. Direct CAR and hard-core evolution."""
import os
for setting in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[setting] = "1"

from math import cos, sin, sqrt
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

T = 9.7
A, C, D = 0, 1, 2
I = np.eye(2)
SITES = (0, 1)
FLAVORS = (0, 1)


def mode(x, species, flavor):
    return 6*x + 2*species + flavor


def number(bits, x, species, flavor):
    return (bits >> mode(x, species, flavor)) & 1


def act(bits, operations):
    """Apply in right-to-left action order. +1 creates, -1 annihilates."""
    sign = 1
    for op, j in operations:
        bit = 1 << j
        if bool(bits & bit) != (op == -1):
            return None, 0
        if (bits & (bit-1)).bit_count() % 2:
            sign = -sign
        bits ^= bit
    return bits, sign


def allowed(bits):
    # A hard-core boson is present iff its local donor mode is empty.
    return (all(sum(number(bits,x,p,i) for x in SITES for p in (A,C,D)) == 2
                for i in FLAVORS)
            and all(number(bits,x,D,0) == number(bits,x,D,1) for x in SITES))


def model(s):
    phi_cos = 2*s-1
    phase = complex(phi_cos, sqrt(1-phi_cos**2))
    u = (np.array([[1, 1], [1, -1]])/sqrt(2),
         np.array([[1, phase.conjugate()], [phase, -1]])/sqrt(2))
    states = [b for b in range(1 << 12) if allowed(b)]
    idx = {b: j for j, b in enumerate(states)}
    assert len(states) == 69
    start = sum(1 << mode(x,A,i) for x in SITES for i in FLAVORS)
    psi = np.zeros((4*len(states),4), complex)
    psi[4*idx[start]:4*idx[start]+4] = np.eye(4)
    terms = [[], [], []]  # conversion, scattering, hopping
    data = []

    def edge(kind, seq, mem):
        target, sign = act(bits, seq)
        if sign:
            terms[kind].append((idx[target], idx[bits], sign*mem))

    for bits in states:
        a, c, d = (sum(number(bits,x,p,i) for x in SITES for i in FLAVORS)
                   for p in (A,C,D))
        b = 4-a
        assert b == c+d and 2*a+b+c+d == 8
        odd = sum(number(bits,1,p,i) for p in (A,C,D) for i in FLAVORS)
        displaced = any(sum(number(bits,0,p,i) for p in (A,C,D)) != 1
                        for i in FLAVORS)
        data.append((b/4, (b+c+d)/8, (8-2*a)/8, displaced, d/4,
                     (-1)**(odd+b+d//2), (-1)**odd))
        for x in SITES:
            for i in FLAVORS:
                # b^dagger contributes unit amplitude on the allowed initial bit.
                edge(0, [(-1,mode(x,A,i)), (1,mode(x,C,i))],
                     np.kron(u[i],I) if x == 0 else np.kron(I,u[i]))
            edge(1, [(-1,mode(x,C,0)), (-1,mode(x,C,1)),
                     (1,mode(x,D,1)), (1,mode(x,D,0))], np.eye(4))
        for i in FLAVORS:
            edge(2, [(-1,mode(1,C,i)), (1,mode(0,C,i))], np.eye(4))

    def assemble(blocks):
        rows, cols, vals = [], [], []
        for k, j, block in blocks:
            row, col = np.nonzero(block)
            rows.extend(4*k+row)
            cols.extend(4*j+col)
            vals.extend(block[row,col])
        lower = sparse.csr_matrix((vals,(rows,cols)), shape=(len(psi),)*2)
        return lower + lower.conj().T

    V, S, K = map(assemble, terms)
    measures = np.repeat(np.array(data).T, 4, axis=1)
    parity, gauge = map(sparse.diags, measures[-2:])
    for op in (V,S,K):
        assert (op-op.conj().T).nnz == 0 and (parity@op+op@parity).nnz == 0
        assert (gauge@op - (-1 if op is K else 1)*op@gauge).nnz == 0
    assert np.allclose(K@psi, 0)
    return psi, V, S, K, measures[:-2]


def local(t, s, ell):
    """Single-site solution from the two even amplitudes."""
    L = ell**2
    gap = sqrt(L*L+16*s*s)
    plus, minus = (sqrt(2+(L+sign*gap)/2) for sign in (1,-1))
    a, b = cos(t*plus), cos(t*minus)
    z0 = ((1-L/gap)*a+(1+L/gap)*b)/2
    z2 = 2*s*(a-b)/gap
    zd = 2*s*ell*(sin(t*plus)/plus-sin(t*minus)/minus)/gap
    return (1-z0*z0+z2*z2+zd*zd)/2


def run(system, s, ell, J):
    initial, V, S, K, measure = system
    interaction = V+ell*S
    h = interaction+J*K  # The conserved rest mass contributes a global phase.
    psi = expm_multiply((-1j*T)*h, initial)
    np.testing.assert_allclose(psi.conj().T@psi, np.eye(4), atol=3e-12, rtol=0)
    if J == .01:
        energies, basis = np.linalg.eigh(h.toarray())
        replay = basis @ (np.exp(-1j*T*energies)[:,None]*(basis.conj().T@initial))
        np.testing.assert_allclose(psi,replay,atol=3e-12,rtol=0)
    weights = np.sum(abs(psi)**2, axis=1)/4
    f, rest, lost, moved, diverted = measure@weights

    def mean(op, wave=psi):
        z = np.vdot(wave,op@wave)/4
        assert abs(z.imag) < 1e-12
        return z.real

    # Work is measured at both discontinuities, in units of initial energy 8.
    work = (mean(interaction,initial)-mean(interaction))/8
    hop = mean(K)
    retained = rest + J*hop/8
    residual = max(abs(work-(retained-lost)), abs(mean(h)), abs(work), abs(hop))
    assert residual < 3e-12 and abs(f-lost) < 1e-13
    if J == 0:
        assert abs(f-local(T,s,ell)) < 3e-12 and moved < 1e-25
    else:
        assert moved > 1e-7
    assert (diverted > 1e-7 if ell else diverted < 1e-25)
    return np.array([retained,lost,moved,diverted]), residual


def main():
    worst = 0.
    print("row |J| ell F_out F_lost P_displaced N_d/4")
    for name, s in (("A",.75),("B",.25)):
        system = model(s)
        for j in (0.,.01,.02):
            row = []
            for ell in (0,1):
                result, err = run(system,s,ell,j)
                worst = max(worst,err)
                if j:
                    other, err = run(system,s,ell,-j)
                    worst = max(worst,err)
                    np.testing.assert_allclose(other,result,rtol=0,atol=3e-12)
                print(name,j,ell,*(f"{q:.10f}" for q in result))
                row.append(result)
            gain = row[1][0]-row[0][0]
            print("gain",name,j,f"{gain:+.10f}")
            assert (gain > .578 if name == "A" else gain < -.582)
    print(f"max absolute hopping, work and conservation residual {worst:.3g}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
