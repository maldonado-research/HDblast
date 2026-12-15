"""Finite Fock-space and spinor checks for vertex.md. NumPy only."""
import numpy as np
from numpy.linalg import eigh, eigvalsh, norm

I2 = np.eye(2)


def adj(A):
    return A.conj().T


def comm(A, B):
    return A@B-B@A


def check_zero(A, tol=3e-12):
    assert norm(A) < tol, norm(A)


def annihilator(slot, fermions=6, bosons=3):
    # Jordan-Wigner signs, then a truncated oscillator.
    lower = np.array([[0., 1.], [0., 0.]])
    signs = np.diag([1., -1.])
    op = np.ones((1,1))
    for j in range(fermions):
        op = np.kron(op, signs if j < slot else lower if j == slot else I2)
    return np.kron(op, np.eye(bosons))


def quadratic(modes, matrix):
    return sum(matrix[j,k]*(adj(left)@right)
               for j,left in enumerate(modes)
               for k,right in enumerate(modes) if matrix[j,k] != 0)


def projector(row):
    return I2-np.outer(row.conj(), row)/np.vdot(row,row)


def spinor(momentum, masses, helicity):
    h = np.hypot(momentum, masses)
    big = np.sqrt((h+momentum)/(2*h))
    small = masses/np.sqrt(2*h*(h+momentum))
    right, left = (big,small) if helicity == 1 else (small,big)
    return h, right, left


def spinor_check():
    # Check the positive and negative columns and their free connection.
    for lam in (-1,1):
        for mass in (.0095,.01,.0105):
            for p in (0.,1e-5,.01,.5,20.):
                def rotation(momentum):
                    _, c, s = spinor(momentum,mass,lam)
                    return np.array([[s,-c],[c,s]])
                U = rotation(p)
                h = np.hypot(p,mass)
                H = np.array([[-lam*p,mass],[mass,lam*p]])
                check_zero(adj(U)@U-I2)
                check_zero(adj(U)@H@U-np.diag([h,-h]))
                dt = 1e-5
                derivative = (rotation(p*np.exp(-dt))-rotation(p*np.exp(dt)))/(2*dt)
                gamma = -lam*p*mass/(2*h*h)
                check_zero(adj(U)@derivative-np.array([[0,-gamma],[gamma,0]]),5e-11)


def static_check(lam):
    # Toy parameters in units of m, chosen for a visible change in occupation.
    p = .012
    masses = np.array([.0095,.0105])
    h, c, s = spinor(p,masses,lam)
    Y = np.array([1.,np.exp(.7j)])
    lead, hole = Y*c, Y*s
    Q, R = projector(lead), projector(hole)
    modes = [annihilator(j) for j in range(6)]
    a, b, (l0,l1) = modes[:2], modes[2:4], modes[4:]
    bos = np.kron(np.eye(64),np.diag(np.sqrt([1.,2.]),1))
    nb, n0, n1 = adj(bos)@bos, adj(l0)@l0, adj(l1)@l1
    nambu = a+[adj(t) for t in b]
    Da = quadratic(a,Q)
    Db = quadratic(b,R.T)
    number = quadratic(a+b,np.eye(4))
    charge = quadratic(a+b,np.diag([1,1,-1,-1]))+n0+n1
    Hfree = quadratic(a,np.diag(h))+quadratic(b,np.diag(h))
    Hvis = (.019*n0+.014*n1+.006*nb+.008*(adj(l0)@l1+adj(l1)@l0)
            +.011*n0@n1+.004*n1@nb)
    row = np.r_[lead,hole]
    psi = sum(w*op for w,op in zip(row,nambu))
    term = .03*adj(l0)@psi@(bos+adj(bos))
    portal = term+adj(term)
    H = Hfree+Hvis+portal
    check_zero(H-adj(H))
    check_zero(comm(charge,H))
    assert norm(comm(number,portal)) > .1
    assert norm(comm(quadratic(b,Q.T),portal)) > .001
    # An extra row with independent flavour dependence violates the identity.
    extra = adj(l1)@a[0]@adj(bos)
    assert norm(comm(Da,extra+adj(extra))) > .1
    for dark in (Da,Db):
        check_zero(comm(dark,portal))
        check_zero(comm(dark,Hvis))
        check_zero(comm(dark,H)-comm(dark,Hfree))
        assert norm(comm(dark,Hfree)) > .0001

    # Resolve full unitary dynamics in a fixed total-charge sector. No
    # mean-field or factorization assumption is used for the initial state.
    sector = np.flatnonzero(np.diag(charge)==1)
    def restrict(op):
        return op[np.ix_(sector,sector)]
    energy, basis = eigh(restrict(H))
    gen = np.random.default_rng(1729)
    initial = gen.normal(size=len(sector))+1j*gen.normal(size=len(sector))
    initial /= norm(initial)
    changes = []
    for t in (0.,12.,37.,96.):
        state = basis@(np.exp(-1j*energy*t)*(adj(basis)@initial))
        def mean(op):
            return np.vdot(state,restrict(op)@state).real
        changes.append([mean(number),mean(Da),mean(Db)])
        for ops, dark, Q0 in ((a,Da,Q),(b,Db,R.T)):
            F = np.array([[np.vdot(state,restrict(adj(y)@x)@state)
                           for y in ops] for x in ops])
            assert eigvalsh(F).min() > -1e-12
            assert eigvalsh(F).max() < 1+1e-12
            expected = -1j*np.trace(Q0@comm(np.diag(h),F))
            assert abs(mean(1j*comm(H,dark))-expected) < 1e-12
    spans = np.ptp(np.array(changes),axis=0)
    assert spans[0] > .001 and min(spans[1:]) > 1e-6
    print('helicity', lam, 'total, particle-dark, antiparticle-dark spans',spans)

    # Check the corrected operator identity from connection.md in the
    # very same Fock representation, including the hole transposition.
    omega = 1e-5
    gamma = np.diag(-lam*p*masses/(2*h*h))
    h = np.diag(h)
    inv_h = np.diag(1/np.diag(h))
    Z = np.zeros((2,2))
    D = np.block([[Q,Z],[Z,-R]])
    B = omega*gamma@inv_h
    K = 1j*np.block([[Z,Q@B@R],[-R@B@Q,Z]])
    H0 = np.block([[h,Z],[Z,-h]])/omega
    V = 1j*np.block([[Z,gamma],[-gamma,Z]])
    residual = Q@gamma@(I2-R)+(I2-Q)@gamma@R
    residual -= comm(h,Q)@gamma@inv_h@R+Q@gamma@inv_h@comm(R,h)
    target = np.block([[Z,residual],[adj(residual),Z]])
    check_zero(1j*(comm(V,D)+comm(H0,K))-target)
    check_zero(quadratic(nambu,D)+np.eye(len(H))-Da-Db)
    check_zero(comm(quadratic(nambu,K),portal))


def jump_check():
    # Independent pairing, survival and dark bases for two charge sectors.
    gen = np.random.default_rng(1776)
    n, bright = 9, 2
    f = (n-bright)/n
    def unitary():
        return np.linalg.qr(gen.normal(size=(n,n))+1j*gen.normal(size=(n,n)))[0]
    def rotate(U, A):
        return U@A@adj(U)
    eye = np.eye(n)
    for prob in (0.,.25,.5,.999,1.):
        occ = [rotate(unitary(),np.diag(gen.random(n))) for _ in range(2)]
        total = sum(np.trace(A).real for A in occ)/2
        dark, final, lower = 0., 0., 0.
        for i in range(2):
            P = rotate(unitary(),np.diag([1.]*bright+[0.]*(n-bright)))
            Q = eye-P
            survive = rotate(unitary(),occ[i])
            partner = rotate(unitary(),occ[1-i].T)
            after = (1-prob)*survive+prob*(eye-partner)
            dark += np.trace(Q@after).real/2
            final += np.trace(after).real/2
            lower += ((1-prob)*np.trace(Q@survive)+prob*np.trace(P@partner)).real/2
        lower += prob*(2*f-1)*total
        assert abs(final-total-prob*(n-2*total)) < 1e-12
        assert abs(dark-f*(final-total)-lower) < 1e-12 and lower >= 0
    # Coherent counterexample in one occupied bright pair.
    alpha, theta = np.pi/8, np.pi/4
    prob = np.sin(theta)**2
    gap = (n-bright)*prob-f*((n-1)*prob+np.sin(alpha+theta)**2-np.sin(alpha)**2)
    assert abs(gap-f*(1-np.sqrt(2))/2) < 1e-12 and gap < 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    spinor_check()
    jump_check()
    for helicity in (1,-1):
        static_check(helicity)
    print('Spinor, commutator, Pauli jump and particle-hole checks passed.')
