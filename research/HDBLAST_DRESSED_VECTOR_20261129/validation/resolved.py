"""Direct continuous-energy reference for testing the two tabulated J=1 prescriptions."""
import importlib.util

import numpy as np
from scipy.special import roots_legendre

# Use fixed angles to probe the high-energy forward peak at several physical widths.
EDGES = np.array([-1., -.5, 0., .5, .9, .99, .999, .9999, 1.])
NAMES = ("product_of_phases", "summed_K")


def module(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


class Reference:
    def __init__(self, parent):
        self.spin = module(parent/"spin"/"waves.py")
        self.repair = module(parent/"repair"/"repair.py")
        self.orthogonal = module(parent/"repair"/"orthogonal.py")
        self.projection = self.spin.Projection(24, 1)
        self.fine = self.spin.Projection(32, 1)

    def correction(self, x, projection):
        pole, background, _ = projection.matrices(x)
        old = pole[1] + background[1]
        # Polar decomposition and direct K eigenphases are independent of the
        # live table generator's rank-one inverse and spectral background phases.
        if x >= .04:
            completed = self.orthogonal.transforms(pole[1], background[1], x, self.spin)
            return np.stack([completed[name]-old for name in NAMES])
        # At threshold, subtracting two entire S matrices would lose the
        # correction to roundoff. Take the difference of their rational forms.
        b = background[1].real
        p = pole[1]
        y = self.spin.WIDTH*(x*x+2*self.spin.m**2)*np.sqrt(1-4*self.spin.m**2/(x*x))
        d = (x*x-1)/y
        projector = (p/self.spin.pole_eigenvalue(x)).real
        k = b-projector/d
        eye = np.eye(4)
        def squared_remainder(a):
            return 1j*np.linalg.solve(eye-1j*a, a@a)
        eig, vectors = np.linalg.eigh(b)
        u_minus_one = (vectors*np.expm1(1j*np.arctan(eig)))@vectors.T
        phase = squared_remainder(b) + u_minus_one@p + p@u_minus_one + u_minus_one@p@u_minus_one
        cayley = squared_remainder(k) - 1j*projector/(d*(d+1j))
        return np.stack([phase,cayley])

    def differentials(self, x, z, correction):
        """Return d(sigma M²)/dz per channel at the given physical pair energy."""
        s = x*x
        beta = np.sqrt(1-4*self.spin.m**2/s)
        original = self.repair.differential(self.spin, x, z)
        rotation = np.stack([[self.spin.wigner(1, hi, hf, z)
                              for hi in self.spin.LAMBDA] for hf in self.spin.LAMBDA])
        restored = (original[None] + (48*np.pi/beta) *
                    np.moveaxis(rotation,-1,0)[None] * correction[:,None])
        return np.sum(abs(restored)**2, axis=(-2,-1))/(128*np.pi*s)


def quadrature(x, daughter, n):
    r = (x*x-4*daughter*daughter)/2
    nodes, weights = roots_legendre(n)
    z = np.zeros((len(EDGES)-1,n))
    w = np.zeros_like(z)
    for i, (left,right) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        # z=1-(exp(y)-1)/r, Jacobian |dz/dy|=exp(y)/r.
        a, b = np.log1p(r * np.array([1-right, 1-left]))
        y = (a+b)/2 + (b-a)*nodes/2
        z[i] = 1-np.expm1(y)/r
        w[i] = np.exp(y)/r * weights*(b-a)/2
    return z,w


def benchmarks(xmin):
    resonance = np.array([.90,.97,.9785169268076412,.9829594597352044,.9865034769975528,
                          .995,1.,1.005,1.0179,1.03,1.1])
    return np.unique(np.r_[xmin*(1+1e-8), xmin*(1+.01), np.geomspace(xmin*1.23,.59,17),
                           np.linspace(.611,.9527,9), np.linspace(.96431,1.03817,35),
                           np.geomspace(1.04623,240.,42), resonance, 71.8311, 117., 256.])


def probes(x, daughter):
    r = x*x-4*daughter*daughter
    transfer = 1-2*np.geomspace(.0001,50,25)/r
    near_edges = np.r_[-1.+np.geomspace(1e-12,.02,16), 1.-np.geomspace(1e-12,.02,16)]
    return np.unique(np.r_[EDGES, near_edges, np.linspace(-1,1,21),
                           transfer[(transfer>=-1)&(transfer<=1)]])


def moments(values,z,w):
    total = (values*w).sum(axis=(-1,-2))
    transport = (values*w*1.5*(1-z*z)).sum(axis=(-1,-2))
    bins = (values*w).sum(axis=-1)/total[:,None]
    return total,transport,bins
