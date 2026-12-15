"""Independent unitary check by exact subflows and Fejer quadrature.

Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B independent.py.
Each row uses a single input parent. Convergence checks are numerical.
"""
from math import expm1, pi, sqrt
import numpy as np
from scipy.fft import dst

E = .5
Q = E*sqrt(.9996)
U = 2*expm1(.0005)/(20*5.1e-7)
LAMBDA = np.array([.005, .015, .005, .015])


def spectrum(n, cutoff):
    """Fejer's second rule on either side of the taper onset."""
    j = np.arange(1, n+1)
    theta = j*pi/(n+1)
    # Integrate the Chebyshev U_{j-1} basis, whose integral is 2/j for
    # j odd and zero for j even. SciPy's type-I sine transform includes 2.
    weight = 2*np.sin(theta)*dst((j % 2)/j, type=1)/(n+1)
    assert min(weight) > 0 and abs(weight.sum()-2) < 1e-14
    x = np.cos(theta)
    gap = cutoff/4*np.r_[1-x, 3-x]
    taper = np.r_[np.ones(n), np.sin((1+x)*pi/4)**2]
    measure = cutoff/4*np.tile(weight, 2)
    v = taper*np.sqrt(measure*(2*Q+gap)/(2*pi*(E+Q)))
    return gap-(E-Q), v


def stages(steps):
    """Raise symmetric splitting from order 2 to 8 by triple composition."""
    # At each level sum the times to one and cancel the leading odd
    # local error via 2*a**power + (1-2*a)**power = 0.
    weights = np.array([1.])
    for power in (3, 5, 7):
        a = 1/(2-2**(1/power))
        weights = np.concatenate([a*weights, (1-2*a)*weights, a*weights])
    # Negative stages use smooth continuation of sin^2 at both boundaries.
    right = (np.arange(steps)[:, None]+np.cumsum(weights)).ravel()/steps
    right[-1] = 1.
    left = np.r_[0., right[:-1]]
    # A stage begins and ends with a half drift. Merge adjacent drifts.
    half = U*weights/(2*steps)
    stride = np.r_[half[0]+half[-1], half[1:]+half[:-1]]
    # Integrate sin^2 exactly over each signed interval and compute its
    # endpoint change separately for the work quadrature.
    halfpulse = (right-left)*U/2
    sine = np.sin(pi*(left+right))
    window = halfpulse*(1-np.cos(pi*(left+right))*np.sinc(right-left))
    change = sine*np.sin(pi*(right-left))
    return half[0], stride, np.column_stack([2*halfpulse]*2+[window]*2), change


def check(n, steps, cutoff, omega=0.):
    """Return four rows and balance checks with optional battery release omega.

    With a release, both excess columns include the battery's loss of omega
    per conversion. Add omega to recover the daughter energy shift alone.
    """
    detune, v = spectrum(n, cutoff)
    detune = detune-omega
    length = np.linalg.norm(v)
    axis = v/length
    coupling = length*LAMBDA
    first, stride, area, change = stages(steps)
    # Each column is one (switch, strength) case. Only the parent and
    # the component parallel to axis rotate during the coupling subflow.
    angle = area*coupling
    off = -1j*np.sin(angle)
    diagonal = -2*np.sin(angle/2)**2
    phase = np.exp(-1j*np.outer(stride, detune))
    end = np.exp(-1j*first*detune)
    pairs = np.zeros((len(v), 4), complex)
    parent = np.ones(4, complex)
    work = np.zeros(4)
    for i in range(len(area)):
        # The initial drift acts on a zero pair amplitude.
        pairs *= phase[i % len(stride), :, None]
        component = axis@pairs
        # Work integrates w'(t) <V> exactly on this subflow since V
        # commutes with w(t)V. Drift leaves the clock and work fixed.
        work[2:] += change[i]*(2*coupling[2:])*(parent[2:].conj()*component[2:]).real
        increment = off[i]*parent + diagonal[i]*component
        parent += diagonal[i]*parent + off[i]*component
        pairs += axis[:, None]*increment
    pairs *= end[:, None]
    probability = abs(pairs)**2
    total = probability.sum(axis=0)
    free = detune@probability
    interaction = 2*LAMBDA*(parent.conj()*(v@pairs)).real
    interaction[2:] = 0.  # The pulse ends at zero.
    norm_error = max(abs(total+abs(parent)**2-1))
    energy_error = max(abs(free+interaction-work))
    # First-order centered amplitudes by a sum of frequency shifts.
    z = U*detune/(2*pi)
    plain = np.sinc(z)
    driven = plain/2+(np.sinc(z-1)+np.sinc(z+1))/4
    profile = np.column_stack([plain]*2+[driven]*2)
    born = (U*v[:, None]*profile*LAMBDA)**2
    estimate = born.sum(axis=0)
    result = np.column_stack((total, free/total, interaction/total, work/total,
                              total/estimate, (detune@born)/estimate))
    return result, norm_error, energy_error


# Rounded external checkpoints for P and excess/P from the separate
# 176-node-per-panel Gauss and DOP853 integration. The order within
# each cutoff is constant then driven, lower strength first in each.
REFERENCE = {
    1: [[.0012543723043684, .034642696606513], [.011180863090704, .034660557591669],
        [.00047411499783471, .030230598044229], [.0042505405310106, .030192773115236]],
    2: [[.0012655386868901, .043008475941963], [.011264350281167, .043078565566688],
        [.00047407370886633, .030229120828189], [.0042472008952834, .030178271646683]],
    4: [[.0012736574005819, .055639980850159], [.011313128679177, .055832199665909],
        [.00047401331897589, .030226710058729], [.004242326231097, .030156511078974]],
}


def main():
    print('cutoff pulse strength P excess/P interaction/P work/P P/P1 excess1/P1')
    for cutoff, reference in REFERENCE.items():
        coarse, middle, fine = [check(n, steps, cutoff) for n, steps in
                                [(132, 256), (168, 512), (224, 1024)]]
        result, norm, balance = fine
        change1 = np.max(abs(middle[0]-coarse[0]))
        change2 = np.max(abs(result-middle[0]))
        assert change1 < 1e-8 and change2 < 1e-10
        assert norm < 1e-11 and balance < 1e-13
        # The switch remains on at the constant endpoint. The driven
        # pulse has zero interaction energy at the initial and final times.
        np.testing.assert_allclose(result[:2, 1], -result[:2, 2], atol=1e-10, rtol=0)
        np.testing.assert_allclose(result[2:, 1], result[2:, 3], atol=1e-10, rtol=0)
        np.testing.assert_allclose(result[:, :2], reference, atol=5e-11, rtol=0)
        for i, row in enumerate(result):
            pulse = 'driven' if i >= 2 else 'constant'
            print(cutoff, pulse, LAMBDA[i], *[f'{x:.12g}' for x in row])
        print('Refinement changes, final norm and energy errors',
              *[f'{x:.4g}' for x in (change1, change2, norm, balance)])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
