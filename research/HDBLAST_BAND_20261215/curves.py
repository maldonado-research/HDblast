"""Square pulses in the orthonormal five-orbital representation. Numerical display."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

TIMES = np.arange(651)/50


def cell(omega, delta, s, ell, n=96, times=TIMES):
    env = np.diag([0.] + [omega]*(n-1))
    env += np.eye(n, k=1) + np.eye(n, k=-1)
    ground, vec = eigh(env, subset_by_index=[0, 0])
    flip = np.diag([1.] + [-1.]*(n-1))
    coupling = np.zeros((5, 5))
    coupling[2:4, :2] = 2**.5 * np.array([[1, s], [0, (1-s*s)**.5]])
    numbers = np.array([0, 2, 1, 1, 2])
    particle = -float(delta)*np.diag(numbers)
    particle[1, 4] = particle[4, 1] = ell
    h = (np.kron(np.eye(5), env) + np.kron(particle, np.eye(n))
         + np.kron(coupling+coupling.T, flip))
    energies, modes = eigh(h, driver='evd')
    amplitudes = np.exp(-1j*np.outer(times, energies)) * (vec[:, 0] @ modes[:n])
    q = (amplitudes @ modes.T).reshape(-1, 5, n)
    occupancy = (np.abs(q)**2).sum(2)
    assert np.max(abs(occupancy.sum(1)-1)) < 1e-11
    number = occupancy @ numbers
    gain = np.sum(q.conj()*(q @ env), axis=(1, 2)).real - ground[0]
    assert gain.min() > -1e-11
    loss = (2+delta)*number
    return np.column_stack((2*number, loss, gain, gain-delta*number))/(4+2*delta)


def generate():
    data = {}
    for omega in (3, 8):
        data[str(omega)] = by_d = {}
        for delta in (0, .125, 1.5):
            by_d[str(delta)] = by_s = {}
            for key, s in (('A', .75), ('B', .25)):
                by_s[key] = pair = {}
                for ell, label in enumerate(('off', 'on')):
                    m = cell(omega, delta, s, ell)
                    pair[label] = (m.round(10)+0.).tolist()
    return data


if __name__ == '__main__':
    Path('data.json').write_text(json.dumps(generate(), separators=(',', ':'))+'\n')
