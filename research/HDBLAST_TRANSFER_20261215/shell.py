"""Resonant subspaces of the complete open-channel grid and rational budgets."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


def arithmetic():
    # Exact brackets for frequency and single-frequency and cross coefficients.
    D0, D1 = F('4.1231'), F('4.1232')
    assert D0**2 < 17 < D1**2
    za, zb = (5+D1)/2, (5-D0)/2
    assert 2*F('2.135')**2 < 5+D0 < 5+D1 < 2*F('2.136')**2
    assert 2*F('.662')**2 < 5-D1 < 5-D0 < 2*F('.663')**2
    assert 10*(F('2.135')+F('.662')) > F('27.9')
    assert 10*(F('2.136')+F('.663')) < 28
    assert 10*(F('2.135')-F('.663')) > F('14.7')
    assert 10*(F('2.136')-F('.662')) < F('14.8')
    assert 1-(F(22, 70))**2/2 > F('.9')   # cos(pi/10) lower bound
    assert ((1-1/D1)/2)**2*(za/4-1) < F('.03')
    assert ((1+1/D0)/2)**2 < F('.4') and zb < 4
    assert F(8, 17)*(1+F('1.4')/4) > F('.60')
    assert F('.03')/4+F('.4')/F('1.32')-F('.60')*F('.9')/F('1.48') < 0
    # Chord for e(1/4) + e(1/8) - 1 - e(3/8).
    pi0, pi1 = F('3.14'), F(22, 7)
    assert 1+(pi1/2)**2 < F('1.87')**2
    assert 1+(pi1/4)**2 < F('1.28')**2
    assert 1+(3*pi0/4)**2 > F('2.55')**2
    assert F('1.87')+F('1.28')-1-F('2.55') < -F(1, 4)
    assert 1+(3*pi1)**2 < 10**2 and 8*pi0**2/11 > 6
    assert 1+(7*pi1)**2 < 23**2 and 4*23 < 14*7
    # Uniform finite-box bound. B<7 and a_m>0.7 for m=8.
    assert 2+F(3, 2)*3 < 7 and F(4, 8) > F('.7')**2
    eta = F(64*7, 6*10**8)*(2+3*20*pi1*7/(2*F('.7')))
    e = F('.00071')
    gap = F(43, 68)-F(1, 2)-2*e-14*e**2
    assert eta < e and gap > F('.13')
    print('Uniform vector error ceiling', float(eta), 'energy gain floor', float(gap))


def subspace():
    grid = run_path(str(Path(__file__).with_name('grid.py')))
    import numpy as np
    for case in ('B', 'F'):
        states, c, s = grid['graph'](case)
        energy, _, delta = grid['measurements'](case, 1.)
        h = c+np.sqrt(8)*s
        inside = [0]
        outside = set()
        for i in inside:
            for j in h.getrow(i).indices:
                if abs(delta[j]) < 1e-10:
                    if j not in inside:
                        inside.append(j)
                else:
                    outside.add(j)
        assert len(inside) == (5 if case == 'F' else 4)
        assert min(abs(delta[j]) for j in outside) > .425
        assert max(abs(delta[i]) for i in inside) < 1e-13
        # Order the two single-pair states between input and double.
        goal = np.array([[0,1,1,0,0], [1,0,0,1,0], [1,0,0,1,0],
                         [0,1,1,0,1], [0,0,0,1,0]], dtype=float)
        n = len(inside)
        assert np.max(abs(h[inside,:][:,inside].toarray()*np.sqrt(2)-goal[:n,:n])) < 1e-13
        obs = energy[1:].sum(axis=0)/energy[0, 0]
        assert np.max(abs(obs[inside]-np.array([0,.5,.5,1,1])[:n])) < 1e-13
        print(case, 'states', len(states), 'matched', n, 'nearest outgoing gap',
              min(abs(delta[j]) for j in outside))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    arithmetic()
    subspace()
