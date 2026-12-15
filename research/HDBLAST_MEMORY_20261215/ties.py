"""Verify the order and ties of the bath weights on the massive B grid."""
from math import isqrt
from pathlib import Path
from runpy import run_path


def check_ties():
    """Every nominal defect class has one exact free-energy expression."""
    exact = run_path(str(Path(__file__).resolve().parents[1] /
                         'HDBLAST_TRANSFER_20261215' / 'grid_exact.py'))
    _, _, delta, obs = exact['system'](True)
    s, step = exact['S'], exact['PI']//4
    mu2 = 2*s*(s+isqrt(s*s+9*step*step))
    groups = {}
    i = 0
    # Follow system()'s occupation ordering and check all energy columns.
    for k in (None, -1, 0, 1):
        for ell in (None, -1, 0, 1):
            for p in range(-11, 12):
                r = -(k or 0)-(ell or 0)-p
                for redirected in (False, True):
                    if redirected:
                        if k is None or ell is None or abs(p) > 1:
                            continue
                    elif abs(p) >= (8 if k is None else 12) or abs(r) >= (8 if ell is None else 12):
                        continue
                    energy = [0]*4
                    terms = []
                    for b, q in ((k, p), (ell, r)):
                        if b is None:
                            energy[0] += isqrt(mu2+(step*q)**2)
                            # At either prepared momentum the donor energy
                            # equals the sum of the two matched daughter energies.
                            if abs(q) == 3:
                                terms.extend([('e', 0), ('e', 3)])
                            else:
                                terms.append(('a', abs(q)))
                        else:
                            energy[1] += isqrt(s*s+(step*b)**2)
                            energy[3 if redirected else 2] += isqrt(s*s+(step*q)**2)
                            terms.extend([('e', abs(b)), ('e', abs(q))])
                    assert energy == [col[i] for col in obs[2:6]]
                    signature = tuple(sorted(terms))
                    assert groups.setdefault(delta[i], signature) == signature
                    i += 1
    assert i == len(delta) == 331 and len(groups) == 68
    ordered = sorted(groups)
    # The defect error is at most 320/s. Below 20 the weight is strictly
    # decreasing in the defect. The zero class also fixes the cap at 1.
    assert ordered[-1]+320 < 20*s
    assert all(b-a > 640 for a, b in zip(ordered, ordered[1:]))
    assert groups[0] == (('e', 0), ('e', 0), ('e', 3), ('e', 3))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check_ties()
    print('Verified all 331 states in 68 ordered energy classes.')
