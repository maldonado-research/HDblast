"""Optional independent 65-digit rerun with grid.py's forward search."""
from decimal import Decimal as D, getcontext
from pathlib import Path
from runpy import run_path

getcontext().prec = 65
root = Path(__file__).resolve().parent
model = run_path(str(root.parent/'HDBLAST_TRANSFER_20261215'/'grid.py'))
reference = run_path(str(root/'stationary.py'))
step = D('3.141592653589793238462643383279502884197169399375105820974944592307816406')/4
initial = 2*(1+(1+9*step**2).sqrt())
sites, conversion, scattering = model['graph']('B')


def measurements(s):
    n, donor, daughter = D(0), D(0), D(0)
    for species, p, k in s:
        if species == model['A']:
            donor += (initial+(step*p)**2).sqrt()
        else:
            n += 1
            daughter += (1+(step*p)**2).sqrt()+(1+(step*k)**2).sqrt()
    return n, daughter, initial-donor, daughter+donor-initial


labels = [measurements(s) for s in sites]


def dec(f):
    return D(f.numerator)/f.denominator


def evaluate(r, lam):
    from scipy.sparse.csgraph import connected_components
    active = [i for i, row in enumerate(labels) if row[-1]<r]
    graph = (conversion+lam*scattering)[active, :][:, active]
    tag = connected_components(graph, directed=False)[1]
    rows = [labels[i] for i, cls in zip(active, tag) if cls==tag[0]]
    den = sum(r-row[-1] for row in rows)
    return len(rows), [sum(row[j]*(r-row[-1]) for row in rows)/den for j in range(4)]


def test():
    worst = D(0)
    for lam in (0, 1):
        data = reference['component'](lam)
        for r in reference['RADII']:
            a, x = evaluate(dec(r), lam)
            b, y = reference['moments'](data, r)
            assert a == b
            worst = max(worst, max(abs(v-dec(w)) for v, w in zip(x, y)))
    print('Maximum absolute error across 56 means', worst)
    assert worst<D('1e-20')
    for idx, limits in enumerate(reference['ROOT']):
        if limits is None:
            continue
        for endpoint, sign in zip(limits, (-1, 1)):
            _, a = evaluate(dec(endpoint), 0)
            _, b = evaluate(dec(endpoint), 1)
            values = [y-x for x, y in zip(a, b)]+[a[-1], b[-1]]
            assert sign*values[idx]>0
    print('All eight endpoint signs agree')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    test()
