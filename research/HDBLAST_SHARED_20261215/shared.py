"""Reference count distribution for one shared boson and one shared fermion."""
import csv
from pathlib import Path
import numpy as np

N = 1000
FRACTIONS = (1., .5)
CLEAR = (0., .001, .01, .1, 1.)
THETA = np.pi/64
HERE = Path(__file__).resolve().parent
HEADER = 'f,s,step,mean,variance,occupied,outputs,forward,reverse,any,thermal_mean_tv,product_tv'.split(',')


def rates(n):
    m = np.arange(n + 1)
    return np.sin(THETA*np.sqrt(m))**2


def step(empty, full, f, s, r):
    # Last axis is m. Each forward move goes (m,0) -> (m+1,1).
    up = f*r[1:]*empty[..., :-1]
    down = (1-f)*r[1:]*full[..., 1:]
    before = full.copy()
    before[..., 1:] += up-down
    after = empty.copy()
    after[..., :-1] += down-up
    return after+s*before, (1-s)*before, up.sum(), down.sum()


def product_distance(p):
    # Optimal overlap with any independent law for total fermions and bosons.
    p = np.sort(p)[::-1]
    used = np.cumsum(np.sqrt(p))
    cut = np.searchsorted(used, 1.)
    extra = (1-used[cut-1])**2 if cut else 1.
    return 1-p[:cut].sum()-extra


def compare(p):
    m = np.arange(p.size)
    mu = p@m
    q = mu/(1+mu)
    geometric = (1-q)*q**m
    tv = .5*(np.abs(p-geometric).sum()+q**len(p))
    return mu, p@((m-mu)**2), 1-p[0], tv, product_distance(p)


def run(f, s, n=N, stride=25):
    r = rates(n)
    empty = np.zeros(n+1)
    full = empty.copy()
    empty[0] = 1.
    plus = minus = out = 0.
    rows = []
    for j in range(n+1):
        if j % stride == 0 or j == n:
            p = empty+full
            mu, var, any_pair, tv, product = compare(p)
            occupied = full.sum()
            assert min(full.min(),empty.min()) >= -1e-15 and abs(p.sum()-1)<1e-12
            assert abs(mu-out-occupied)<1e-11 and abs(mu-plus+minus)<1e-11
            rows.append([f,s,j,mu,var,occupied,out,plus,minus,any_pair,tv,product])
        if j == n:
            break
        old = full.sum()
        empty, full, up, down = step(empty,full,f,s,r)
        out += s*(old+up-down)
        plus += up
        minus += down
    drains = empty.copy()
    drains[:-1] += full[1:]
    return rows, empty+full, drains


def rows():
    return [[f'{x:.12g}' for x in row]
            for f in FRACTIONS for s in CLEAR for row in run(f,s)[0]]


if __name__ == '__main__':
    import sys
    data = rows()
    print(*HEADER)
    for row in data:
        if row[2] == str(N):
            print(*row)
    if sys.argv[1:]==['--write']:
        with (HERE/'counts.csv').open('w', newline='', encoding='utf8') as file:
            csv.writer(file,lineterminator='\n').writerows([HEADER,*data])
