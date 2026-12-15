"""A specified stochastic, number-conserving channel after production."""
import runpy
from fractions import Fraction as F
from math import comb
from pathlib import Path
import numpy as np

base = runpy.run_path(str(Path(__file__).with_name('thermal.py')))
M, H = base['M'], base['HALF']
BITS = 46
W = 1 << BITS
DEN = H**2
assert W*DEN < 2**64
i, k = np.triu_indices(M+1)
j = k-i
up = ((H-i)*j).astype(np.uint64)
down = (i*(H-j)).astype(np.uint64)
stay = DEN-up-down
next_row = np.where(j > 0, (i+1)*(2*M-i)//2 + k, 0)
prev_row = np.where(i > 0, (i-1)*(2*M-i+2)//2 + k, 0)
# Row i of the compact upper triangle begins at i*(2*M+1-i)//2 + i.
assert np.all(i[next_row[j>0]] == i[j>0]+1) and np.all(k[next_row[j>0]] == k[j>0])
assert np.all(i[prev_row[i>0]] == i[i>0]-1) and np.all(k[prev_row[i>0]] == k[i>0])
up_in = np.where(i>0, up[prev_row], 0)
down_in = np.where(j>0, down[next_row], 0)
nums = [comb(H, a) for a in range(M+1)]
denoms = [comb(2*H, a) for a in range(M+1)]
weights = [[nums[a]*nums[b-a] for a in range(b+1)] for b in range(M+1)]


def distances(values, c):
    """Lower for all symmetric laws, upper using the actual count weights."""
    t = np.zeros((M+1, M+1), dtype=np.uint64)
    t[i,k] = values
    score = overlap = 0
    for b, row in enumerate(weights):
        count = int(t[:,b].sum())
        target = c.numerator*denoms[b]
        for a, h in enumerate(row):
            mass = int(t[a,b])
            overlap += min(mass, count*h//denoms[b])
            capacity = c.denominator*h
            score += mass*min(target, capacity)//capacity
            target = max(0, target-capacity)
    return F(score,W)-c, 1-F(overlap,W)


def quarters():
    """Propagate a positive first moment for occupied slots in Q2 and Q4."""
    jump, stay_rate = base['rate_units']()
    scale = base['W']
    p = [scale]+[0]*M
    b = [0]*(M+1)
    for t in range(2*H):
        marked = (t//(H//2)) % 2
        for m in range(min(t+1,M),0,-1):
            b[m] = (b[m]*stay_rate[m] + (b[m-1]+marked*p[m-1])*jump[m-1])//scale
            p[m] = (p[m]*stay_rate[m] + p[m-1]*jump[m-1])//scale
        p[0] = p[0]*stay_rate[0]//scale
    return (F(p[0],2)+sum(F(b[m],m) for m in range(1,M+1)))/scale-F(1,2)


def main():
    initial = base['joint']()
    x = np.array([initial[a][b] >> (base['BITS']-BITS) for a,b in zip(i,k)],
                 dtype=np.uint64)
    exact = sum(F((b-2*a)*v, 2*b*base['W']) for a,row in enumerate(initial)
                for b,v in enumerate(row) if b and v)
    error = (1-F(sum(map(sum,initial)),base['W']))/2
    assert F('.243971298048') < exact-error < exact+error < F('.243971298050')
    initial_gap = quarters()
    assert initial_gap > F('.13205628')
    delta = F('1e-8')
    assert initial_gap*F(H-1,H)**1289-delta > F('.01')
    print('Swaps, lower, upper, missing mass, quarter score lower')
    # All inequalities below allow for the final internal clock error.
    tests = {500: ('.0782','.0797'), 1000: ('.01066','.01070'),
             1016: ('.010007','.010030'), 1017: ('.009967','.009990'),
             2000: ('.0001938','.0001941')}
    for t in range(2001):
        if t in (0, 100, 250, 500, 750, 950, 1000, 1015, 1016, 1017, 1018, 1050, 1250, 1500, 2000):
            c = F(1,2)
            lo, hi = distances(x, c)
            lost = 1-F(int(x.sum()), W)
            assert 0 <= lost < F('1e-6')
            assert 0 <= lo <= hi
            quarter = initial_gap*F(H-1,H)**t-delta
            if t in tests:
                a,b = tests[t]
                assert F(a) < lo-delta <= hi+delta < F(b)
            if t == 1017:
                assert quarter > F('.0172')
            if t == 2000:
                assert quarter > F('.0024')
            print(t, float(lo), float(hi), float(lost), float(quarter))
        if t < 2000:
            x = (x*stay+x[prev_row]*up_in+x[next_row]*down_in)//DEN


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
