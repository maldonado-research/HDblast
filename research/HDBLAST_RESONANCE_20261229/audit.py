"""Independent standard-library checks of the 32 trajectories and their readout."""
from pathlib import Path
from math import asin, exp, isclose, pi, sin, sqrt, fsum
import csv
from functools import lru_cache

here = Path(__file__).resolve().parent
prev = here.parent / 'HDBLAST_ACTIVATION_20261228'


@lru_cache(None)
def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def label(q):
    return q['grid'],q['src'],q['case']


def agree(x,y):
    assert isclose(x,float(y),rel_tol=1e-9,abs_tol=1e-14),(x,y)


def check():
    windows = table(here/'clock.csv')
    assert len(windows)==32
    for f in ('clock','rates','rotation','sectors'):
        assert len(set(map(label,table(here/(f+'.csv')))))==32
    for m in windows:
        grid,src,case = label(m)
        M = int(grid.split('_')[1])
        p = [q for q in table(prev/f'phases_{grid}.csv') if (q['src'],q['case'])==(src,case)]
        z = [0j]+[complex(float(a['x']),float(a['y'])) for a in p]
        assert len(z)==M+1
        R,dt,L = map(float,(m['release'],m['duration'],m['eta']))
        assert 3 < R < 4 and dt/4 < L < dt/R
        d, = [q for q in table(prev/f'release_{grid}.csv') if (q['src'],q['case'])==(src,case)]
        agree(R,d['release'])

        def get(name):
            row, = [q for q in table(here/(name+'.csv')) if label(q)==label(m)
                    and int(q.get('cutoff',M))==M]
            return row

        a,b,c,e = map(get,('rates','sectors','switching','rotation'))
        agree(L,b['eta'])
        beta = float(b['beta'])
        target = 1/(1+exp(beta))
        agree(target,a['target_odd'])
        agree(target,b['thermal_odd'])
        agree(fsum(n**3/(exp(n*beta)-1) for n in range(1,M+1)),d['E'])
        # Order both outgoing levels explicitly. Their sum fixes the other ingoing leg.
        v = [1/(1-abs(x)**2) for x in z]
        direct = 2*v[1]*fsum(v[i]*v[j]*v[i+j-1]*abs(z[i]*z[j]+z[1]*z[i+j-1])**2
                              for i in range(2,M) for j in range(2,M+2-i))
        agree(direct,a['odd'])
        agree(direct*(L/(16*pi**2))**2,c['odd_resonant'])
        tail = float(b['tail_bound'])
        W = float(b['odd_ceiling'])-tail
        time = L*sqrt(float(b['residual'])/W)/(16*pi**2)
        agree(tail+W*sin(time)**2,b['unit_ceiling'])
        agree(asin(sqrt((target-.01-tail)/W))/time,b['lambda_necessary'])
        assert direct<=float(b['residual']) and float(b['lambda_necessary'])>29.85
        assert float(b['unit_ceiling'])<.000525 and target>.342
        agree(float(c['odd_full']),e['original'])
        agree(float(e['original'])+float(e['flipped']),float(e['minimum'])+float(e['maximum']))
        assert float(c['odd_resonant'])<float(c['odd_full'])<float(c['odd_vacuum'])<float(e['flipped'])
        assert 5 < float(e['ratio']) < 525
    print("Verified clocks, energy matches, direct resonant sums, speed and phase tests on 32 histories.")


if __name__=='__main__':
    assert __debug__
    check()
