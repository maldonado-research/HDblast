"""Reintegrate neighbouring launches and evaluate two explicit scale cuts."""
import sys
from math import isclose, sqrt
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from climb import solve, COLS, emit
from ruler import History, KSTAR, HUBBLE_RADIUS

COL = 'A f mass dN K ell ns_cold pivot_ratio high_ratio max_k T_over_H'.split()


def trial(A, f, scale):
    events, path, err = solve((A, f, .1, .05, .05), scale=scale, samples=True)
    assert err < 4e-9 / scale**4 and events['cut'][-1] > .999998
    h = History([dict(zip(COLS, p)) for p in path])
    x = h.diagnose('cold', h.cold_fit(), .025, 512)
    K, ell, ratio = x['K'], x['ell'], x['launch_p_over_M5']
    max_k = KSTAR / ratio
    assert isclose(max_k,2*ell**(2/3)*sqrt(K)/HUBBLE_RADIUS,rel_tol=1e-12)
    return [A,f,events['pulse'][6],events['exit'][1]-events['start'][1],
            K,ell,x['ns_cold'],ratio,4*ratio,max_k,x['T_over_H']]


if __name__ == '__main__':
    rows = []
    for A, f in [(.551773,.05),(.516328,.03),(.516336,.03),(.516348,.03)]:
        row = trial(A,f,2)
        coarse = trial(A,f,1)
        assert all(isclose(a,b,rel_tol=2e-4) for a,b in zip(row,coarse)), (row,coarse)
        print(row,flush=True)
        rows.append(row)
    assert [(p[4]<.001,p[8]<1) for p in rows] == [
        (True,False),(False,True),(True,True),(True,False)]
    emit('scan.csv', COL, rows, '--write' in sys.argv)
    print('Scale and curvature comparisons passed')
