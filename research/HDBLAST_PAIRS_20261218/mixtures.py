"""Exact rational robustness test on the *printed currents*, not a continuum enclosure."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
import csv
import sys

ROOT = Path(__file__).resolve().parent
CASES = ('both', 'cubic_width', 'line_wide', 'cubic_bond')
GAPS = [F(0), F(1,4), F(1), F(5)]


def table(file, cols):
    with file.open() as f:
        rows = csv.reader(f)
        assert next(rows) == ['gap', *cols]
        data = [[F(x) for x in row] for row in rows]
    assert [r[0] for r in data] == GAPS and all(len(r)==1+len(cols) for r in data)
    return [row[1:] for row in data]


def lower(rows, delta, sign):
    # Use [0,AB,A,B] for positive association, [A,B,0,AB] for negative.
    idx = (0,3,1,2) if sign==1 else (1,2,0,3)
    lo = [[max(F(0),row[i]-delta) for i in idx[:2]] for row in rows]
    hi = [[row[i]+delta for i in idx[2:]] for row in rows]
    def cross(a,i,j):
        return (a[i][0]*a[j][1]+a[j][0]*a[i][1])/2
    return min(cross(lo,i,j)-cross(hi,i,j)
               for i,j in combinations_with_replacement(range(len(rows)),2))


def check(k=2):
    for case in CASES:
        rows = table(ROOT / f'{case}_packet{k}.csv','R0 RA RB RAB T0 TA TB TAB'.split())
        energy = table(ROOT / f'{case}_packet_energy{k}.csv',
                       'kinetic_A kinetic_B released source_gain'.split())
        assert all(min(row)>0 and abs(sum(row)-1)<F('1e-9') for row in rows)
        left = [row[:4] for row in rows]
        right = [row[4:] for row in rows]
        both = [[x+y for x,y in zip(a,b)] for a,b in zip(left,right)]
        for (u,v,drop,gain),row in zip(energy,both):
            assert abs(u+v+gain-drop)<F('2e-12') and gain<0
            assert abs((row[1]+row[2]+2*row[3])/8-drop)<F('2e-12')
        narrow = case in CASES[:2]
        for sample,block,sign,n in [('all',both,1,2),('reflected',left,-1 if narrow else 1,1),
                                    ('transmitted',right,1,1)]:
            bound = lower(block,n*F('1e-7'),sign)
            print(case,sample,sign,float(bound))
            assert bound>0
        print('contact P_AB, fraction supplied by source', float(both[0][3]),
              float(-energy[0][3]/sum(energy[0][:2])))
        print('P_AB range',*(float(f(row[3] for row in both)) for f in (min,max)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    check(int(sys.argv[1]) if len(sys.argv)>1 else 2)
