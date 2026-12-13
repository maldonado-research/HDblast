"""Verify a four-time contrast for two prescribed inputs with unknown gain and drift."""
from fractions import Fraction as F
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

lib = runpy.run_path(str(Path(__file__).with_name("model.py")))
s = [0,100,204,800]  # thousands of units of rescaled proper time
sign = [-1,1,1,-1]
unit = 10**8


def intervals():
    low = [[unit]*4 for _ in range(2)]
    high = [[0]*4 for _ in range(2)]
    for name,case in lib['data']['inputs'].items():
        i = int(name[0])
        knots = [(F(t),F(j)) for t,j in case['incident']]
        for j,k in enumerate(s):
            for end in (0,1):
                t = F(1000*(k+(2*end-1 if j else 0)))/lib['lam']
                bound = lib['limits'](t,*lib['integrals'](knots,t),lib['Xcap'])[end]
                if end:
                    high[i][j] = max(high[i][j], -((-unit*bound)//1))
                else:
                    low[i][j] = min(low[i][j], (unit*bound)//1)
    return low, high


def solve(rows, rhs):
    matrix = [[F(x) for x in row+[v]] for row,v in zip(rows,rhs)]
    for j in range(len(matrix)):
        pivot = matrix[j][j]
        assert pivot
        matrix[j] = [x/pivot for x in matrix[j]]
        for i in range(len(matrix)):
            if i!=j:
                ratio = matrix[i][j]
                matrix[i] = [x-ratio*y for x,y in zip(matrix[i],matrix[j])]
    return [row[-1] for row in matrix]


def dot(x,y):
    return sum(u*v for u,v in zip(x,y))


def check(low,high):
    # Corners nearest the separating plane, scaled in units of 10^-8.
    left = [high[0][j] if z>0 else low[0][j] for j,z in enumerate(sign)]
    right = [low[1][j] if z>0 else high[1][j] for j,z in enumerate(sign)]
    w = solve([[1]*4,s,sign,[x+y for x,y in zip(left,right)]],[0,0,1,0])
    assert all(x*y>0 for x,y in zip(sign,w))
    margin = dot(w,right)
    assert margin == -dot(w,left) and margin>0
    print('weights', *map(str,w))
    print('margin',str(margin/unit), float(margin/unit))
    # Worst-case upper bound for every unit-l1 contrast killing 1 and s.
    # lambda*right - (1-lambda)*left = A+B*s+margin*sign.
    lam,A,B = solve([[left[j]+right[j],-1,-s[j]] for j in range(3)],
                    [left[j]+margin*sign[j] for j in range(3)])
    assert 0<lam<1
    for j in range(4):
        assert lam*right[j]-(1-lam)*left[j]==A+B*s[j]+margin*sign[j]
    print('dual certificate in grid units',lam,A,B)
    assert margin/unit == F(4047990554759,30555312400000000)
    assert w==[F(i,305553124) for i in (-127824685,107739587,45036975,-24951877)]
    assert lam==F(43352829,76388281)
    simple = [-11879,10000,4200,-2321]
    assert sum(simple)==dot(simple,s)==0 and sum(map(abs,simple))==28400
    assert min(-dot(simple,left),dot(simple,right))>13000*28400
    assert all(x*y>0 for x,y in zip(sign,simple))
    print(left,right)
    return margin


if __name__=='__main__':
    lo,hi = intervals()
    print(lo,hi)
    assert lo==[[4530,167797,926733,2605697],[4530,259706,929165,2609225]]
    assert hi==[[4533,175380,947060,2609388],[4533,268195,946647,2613029]]
    check(lo,hi)
