"""Check released response data, angular energy variation and signs using decimal arithmetic."""
from csv import reader
from decimal import Decimal as D
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable assertions')


def rows(name, width, count):
    with Path(__file__).with_name(name+'.csv').open() as f:
        tab = reader(f)
        assert len(next(tab))==width
        values = [[D(s) for s in line] for line in tab]
    assert len(values)==count and all(len(x)==width and all(t.is_finite() for t in x) for x in values)
    assert all(x[0]<y[0] for x,y in zip(values,values[1:]))
    return values


mat = rows('material',6,523)
assert min(v[1] for v in mat)>D('.000028')
assert mat[0][2:]==[0]*4
data = rows('source',17,261)
wall = rows('wall',5,321)
for i,line in enumerate(data):
    assert line[0]==D(i)/500
    for j in [1,5,9,13]:
        assert line[j+1]>=0 and line[j+2]>D('.000028')
    assert max(abs(line[j]-D('1.8')) for j in [1,9]) < D('0.00000002')
    assert abs(line[2]-line[10]) < D('.000002')
    assert abs(line[4]-line[12]) < D('1e-8')
for i,row in enumerate(wall):
    assert row[0]==2+D(i)/100
    if i:
        assert min(row[1:])>0
assert wall[250][0]==D('4.50')
for j in [0,1]:
    x = 1+8*j
    y = 1+2*j
    dr = data[-1][x+4]-data[-1][x]
    df = wall[250][y+1]/wall[250][y]-1
    sign = 1-2*j
    print('spring',200*j,'delta s',dr,'fractional density change',df)
    assert sign*dr>D('.00003') and sign*df>D('.0003')
# Unit texture N on S^3. For any constant unit vector c, let h=N.c and X=c-hN.
# Average |X|^2=1-1/m and average |grad X|^2=2 lambda/m.
m, L = 64,63
assert L==m-1
ratio = D(L)*(D(3)-m)/(m-1)/D('1.8')**2
assert ratio < -18
print('Frozen angular Rayleigh quotient',ratio)
