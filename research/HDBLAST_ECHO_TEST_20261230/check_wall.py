"""Independent junction substitutions, particle match and transfer tests."""
from pathlib import Path
import csv
import math

if not __debug__:
    raise SystemExit("Keep assertions enabled")

root=Path(__file__).resolve().parent


def read(table):
    with (root/(table+'.csv')).open() as f:
        return [{k:(v if k in ('case','grid','comparison') else float(v))
                 for k,v in row.items()} for row in csv.DictReader(f)]


def key(d):
    return d['grid'],d['case'],d['R']


wall={key(d):d for d in read('pressure')}
assert len(wall)==36
for (grid,case,R),d in wall.items():
    s=d['rho']+1.125
    M=d['k']**2+1+R**(-2)-s**2
    p=(R**(-2)-2*M-3*s*(d['rho']+d['p'])-d['kdot'])/2
    assert abs(p-d['Pwall'])<1.e-14
    assert abs(p-d['Pbulk'])<(7.1e-7 if grid=='pilot' else 9.e-8)
    assert abs(d['Ametric']-d['Astress'])<(1.85e-4 if grid=='pilot' else 3.3e-5)
    if R==4.125:
        assert .033<d['elapsed']<.035
    E,P,j=d['E'],d['Pbulk'],d['j']
    C=2*E-1-M
    L=(d['Astress']-3*C+6*P-4)/2
    assert L>0 and E>P>0 and j*j<E*P
    assert E-P < L/2  # the stronger negative comparison has tension
    for delta in (-L/2,-.6*L):
        # Null cones for zero trace. Sub-luminal cones for negative trace.
        energy=E-delta/2
        radial=math.sqrt(P/energy)
        tangential=math.sqrt((energy-P+L+2*delta)/energy)
        assert radial**2+tangential**2<=1+1e-13
        legs=[((energy+b*j/radial)/2,b*radial) for b in (+1,-1)]
        assert min(e for e,v in legs)>0
        assert abs(sum(e*v for e,v in legs)-j)<1.e-14
        assert abs(sum(e*v*v for e,v in legs)-P)<1.e-14
        assert abs(-energy+P+energy*tangential**2-L-2*delta)<1.e-14
print('36 wall reconstructions and 72 local two-cone tests passed')

rows=read('inference')
assert len(rows)==54
for r in rows:
    d=wall[key(r)]
    assert abs(d['Pbulk']-r['P'])<1e-13
    if r['comparison']=='wave':
        assert abs(r['A']-d['Astress'])<1e-13
    revised=(r['Afit']-3*r['Cfit']+6*d['Pwall']-4)/2
    assert abs(revised-r['Lfit'])<2.13e-6
    if r['L']!=0:
        assert revised*r['L']>0
off=[r for r in rows if r['case']!='centered']
assert len(off)==36 and sum(abs(r['error'])>.0003 for r in off)==12
assert sum(abs(r['error'])>.00015 for r in off if r['comparison']=='zero')==4
print('Pressure substitution preserves all 36 nonzero signs')
print('Transfer targets missed in 12/36 rows including 4/12 zero controls')
