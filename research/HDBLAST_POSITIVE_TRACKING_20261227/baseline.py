"""Original feed vs a fixed cap. Fractions only, Python 3.12."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

state = run_path(str(Path(__file__).parent / 'pressure/pressure.py'))['state']
cap = Q('.00030')
start = state('.47')
end = state('.75')
assert Q('1e-8') + Q(5,4)*start[4][1] < cap
# At least two steering lifetimes into the plateau of weight 3/4.
assert 1+2+2+Q(8,6)+Q(16,24)+Q(32,120) > 7
a = Q('.003')*Q(6,7)
assert (a*(2-a))**3 > cap**2
# For each smoothed endpoint, at least .005 units of zero cap power.
assert Q('.005')/Q('.00032') > 14
assert Q('.205')/7**7 < Q('3e-7')
Jmin = Q('.1445')
assert state('.686')[3][0] > Jmin
assert 16*state('.46999')[0][1] < Q('2.55')
d = Q('.00001')
energy = start[0][1]-end[0][0]+d*Q('.205')
assert energy < Q('.0446')
if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    for t, ppm in [(Q('.00010'),486),(Q('.00016'),778)]:
        lower = Q(3,2)*t*(Jmin-Q('3e-7'))/energy
        print('Short lifetime',float(t),'unadjusted lower in ppm',float(lower*10**6))
        assert lower*10**6 > ppm
