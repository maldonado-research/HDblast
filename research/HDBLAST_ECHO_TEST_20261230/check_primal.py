"""Replay timing arithmetic and comparisons on the three paired-echo tables."""
import csv
from pathlib import Path

if not __debug__:
    raise SystemExit('Keep assertions enabled.')


def tables(stem):
    rows={}
    with Path(__file__).with_name(stem+'.csv').open() as f:
        for row in csv.DictReader(f):
            grid=row.pop('grid')
            item={k:float(v) for k,v in row.items() if v}
            h,R,F,H=[item[k] for k in ['h','R','F','H']]
            key=grid,R,h
            assert key not in rows
            assert 2*h<F<2.3*h and 4*h/3<H<1.6*h
            a=(2*h-F)/(2*h*h)
            T=2*a*a-9*(F-4.5*H+4*h)/(8*h**3)
            assert abs(item['a_hat']-a)<1.e-12 and abs(item['tide']-T)<1.e-12
            assert abs(item['a_metric']-item['a_junction'])<2.e-6
            if h<1/32:
                ext=2*T-rows[grid,R,2*h]['tide']
                assert abs(ext-item['extrapolated'])<1.e-12
                if h<=1/128:
                    assert ext-item['ceiling']>.0017
            rows[key]=item
    keys={(g,r,2.**-n) for g in ('pilot','mesh') for r in (4.,4.375,4.75) for n in range(5,11)}
    assert set(rows)==keys
    return rows

main,cubic,tighter=map(tables,['primal','cubic','tighter'])
for grid in ('pilot','mesh'):
    events=[k for k in main if k[0]==grid and k[-1]==1/1024]
    def compare(a,b,u='extrapolated',v='extrapolated'):
        return max(abs(a[k][u]-b[k][v]) for k in events)
    derivative=compare(main,main,v='metric_tide')
    stress=compare(main,main,'metric_tide','scalar')
    interpolation=compare(main,cubic)
    integration=compare(main,tighter)
    assert derivative<5.2e-6 and stress<(1.83e-4 if grid=='pilot' else 3.2e-5)
    assert interpolation<(.00097 if grid=='pilot' else .00021) and integration<8.e-8
    print(grid,'max absolute differences at h=1/1024')
    print('echo versus metric',derivative,'metric versus stress',stress)
    print('degree change',interpolation,'finer integration',integration)
print('Paired-echo arithmetic and sensitivity checks passed.')
