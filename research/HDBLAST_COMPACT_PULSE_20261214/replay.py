"""Regenerate all tables. Use --write only for deliberate regeneration."""
import argparse
import csv
import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

HERE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Keep assertions enabled.')
spec=importlib.util.spec_from_file_location('pulse',HERE/'pulse.py')
w=importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)

def table(name,data,write):
    path=HERE/(name+'.csv')
    if write:
        with path.open('w',newline='') as f:
            out=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
            out.writeheader()
            out.writerows(data)
    with path.open() as f:
        stored=list(csv.DictReader(f))
    assert len(stored)==len(data)
    for i,(old,new) in enumerate(zip(stored,data)):
        assert old.keys()==new.keys()
        for key,val in new.items():
            if isinstance(val,(int,str)):
                assert str(val)==old[key],(name,i,key,val)
                continue
            # Absolute floors account for noise in differences of nearby values.
            floor={'traces':1e-17,'geometry':3e-15,'fronts':3e-15,
                   'convergence':1e-10,'waves':1e-16}.get(name,0.)
            if key in ('D_ppm','D_slope_ppm'):
                floor=1e-7
            if key=='direct_pre':
                floor=0.
            assert np.isclose(val,float(old[key]),rtol=5e-7,atol=floor),(name,i,key,val,old[key])
    print('Checked',path.name,len(data),flush=True)

def main(write):
    checks=w.load('compare')
    interval=w.load('enclosure')
    geo=w.load('geometry')
    fronts=w.load('fronts')
    line=w.bg.read_line()
    bands=interval.run()
    table('enclosure',bands,write)
    box=fronts.bounds(interval)
    assert min(r['minimum'] for r in box)==1890299 and max(r['maximum'] for r in box)==17717651
    table('front_bounds',box,write)
    table('order',w.load('order').run(interval,fronts),write)
    table('static',w.load('static').run(),write)
    rays=geo.run(w,line)
    for r in rays:
        subset=[b for b in bands if b['case']==r['case'] and float(b['R_min'])<=r['R']<=float(b['R_max'])]
        assert len(subset)==2
        key=r['receiver']
        assert all(b[key+'_min']<=1e15*r['gain']<=b[key+'_max'] for b in subset)
        assert 0<r['D_ppm']<.5 and 4.2e5<r['D_slope_ppm']<4.3e5
    table('geometry',rays,write)
    table('fronts',fronts.run(w,line,geo,box),write)
    with TemporaryDirectory() as d:
        step=w.build(d)
        old=w.waves.build(d)
        checks.flat(w,step)
        waves=[]
        stats=[]
        for case in ('0-16384','1-16384'):
            for R in [-.3,.3]:
                a,b,records=checks.study(w,step,old,line,case,R,not waves)
                if not waves:
                    table('traces',records,write)
                waves.extend(a)
                stats.extend(b)
        for r in waves:
            if r['M']==2000:
                assert r['direct_pre']<3.1e-28 and 9e-8<r['periodic_pre']<1.9e-7
                assert r['discrepancy']<.0203
        for r in stats:
            assert 4<r['direct_factor']<4.02 and r['direct_change']<.001
            assert 3.3<r['periodic_factor']<4 and r['extrapolated_gap']<.00111
            assert r['M1000_cutoff_change']<1.9e-7 and r['M1000_period_change']<1.4e-10
        table('waves',waves,write)
        table('convergence',stats,write)
    print('Verified compact pulse, front geometry and comparison calculations.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
