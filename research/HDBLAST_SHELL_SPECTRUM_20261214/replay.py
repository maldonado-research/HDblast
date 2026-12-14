"""Recompute the complete expansion and spectrum study. Run without -O."""
import argparse
import csv
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from math import isclose
HERE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Enable assertions.")
spec=spec_from_file_location("modes",HERE/"modes.py")
m=module_from_spec(spec)
spec.loader.exec_module(m)

def compare(name,records,write):
    path=HERE/(name+'.csv')
    if write:
        with path.open('w') as f:
            writer=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(records)
    with path.open() as f:
        old=list(csv.DictReader(f))
    assert len(old)==len(records) and len(old)>0
    for i,(a,b) in enumerate(zip(old,records)):
        assert a.keys()==b.keys()
        for k,y in b.items():
            if isinstance(y,(str,int)):
                assert a[k]==str(y),(name,i,k,a[k],y)
            elif name=='turns' and k.endswith(('_min','_max')):
                assert float(a[k])==y,(name,i,k,a[k],y)
            else:
                floor={'powers':1.e-23,'window':1.e-15,'mixture':1.e-9,'support':1.e-13}.get(name,0.)
                assert isclose(float(a[k]),y,rel_tol=1.e-6,abs_tol=floor),(name,i,k,a[k],y)
    print('Verified',path.name,len(records),flush=True)

def controls():
    ident=m.load('identities')
    c=m.load('cosmology')
    high=m.load('tails').run()
    return dict(identities=ident.run(),support=ident.support(),tails=high,
                scales=c.degrees(),thresholds=c.thresholds(),thermal=c.growth(),
                plateau=c.plateau(),transfer=c.energy_bounds(high))

def run(write):
    for k,rows in controls().items():
        compare(k,rows,write)
    turns=m.load('afterturn').run()
    compare('turns',turns,write)
    c=m.load('cosmology')
    first=next(r for r in turns if r['case']=='0-16384' and r['R']==-.3 and r['refinement']==2)
    assert round(first['a_bounce'],6)==c.AB and round(first['mass_bounce'],6)==c.MB
    assert max(r['growth_max'] for r in turns)<.0024
    for k,rows in m.run().items():
        compare(k,rows,write)
    dynamic=m.load('dynamic')
    dynamic.run(write)
    verify=m.load('crosscheck').verify
    for case in ('0-16384','1-16384'):
        verify(dynamic,case)
    print('All sixteen tables checked.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write',action='store_true',help='replace all numerical tables')
    run(p.parse_args().write)
