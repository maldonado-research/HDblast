"""Save a small early pressure trace from each grid for the report."""
import csv
from pathlib import Path
import sys
from early import history

def rows(folder):
    for grid in ('pilot','mesh'):
        _,r,t = history(folder,grid,'disabled')
        for x,y in zip(r,t,strict=True):
            if x>2.32:
                break
            yield dict(grid=grid,R=x,t=y)

if __name__=='__main__':
    if not __debug__ or len(sys.argv) not in (2,3) or sys.argv[2:] not in ([],['--write']):
        raise SystemExit('Use python3 -B launch_curve.py CACHE [--write]')
    table=Path(__file__).with_name('launch_curve.csv')
    data=list(rows(Path(sys.argv[1])))
    if sys.argv[2:]:
        with table.open('w',newline='') as f:
            w=csv.DictWriter(f,['grid','R','t'],lineterminator='\n')
            w.writeheader()
            w.writerows(data)
    with table.open() as f:
        for a,b in zip(data,csv.DictReader(f),strict=True):
            assert a['grid']==b['grid'] and all(abs(a[i]-float(b[i]))<1e-10 for i in ('R','t'))
    print(len(data),'early pressures checked')
