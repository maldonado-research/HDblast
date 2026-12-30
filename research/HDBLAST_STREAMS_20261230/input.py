"""Reduce the no-direct-drive fine scalar diagnostics to a common source program."""
import csv
from pathlib import Path
import sys


def reduce(folder,target):
    rows = []
    with (folder/'fine_disabled.csv').open() as f:
        for i,d in enumerate(csv.DictReader(f)):
            if i % 4:
                continue
            u,s,J,B,p,sig = (float(d[k]) for k in ('u','s0','J','Bcharge','pe','Sigma'))
            assert abs(u-i/32000)<1e-15 and abs(p)<=sig and J>=0
            rows.append([format(u,'.6f'),*(format(x,'.15g') for x in (s**3*J,p/sig,s**3*B))])
    assert len(rows)==4129
    with target.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['u','L','w','Q'])
        w.writerows(rows)


if __name__=='__main__':
    reduce(Path(sys.argv[1]),Path(sys.argv[2]))
