"""Recompute response for the A emitter at the same fitted B settings."""
from pathlib import Path
import sys,csv
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from retune import test


if __name__=='__main__':
    rows=[r for cells in (320,640) for r in test(cells,'A')]
    path=base/'common.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-9,rtol=1.e-6)
    print('Direct comparison of response at two thresholds passed')
