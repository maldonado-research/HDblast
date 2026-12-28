"""Evaluate the covariance at all 12 extra B settings."""
from pathlib import Path
import sys,csv
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from joint import test
from transfer import grid


if __name__=='__main__':
    rows=list(test(320,grid))
    path=base/'expanded.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-10,rtol=1.e-6)
    print('Additional B covariances checked')
