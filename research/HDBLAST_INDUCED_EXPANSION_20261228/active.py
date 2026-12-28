"""Test the weakest training and transfer cases on a finer grid with the weights held fixed."""
from pathlib import Path
import sys,csv
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from transfer import test
from joint import test as joint


if __name__=='__main__':
    selected=(.9,.915,.92,.93)
    rows=[{**a,**b} for a,b in zip(test(640,selected),joint(640,selected),strict=True)]
    path=base/'active.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-9,rtol=1.e-6)
    print('Finer grid checked')
