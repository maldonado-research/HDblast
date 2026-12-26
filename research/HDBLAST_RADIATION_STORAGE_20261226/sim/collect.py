"""Recreate the two-branch transport table in the current directory."""
from propagate import batch, output, names

cases = [(0,0,1000,16,96,k) for k in names]
cases += [(t,2,1000,10,96,k) for t in (.0001,.00016) for k in names]
cases += [(t,2,1000,10,96,k) for t in (.00028,.00032) for k in (0,5)]
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions for this calculation.')
    output('observations.csv',batch(cases))
