"""Recompute the table, resolve two adjacent windows and run validated bounds."""
import csv
import math
from pathlib import Path
import runpy
import subprocess
import tempfile

here = Path(__file__).resolve().parent
m = runpy.run_path(str(here/'transport.py'))
Beam, solve, survey = m['Beam'], m['solve'], m['survey']
opening, closing, target = m['opening'], m['closing'], m['target']


def check_table():
    with (here/'cases.csv').open() as f:
        reader = csv.reader(f)
        header = next(reader)
        rows = [(mode,*map(float,data)) for mode,*data in reader]
    assert len(rows)==15 and len(header)==13
    for n,order,tol in ((512,16,1e-7),(2048,24,2e-10)):
        worst=0.
        for observed, expected in zip(survey(n,order),rows,strict=True):
            assert observed[0]==expected[0]
            for x,y in zip(observed[1:],expected[1:],strict=True):
                assert math.isfinite(x) and math.isfinite(y)
                worst=max(worst,abs(x-y))
        print('Maximum change among stored quantities',n,order,worst,flush=True)
        assert worst<tol
    for i in (4,9,14):
        assert abs(rows[i][5]-target)<1e-10
    assert rows[4][6]<1 and rows[9][6]<1
    d=rows[-1][1]
    assert .0027877<d<.0027881
    return d


def accounting(d):
    totals=[]
    for delta in (0.,d):
        trial=Beam('pulse',delta,24)
        for i in range(751):
            assert trial.source(i/1000)[1:5]==Beam('power',0.).source(i/1000)[1:5]
        delay,history=solve(trial,ages=(opening-1,opening,closing),n=2048)
        assert delay==0.
        a,b,c=history
        heat=sum(t.heat for t in history)
        work=sum(t.work for t in history)
        assert abs(heat-work-c.z*c.Y)<2e-11
        totals.append((b.integral,c.integral,c.rho,heat,work,c.z*c.Y))
    early,late,rho,heat,work,energy=(v/u for u,v in zip(*totals,strict=True))
    print('Early and late, density, cumulative heat, work and energy ratios',
          early,late,rho,heat,work,energy,flush=True)
    assert .97110<early<.97112 and abs(late-target)<1e-9
    assert 1.000236<rho<1.000317 and work<heat<1<energy


def certificate():
    with tempfile.TemporaryDirectory() as folder:
        exe=Path(folder)/'enclose'
        subprocess.run(['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                        '-Wall','-Wextra','-Werror',str(here/'bounds.cpp'),'-o',str(exe)],check=True)
        subprocess.run([str(exe)],check=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    accounting(check_table())
    certificate()
    print('Oblique transport checks passed.')
