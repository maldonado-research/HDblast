"""Check the sharp number-conservation bound by independent linear programming."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

if not __debug__:
    raise SystemExit('Use assertions')

with Path(__file__).with_name('spectra.csv').open() as f:
    spec=list(csv.DictReader(f))
for s in 'AB':
    a=[x for x in spec if x['source']==s and x['label']=='coupled']
    n=np.arange(1.,513.)
    p,q=[n**3*np.array([float(x[key]) for x in a]) for key in ('occupation','planck')]
    p/=sum(p)
    q/=sum(q)
    # Choose normalized energy fractions and positive deviations above q.
    c=np.r_[np.zeros_like(p),np.ones_like(p)]
    M=np.c_[np.array([n**0,1/n]),np.zeros((2,len(n)))]
    H=np.c_[np.eye(len(n)),-np.eye(len(n))]
    res=linprog(c,A_ub=H,b_ub=q,A_eq=M,b_eq=[1,p@(1/n)],bounds=(0,None),method='highs',
                options={'primal_feasibility_tolerance':1.e-10, 'dual_feasibility_tolerance':1.e-10})
    assert res.success
    x=res.x[:len(n)]
    assert abs(sum(x)-1)<1.e-9 and abs((x-p)@(1/n))<1.e-9
    assert abs(res.fun-.5*sum(abs(x-q)))<1.e-8
    assert abs(res.fun-{'A':.32048538488,'B':.32051001875}[s])<1.e-8
    print(s,'unrestricted redistribution with fixed energy and number',res.fun)
