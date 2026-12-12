"""Upper bound on transfer via one homogeneous SU(2) configuration. See uniform.md."""
from fractions import Fraction as F
from math import pi, sqrt
from pathlib import Path
import runpy
import sys

import numpy as np


def check(history):
    """Upper-bound TV on the piecewise-linear interpolants of a and u separately."""
    a,u = np.asarray(history)[:,[2,17]].T
    A = a[-1]*u[-1]
    variation = max(abs(a))*sum(abs(np.diff(u)))+max(abs(u))*sum(abs(np.diff(a)))
    if not (a[0]*u[0]==0 and min(a)>0 and abs(A)+variation < 1.48 and
            A*sqrt(.99)>.18):
        raise ArithmeticError('Review gauge drive and handoff')
    return float(abs(A)+variation), float(A*sqrt(.99))


def threshold():
    """Rational guard for B >= 100. The ratio increases with pi, use a lower bound."""
    b = 100
    c = F('1.0001')
    # sqrt(1+B^-2) < c. Bound |q|^3/3 + |q| after dividing by B^3.
    upper = 1/F(b)**4 + F('1.48')*(c**3/3+c/b**2)
    if not (1 + F(1,b**2) < c**2 and upper < F('0.494')):
        raise ArithmeticError('Could not exclude first crossing')
    p = F('3.14159')
    alpha = F('.05')
    for g, lower in [(16, 5_770_000_000), (6, 2_160_000_000)]:
        D = g*p*p/30
        ratio = 2*(4*p*alpha)*D/3 * (2*p*F('.18')/(alpha*F('.1')))**4
        if ratio <= lower:
            raise ArithmeticError('Energy gap changed')
    return float(upper)


if __name__ == '__main__':
    print('Upper bound at a putative crossing', threshold())
    for g in (16,6):
        ratio = 2*(4*pi*.05)*(g*pi**2/30)/3*(2*pi*.18/(.05*.1))**4
        print('Degrees, ratio floor, critical a|u|',g,ratio,.18/ratio**.25)
    launch = runpy.run_path(str(Path(__file__).with_name('launch.py')))['run']
    for n in map(int,sys.argv[1:]):
        for mix in (0,1):
            print(n,mix,*check(launch(n,mix,True)['history']),flush=True)
