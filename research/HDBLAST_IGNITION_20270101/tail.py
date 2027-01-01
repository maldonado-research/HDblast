"""Check strict sufficient conditions for radiation after t=500."""
from csv import DictReader
from math import exp, sqrt, tanh
from pathlib import Path

with Path(__file__).with_name('events.csv').open(newline='') as src:
    cut = next(row for row in DictReader(src) if row['event']=='cut')
N, x, v, r, m = [float(cut[k]) for k in ('N','phi','v','r','m')]
S = .5*v*v + .1*tanh(x/.05)**2
k = .25*exp(-2*N)
u = m*k*k
assert 0 < S < 1e-13 and 1e-6 < r < 1.01e-6
assert 0 < k/(2*r) < 1.5e-54 and 0 < u/(2*r) < 1e-100
assert .1*tanh(.001)**2 > 1e-13
assert 80*(1-.001**2)**2 > 79 and 2*(1-.001**2) > 1.99
cap = 1.011e-6
assert 2*cap+cap**2+2*cap*1e-100 < .0015**2
beta, g = .02,.05
assert beta/sqrt(79) + beta*g/79 < .003
loss = min(2*(g-beta),1.99*beta)-3*.0015*beta/sqrt(79)
assert loss/1.003 > .039 > 4*.0015
assert 1.003/.997 < 1.01
assert 1/(1+1.01e-7+.5*cap*(1+1.01e-7)+1e-100) > .999999
ratio = 1.5e-54*exp(2*59)
assert ratio/(1-ratio) < .01
print("Tail inequalities passed at 59 e-folds. Curvature upper bound",ratio/(1-ratio))
