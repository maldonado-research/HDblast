"""Conditional statistics of one linear quadrature. No stochastic source in the shell."""
import json
from math import exp, hypot, pi, sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import DOP853 as RK
from scipy.optimize import brentq
from scipy.special import ndtr

doc = json.loads((Path(__file__).resolve().parent/'base/base/input.json').read_text())
rate = doc['rate']
readout = 500000.
seed = 1e-63


def transfer(p, launch, split):
    src = doc['inputs'][f'{p}-{launch}']
    B = src['B']
    c = src['crossings']['contact']
    tx, jx = np.array(src['incident']).T
    final = readout/rate
    grid = np.r_[tx[tx < final], final]
    if split:
        grid = np.sort(np.r_[grid, (grid[1:]+grid[:-1])/2])
    j = np.interp(grid, tx, jx)
    z = np.array([c['a'], c['H'], c['mass'], c['phi'], c['u'], 1., 0., 0., 1.])

    def rhs(z, inc):
        a,H,m,phi,u,x,y,X,Y = z
        v = phi/.0012
        h = 1e6*phi
        b = 95*(h*h+.01)**(-.1)/(1+(h/69)**2)
        F,P = inc**2, (inc-b*u)**2
        e = .01272*v*v*(3-2*v)+.5*u*u
        k = 12/a
        return (a*H, a**-2-2*m/a**4-(1+e)*3*u*u-F-P,
                -2*a**4*((1+e+H)*F-(1+e-H)*P),u,
                2*b*inc-(b*b+3*H)*u-(6*.01272/.0012)*v*(1-v),
                k*y, (B*u-k)*x, k*Y, (B*u-k)*X)

    stages = np.empty((RK.n_stages,len(z)))
    for i,dt in enumerate(np.diff(grid)):
        stages[0] = rhs(z,j[i])
        for r in range(1,RK.n_stages):
            w = z + dt*(RK.A[r,:r] @ stages[:r])
            stages[r] = rhs(w,j[i]+(j[i+1]-j[i])*RK.C[r])
        z += dt*(RK.B @ stages)
    a,H,m,phi,u,x,y,X,Y = z
    k = 12/a
    beta = sqrt(k/(B*u-k))
    A,C = x+beta*y, X+beta*Y
    density = seed*(x*x+y*y)*(c['a']/a)**4
    return np.array([A,C,u,density])


def report(p):
    A,C,u,r = main = transfer(p,16384,False)
    fine = transfer(p,16384,True)
    low = transfer(p,8192,False)
    err = max(abs(fine/main-1))
    drift = max(abs(low/main-1))
    src = doc['inputs'][f'{p}-16384']
    L = 50e-6/1.973269804e-16
    one = 12/(12*pi*pi*(2.435e18*L)**2*src['crossings']['contact']['a']**4)
    N = seed/one
    delta = hypot(1,C/A)/(2*sqrt(N))
    B = src['B']
    clock = rate/sqrt((12/4.7)*(B*.155-12/4.7))

    def quantile(prob):
        def cdf(t):
            x = exp(-t/clock)
            return ndtr((1-x)/delta)+ndtr((-1-x)/delta)
        return brentq(lambda t:cdf(t)-prob,-1e5,1e6)

    target = ([1.678490527e16,4.777625378e12,.155616465,2.231994319e-23],
              [3.390644732e16,8.594444546e12,.154885277,9.065699052e-23])
    qs = [quantile(q) for q in (.025,.16,.5,.84,.975)]
    if not (np.allclose(main,target[p],rtol=1e-7,atol=0) and err<1e-9 and drift<5e-6
            and 1.833<N<1.834 and .003383<ndtr(-1/delta)<.003385
            and 6e-8<C*C/(A*A+C*C)<9e-8
            and np.allclose(qs,[-5431,-3120,0,4565,12771],rtol=0,atol=.5)):
        raise ArithmeticError('linear transfer or statistics changed')
    print('Pulse',p,'A C u r',*(f'{v:.10g}' for v in main))
    print('N, relative sd, opposite sign, y variance fraction',N,delta,
          ndtr(-1/delta),C*C/(A*A+C*C))
    print('Timing proxy 2.5%, 16%, 50%, 84%, 97.5%',*(round(q,3) for q in qs))
    print('Max relative shifts from halving and launch change',err,drift)


if __name__=='__main__':
    for p in (0,1):
        report(p)
