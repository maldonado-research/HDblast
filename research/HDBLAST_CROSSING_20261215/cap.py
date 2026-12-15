"""Bound the one-burst share if a fitted one-loop force has to stay small."""
import math
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from scipy.integrate import simpson

import bound
import kinetic
import mode
import radiative
from crossings import LABELS, MPL, ROOT, compare, key, read, require

N = 160
TRIAL = 5.1e-7
EPS = .01


def cap(r, q, start, end):
    m = r['mass_GeV']
    gap = radiative.GAP if start else .5/math.e
    budget = 4*math.pi**2*EPS/gap*(m/(q['phi_exit_GeV']*end))**2
    a = bound.outward(r['y_star'])
    scale = math.sqrt(math.sqrt(6)*MPL*r['U_star']/m)
    momentum = a**2*2*math.sqrt(N*budget)/math.pi**4
    mass = scale*N**.375*budget**.625/math.pi**3
    g = math.sqrt(N*budget)/(8*math.pi)
    h = (budget/N)**.25
    # Equal couplings saturate the two Holder inequalities. Cross-check
    # the integrated Gaussian energy bound in units of the incoming kinetic energy.
    K = scale*math.sqrt(h)
    x = np.linspace(0.,6.,1001)
    cost = 4*N*h*h/math.pi**2*simpson(x*x*np.exp(-math.pi*x*x)*(x*a*a+K),x=x)
    require(math.isclose(cost,mass+momentum,rel_tol=1e-9), 'Gaussian cost')
    rms = math.sqrt(N*budget)*math.hypot(math.sqrt(1.5/math.pi)*a**2,K)/math.pi**3
    integral = 4*N*h*h/math.pi**2*simpson(x*x*np.exp(-math.pi*x*x)*np.hypot(x*a*a,K),x=x)
    require(mass < integral < min(rms,mass+momentum), 'Jensen and triangle')
    inherited = q['residual_04']*(end/.04)**2*(30/N)*(g/.01)**2
    inherited *= gap/radiative.GAP
    require(math.isclose(inherited,EPS,rel_tol=1e-9), 'force budget')
    return dict({k:r[k] for k in LABELS}, start=start, end=end, N_max=N, tolerance=EPS,
                sum_h4_max=budget, g_max=g, K_equal=K, Q=a,
                momentum_cap=momentum, mass_cap=mass, equal_integral=integral, share_cap=rms)


def probes(strong):
    # Check two formation scales using the same mode solver in a shorter
    # interval than the large-coupling runs. Only the endpoints are sampled.
    cases = []
    h = math.sqrt(8*math.pi*TRIAL/N)
    for r in sorted(strong,key=lambda x:x['U_star'])[::len(strong)-1]:
        lam = math.sqrt(r['mass_GeV']/(h*math.sqrt(6)*MPL*r['U_star']))
        require(16*lam < r['sigma_star'], 'probe starts before exit')
        cases.append(dict(model='expanding', U=r['U_star'], y=r['y_star'], lam=lam))
    times = mode.TIMES
    try:
        mode.TIMES = (12,16)
        bg = mode.background(cases)
        coarse = mode.spectrum(bg,1/256)
        fine = mode.spectrum(bg,1/512)
        require(mode.independent(bg,fine)<1e-10, 'weak spinor comparison')
        require(np.max(abs(fine-coarse))<1e-9,'weak step')
        for i,t in enumerate(mode.TIMES):
            number = 4*math.pi*simpson(fine[i,2]*mode.K**2,x=mode.K)
            energy = 2*math.pi**2*simpson(fine[i,2]*mode.K**3,x=mode.K)
            print('weak probes', t, number,energy)
            require(np.max(abs(number-1))<.002 and np.max(abs(energy-1))<.002, 'seed')
    finally:
        mode.TIMES = times


def main(write):
    prior = {key(r):r for r in read(ROOT/'radiative.csv')}
    stars = read(ROOT/'crossings.csv')
    # Full-interval alternation of the shifted chord at 0, 1/e and 1.
    x = np.linspace(0.,1.,20001)[1:]
    require(np.max(abs(-.5/math.e-x*np.log(x))) <= .5/math.e, 'full interval')
    data = [cap(r,prior[key(r)],start,end) for r in stars
            for start,end in ((.02,.04),(.5,1.),(0.,1.))]
    require(len(data)==135, 'bounds')
    compare(ROOT/'cap.csv',data,write,1e-9)
    limits = {key(r):r for r in data if r['start']==0.}
    for start,limit in [(.02, .000705),(.5, .00001263),(0., .00000634)]:
        sample = [r for r in data if r['start']==start and r['drag']==.3]
        require(len(sample)==40 and max(r['share_cap'] for r in sample)<limit, 'ceiling')
    strong = [r for r in stars if r['drag']==.30]
    require(all(TRIAL<limits[key(r)]['g_max'] for r in strong),'trial width')
    turns = kinetic.compute('weak.csv',kinetic.samples(strong,[0],(N,)),write,g=TRIAL)
    for r in turns:
        require(r['visible_fraction']+r['gas_fraction']<limits[key(r)]['share_cap'],
                'weak check')
    require(max(r['visible_fraction'] for r in turns)<2.373e-6 and
            max(r['visible_fraction']+r['gas_fraction'] for r in turns)<4.627e-6, 'trial fractions')
    probes(strong)


if __name__=='__main__':
    main('--write' in sys.argv)
