"""Check the analytic short-wave inequalities in short_waves.md, without a scan."""
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path
import runpy


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def verify():
    # Decimal inputs treated as exact. First check the physical scale and n.
    m4l = Q('2.435e18') * Q('50e-6') / Q('1.973269804e-16')
    # Use B^8*pi^2 to remove the fractional powers of M4L and D.
    factor = 6 * Q('.05')**8 * m4l**2 * (1000/Q('1e-5'))**4 * Q(16, 30)**3 / 2**8
    n = 520135618
    Blo, Bhi = 5200000000, 5202000000
    require(Blo < 10*n and 10*(n+1) < Bhi and
            (10*n)**8 * Q('3.1415926536')**2 < factor <
            (10*(n+1))**8 * Q('3.1415926535')**2, 'B and floor(B/10)')
    klo, khi = Q('.099'), Q('.1')
    require(klo*Bhi < n and n <= khi*10*n, 'k=n/B')

    # Bounds on the initial density and on every point before the first stop.
    lo, hi, time, H = map(Q, ('4.69', '4.71', '.011', '.02'))
    S, e, A, E = Q('.002346'), Q('.026'), Q('1.075'), 13
    seed = Q('1e-60')
    require(time < S*lo and H**2+lo**-2 < e*(2+e)
            and 2*e*hi**2 < A**2 and e*hi**4 < E, 'geometry and energy bounds')
    # Lower Taylor sum for exp(136). All omitted terms are positive.
    require(2*E < lo**4 * seed * sum(Q(136**j, factorial(j)) for j in range(181)),
            'acosh(E/E0) < log(2E/E0) < 136')
    m, d = Q('.2'), Q('2.64e-7')
    require(136**2 < d**2 * Blo**2 * klo * (m-khi), 'duration at m=.2')
    require(m*S+d*Q('.74') < Q('.000470'), 'small total variation comparison')
    target = Q('.001')
    rise = (target-m*S)/d
    require(2*rise > 4020, 'necessary variation')

    flux = Q('.02051')
    require(time/lo**2+H < flux, 'integrated incident plus reflected flux')
    J = Q('2.3')
    require(hi**2*flux/m + 2*H*A*time < J, 'external rise on fast excursions')
    require(rise-J > Q('7.4e-6')*Bhi*hi**2*S, 'mean wave energy')

    height, crest = Q('.01272'), Q('.0012')
    slope, port = Q('15.9'), 151
    require(3*height == 2*slope*crest and 95**5*10 < port**5,
            'maximum potential derivative and port amplitude')
    vm, vt, vp = Q('354'), Q('16.4'), Q('51.8')
    require(vm/hi**3 > slope*time and
            (vm/hi**3 - slope*time)**2 > port**2*2*time*flux, 'TV(M)')
    require(hi**4*(flux+height+H*2*e*time) < vt and vt+khi*vm <= vp, 'TV(T), TV(P)')
    cutoff, Mc, Pc = Q('.3'), Q('4.2'), Q('.12')
    gapM = lo**2*cutoff - Mc
    gapP = lo**2*cutoff*(cutoff-2*khi)/2 - Pc
    require(gapM > 0 and gapP > 0 and hi**4*seed/(2*klo) < Mc,
            'threshold gaps and initial state')
    count = 400
    require(vm/gapM + vp/gapP < count, 'number of relevant components')
    slow, speed, zmax = Q('.14'), Q('.34'), Q('11.5')
    require(slow < 2*klo and Mc-hi**2*slow > 1 and E < klo*zmax**2,
            'lower h on slow segments, upper sqrt(h)')
    require(Pc-(hi**4*seed)**2/(4*klo) > speed**2, 'radial derivative threshold')
    fast_dt, middle_dt = Q('4.2e-8'), Q('4.2e-7')
    require((2*zmax)**2 < (fast_dt*speed*Blo)**2*klo, 'fast radial segments')
    require(136**2 < middle_dt**2*Blo**2*klo*(slow-khi), 'duration at m=.14')
    phi_cap = cutoff*S+(A-cutoff)*count*(fast_dt+middle_dt)
    require(phi_cap < Q('.000848'), 'first monotonic displacement')

    # Cross-reference the archived coupling and cold output. These numerical
    # checks are separate from the rational bounds on the stated input box.
    prior = Path(__file__).resolve().parent.parent/'base/research/HDBLAST_GAUGE_HEATING_20261212'
    B = runpy.run_path(str(prior/'vacuum.py'))['bound'](1000)['coupling']
    require(Blo < B < Bhi and int(B/10) == n, 'archived vacuum coupling')
    runs = json.loads((prior/'results.json').read_text())['runs']
    cold = [runs[f'16384-{mix}-main']['cut'] for mix in (0, 1)]
    for row in cold:
        require(Q(str(row['t'])) < time and Q(str(row['phi'])) > Q('.00105'), 'cold cut')
    return dict(B=B, n=n, component_count_below=count,
                monotone_phi_bound=float(phi_cap), cold_phi=[row['phi'] for row in cold],
                multishell_required_variation_above=4020, multishell_mean_density_above=7.4e-6)


if __name__ == '__main__':
    print(json.dumps(verify(), sort_keys=True))
