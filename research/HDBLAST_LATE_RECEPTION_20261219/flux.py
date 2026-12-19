"""Independent checks of the late receiver flux and clock reconstruction.

Run python3 -I -B flux.py beside receive.py. The only dependency is NumPy.
"""
from pathlib import Path
import runpy

import numpy as np
from numpy.polynomial import Chebyshev


def check(profile, ell=2):
    """Use the analytic source, inverse-radius background, and both wall laws."""
    t = profile
    u, r, R = t['u'], t['r'], t['R']
    e, B, L = 1.8, 9/8, ell*(ell+2)
    A = np.hypot(1., e)
    g = 3*A/e-e/A
    sig0 = (A-np.sqrt(A*A-8/e**2))/(2*e)
    sig = g/(8+(g/sig0-8)*np.exp(g*u))
    j = g-8*sig
    b, bt = A-2*e*sig, 2*e*sig*j
    z, mu = 1/r, e**2*(A*A-b*b)
    H = np.sqrt((B+R)**2-1-z*z+mu*z**4)
    N = (B+R+H)/(z*b)
    C0 = (z-2*mu*z**3-bt)/b
    logN = N*(H-4*R)+C0
    Je = sig*j
    Q0 = 2*Je*(e/r)**3/N**2

    # Reconstruct the beam from the initial optical expansion, not h at the wall.
    q, Te, Tw = t['q'], t['clock'], t['T']
    lag, age = Tw/N, Te-Tw/N
    ax0 = (t['theta']+t['kappa'])/3+(b/(2*e)-2*sig)*q
    area = (1-e/r)*e*ax0/b + b*z*t['d']
    I = b*z*t['w']-t['wx']/2
    lagprime = t['Mgeo']-I+t['Pgeo']-t['psi']-C0*lag
    source = ((j-8*sig)*(q+j*Te)+t['F'])/j
    sample = (8*sig-j)*age
    beam = -3*area+3*H*Tw
    redshift = -q-2*lagprime
    fraction = source+sample+beam+redshift
    direct = ((t['F']-8*sig*q)/j-3*area-2*t['alpha']
              -(8*sig-j-3*N*H-2*logN)*lag)
    flux = Q0*fraction

    def polynomial(values):
        return Chebyshev.fit(u, values, len(u)-1, domain=[u[0],u[-1]])

    def prime(values):
        return polynomial(values).deriv()(u)

    # Clock inversion with the carried initial value and the measured profile.
    rhs = .5*np.sqrt(Je)*(t['flux']/Q0-source-beam)
    primitive = polynomial(rhs).integ(lbnd=u[0])
    inferred = (np.sqrt(Je[0])*age[0]+primitive(u))/np.sqrt(Je)

    # Equal-age scalar Gauss and radiation energy balance.
    stored = t['dgeo']
    expansion = prime(3*t['Pgeo']-L*t['hgeo'])/N
    gauss = -t['R4geo']/6-4*R*stored
    energy = (prime(stored)/N+4*H*stored+4*R*expansion/3
              -L*z*z*t['Mgeo']/3)

    def peak(values):
        return float(np.max(np.abs(values)))

    def discrepancy(residual, reference):
        return peak(residual)/peak(reference)

    components = {'source': source, 'sample': sample, 'beam': beam,
                  'redshift': redshift, 'fraction': fraction}
    residuals = dict(
        components=max(discrepancy(y-t[k], y) for k,y in components.items()),
        direct=discrepancy(direct-fraction, fraction),
        flux=discrepancy(flux-t['flux'], flux),
        derivative=discrepancy(2*prime(age)-redshift, redshift),
        integral=discrepancy(inferred-age, age),
        gauss=discrepancy(gauss-flux, flux),
        energy=discrepancy(energy-flux, flux))
    # For the fitted polynomial alone, |T_j| <= 1 on the entire interval.
    def lower(values):
        a = polynomial(values).coef
        return float(a[0]-np.sum(np.abs(a[1:])))

    margins = [lower(source), lower(source+sample+beam), lower(-fraction)]
    return residuals, margins


def main():
    solve = runpy.run_path(str(Path(__file__).with_name('receive.py')))['solve']
    for n in (49, 53):
        real, diff = solve(n=n, end=.75)
        for label, profile in [('physical',real),('difference',diff)]:
            errors, signs = check(profile)
            print(n, label, 'max residuals / peak signal')
            print(' '.join(f'{k}={x:.3g}' for k,x in errors.items()))
            if label == 'physical':
                print('interpolant margins (source, subtotal, -fraction)',
                      *(f'{x:.9f}' for x in signs))
                if not all(x > 0 for x in signs):
                    raise ArithmeticError('Lost the signed flux contrast')
            limits = {'energy': 1e-5, 'gauss': 1e-6}
            if not all(v < limits.get(k, 1e-8) for k, v in errors.items()):
                raise ArithmeticError('Flux consistency check failed')


if __name__ == '__main__':
    main()
