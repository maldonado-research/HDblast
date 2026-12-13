"""Independent checks of the spinor spectral kernel. See related.md."""
from fractions import Fraction as F
from mpmath import mp

def check(x, label):
    if not x:
        raise ArithmeticError(label)


def margins():
    # Use the outward bounds independently checked in electric.py.
    a0, a1 = F('.00155'), F('.001551')
    m0, m1 = F('.28'), F('.287')
    K0, c1 = F('1.32992276e280'), F('5.65e-9')
    K1, t0 = F('1.32992277e280'), 4*m1**2
    check(1+K1**2/(4*m0**2) < F('2.718')**1300, 'log bound')
    check(6*m1**2/K0**2 < F('.5'), 'root scale')
    err = F('9e-559')
    check((t0**2*(F('.75')+1300)+(6*m1**2)**2)/K0**2 < err, 'error')
    check(-6*m1**2-err > F('-.495'), 'shift lower')
    check(-2*m0**2+2*c1**2/a0+err < F('-.156'), 'shift upper')
    check(c1**2 < a0*m0**2, 'detuning')
    check(a1 * (m1**2 / 10**12)**2 / 2 < F('6e-30'), 'edge error')
    # log 2 = 2 atanh(1/3).
    log2lo = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(5))
    check(a0 * log2lo/2 > F('.000537'), 'moving test minimum')


def compare():
    mp.dps = 68
    q, m = mp.mpf('.303'), mp.mpf('.28611890789888017')
    k = q*q/(2*mp.pi**2)
    a = k/3
    max_error = 0
    for radius, t in [(1,'.001'), (1,'1'), (5,'10000'),
                      (10**6,'1e-12'), (10**6,'1'), (25*10**9,'10')]:
        K = mp.mpf(radius)
        T = 4*(K**2+m**2)
        z = T*mp.mpf(t)
        # Integrate the original subtracted momentum kernel after r=m sinh(u).
        U = mp.asinh(K/m)
        radial = -k*z/2 * mp.quad(
            lambda u: mp.tanh(u)**2*(1-mp.tanh(u)**2/3)/(z+4*m**2*mp.cosh(u)**2),
            [0, U/2, U])
        # Independent dispersion representation. y=T/t maps its infinite tail to [0,1].
        u0 = 4*m*m/T
        tail = a/2 * mp.quad(
            lambda y: mp.sqrt(1-u0*y)*(1+u0*y/2)*z/(T+z*y), [0,1])
        # Continuum Feynman parameter integral.
        continuum = -2*k*mp.quad(
            lambda x: x*(1-x)*mp.log1p(z*x*(1-x)/m**2), [0,mp.mpf('.5')])
        error = abs(radial-tail-continuum)
        ideal = a/2*mp.log1p(z/T)
        check(error < mp.mpf('1e-44'), 'three integrals')
        check(0 < ideal-tail < a/2*u0**2, 'finite edge')
        check(0 < tail < k*z/(24*K**2), 'fixed-frequency tail')
        max_error = max(max_error,error)
    print('Six kernel comparisons, maximum absolute discrepancy',mp.nstr(max_error,4))


if __name__ == '__main__':
    margins()
    compare()
