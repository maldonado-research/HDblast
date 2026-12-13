"""Independent oscillator sums for a prescribed half-sine and a delayed copy."""
import cmath
from math import fsum, pi, isclose

if not __debug__:
    raise SystemExit("Keep assertions enabled.")


def integral(k):
    # Integral of sin(pi s) exp(-i k s), from zero to one.
    if k == pi:
        return -0.5j
    return pi*(1+cmath.exp(-1j*k))/(pi*pi-k*k)


for R in (-1,1):
    for N in (1,8,128,2048):
        omega = [(n+(1 if R==-1 else .5))*pi for n in range(N)]
        first = [integral(k) for k in omega]
        static = (1-R)/4 * (2/pi)**2
        E1 = static + fsum(abs(v)**2 for v in first)
        assert .25 <= E1 <= .50000000001
        if N==2048:
            assert abs(E1-.5)<1e-10
        for sign in (-1,1):
            # Compute by translation at each actual frequency, with z=1.
            energy = static*(1+sign)**2 + fsum(
                abs(I+sign*cmath.exp(-2j*k)*I)**2 for k,I in zip(omega,first))
            assert isclose(energy/E1,(1-sign*R)**2,abs_tol=1e-20,rel_tol=1e-13)
        print("Spectrum",R,"count",N,"one pulse",format(E1,'.10f'))
print('Checked both signs and both pulses at four cutoffs.')

rho2 = (32/(9*pi*pi))/(.5+1/pi)
assert .663506 < rho2**.5 < .663507
assert .25+2/pi**2 > rho2 and (32/9+32/25)/pi**2 > rho2
assert isclose(rho2*(.5+1/pi),abs(integral(.5*pi))**2,rel_tol=1e-14)
print("Checked the sharp half-sine error threshold.")
