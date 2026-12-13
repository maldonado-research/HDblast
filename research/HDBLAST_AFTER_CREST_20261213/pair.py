"""Two active polar modes, including independently chosen helicities."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

source = run_path(str(Path(__file__).with_name('waves.py')))
eps, B, c, X, lam, U, rho, mu, q, a = [
    source[key] for key in ('eps', 'B', 'c', 'X', 'lam', 'U', 'rho', 'mu', 'q', 'a')]
pi_lo, pi_hi, delta, K = [source[key] for key in ('pi_lo', 'pi_hi', 'delta', 'K')]
source['mass']()


def polar(t, T, R, S, J, w, beta, gamma, Gmin, density, trace, force, impulse):
    t, S, w, beta, gamma, density, trace, force, impulse = map(
        F, (t, S, w, beta, gamma, density, trace, force, impulse))
    assert F('.03') <= t <= 9 and (lam+1)*t/a < T
    assert F('2.828')**2 < 8 and F('3.317')**2 > 11
    assert 0 < w < 1 and 11*R**2*w**7 < beta**2
    assert 0 < gamma < F('2.828')*(1-w)**5*R-beta
    assert F('3.317')*R+U < 10**9
    assert pi_lo*T*U**2 > 8*rho*F('3.317')*R

    # Work and scalar forcing, with both impulses at their allowed limits.
    xcap = X+F('1.415')*c*R
    assert F('1.415')**2 > 2
    W = 2*F('1.415')*X*R+c*R*R
    assert eps*S/a**4 < density and F('2.2e-48') < density
    assert (eps*F('.028')*K/a**3)**2*S < (trace-F('7e-42'))**2
    assert (eps*B*xcap/a**4)**2*(2*S)/F('.96') < force**2
    assert eps*B*W/(lam*a**3) < impulse
    post = F('.02') if t <= 7 else F('.032')
    slopes = 17*t if t <= F('.055') else 17*F('.03')+post*(t-F('.03'))
    assert B*(2*151*F('.009')+slopes+t*(F('.012')+force)) < J*lam
    room = S*(1-F('.002'))-F('2e-28')-J*W
    assert room > 0 and room**2 > F('2.8e-6')**2*S

    # Uniform lower cost on the polar cap of the mode being tested.
    z = pi_hi*T*(mu**2+beta**2)/(rho*gamma)
    assert 0 < z < 64
    gain = w*F('.999')*q*q*rho**2*gamma**3*(1-z/64)**64/(2*pi_hi**3*F('2.72')*T)
    err = w*q*q*U*U*(mu**2+(U+beta)**2)/(4*pi_lo**2*delta)
    assert gain > Gmin and err < 1
    assert Gmin > S+4 and (Gmin-S-4)**2 > 16*S
    print('Two modes, time', t, 'Q+ <', S, 'polar cap gain >', Gmin)


if __name__ == '__main__':
    polar('.03', 15000000, 700000, '1.2e5', 38, '.007', '.067', '1910000',
          190000, '3.1e-20', '6e-14', '4e-15', '1e-20')
    polar('.055', 27000000, 1400000, '6e5', 43, '.006', '.078', '3840000',
          900000, '1.6e-19', '1.4e-13', '2e-14', '4e-20')
    polar('7', 34*10**8, 3*10**8, '2.2e10', 40, '.0014', '.103', '840000000',
          39000000000, '5.7e-15', '2.6e-11', '7e-10', '1.5e-15')
    polar('9', 434*10**7, 3*10**8, '2.2e10', 42, '.0014', '.103', '840000000',
          22100000000, '5.7e-15', '2.6e-11', '7e-10', '1.5e-15')
