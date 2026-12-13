"""Energy, scalar variation and impulse tests for a passive line at the shell."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path
import sys

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")

# Replay the common input constants and integrated mass-work estimate.
root = Path(__file__).resolve().parent.parent
if len(sys.argv) > 1:
    root = Path(sys.argv[1])
old = run_path(str(root/'HDBLAST_AFTER_CREST_20261213'/'waves.py'))
old['check_inputs'](root/'HDBLAST_PAIR_SOURCE_20261213'/'previous'/'inputs.zip')
old['mass']()
eps, B, c, X, lam, U, rho, mu, q, a, pi0, pi1, delta, K = [
    old[key] for key in ('eps', 'B', 'c', 'X', 'lam', 'U', 'rho', 'mu', 'q',
                         'a', 'pi_lo', 'pi_hi', 'delta', 'K')]
T = 434*10**7
J = 249
force = F('4e-9')


def variation():
    s_max = 9/a
    assert (lam+1)*s_max < T
    # Lossless comparison line, including the finite approximation allowance.
    D, z = F('1.5'), F(2)
    assert 6*D < s_max <= 7*D
    assert 4*z*F('.020002')*6*(s_max-D) < (F('3.16')*a**2)**2
    assert F('3.16')+9*F('1e-6')/a**4 < F('3.2')
    assert F('15.5')+F('3.2') <= F('18.8')
    assert 17*F('.03')+F('.032')*F('8.97')+18 <= F('18.8')
    source = 302*F('.009')+F('18.8')+9*(F('.012')+force)
    assert 2*source < 44 and B*source < J*lam
    # Constants used for the scattering inequalities.
    assert sum(F(8**i, factorial(i)) for i in range(14)) > 1000
    assert sum(F(1, factorial(i)) for i in range(6))+F(7, 6*720) < F('2.72')


def upper(S, xcap, width):
    # Conditional on both stopping limits, with xcap bounding magnetic norm.
    assert (eps*B*xcap/a**4)**2*2*S < F('.96')*force**2
    assert eps*B*width/(lam*a**3) < F('3.4e-15')
    assert eps*S/a**4 < F('8e-14')
    assert (eps*F('.028')*K/a**3)**2*S < (F('1e-10')-F('7e-42'))**2
    room = S*(1-F('.002'))-F('2e-28')-J*width
    assert room > 0 and room**2 > F('2.8e-6')**2*S


def gain(length, transverse2):
    z = pi1*T*(mu**2+transverse2)/(rho*length)
    assert 0 < z < 64
    return F('.999')*q**2*rho**2*length**3*(1-z/64)**64/(2*pi1**3*F('2.72')*T)


def compare(S, G, minimum, error, allowance):
    assert error < (allowance-1)**2
    margin = minimum-S-allowance**2
    assert G > minimum and margin > 0 and margin**2 > 4*allowance**2*S


def single():
    R = 3*10**8
    S = 65*10**9
    upper(S, X+c*R, 2*X*R+c*R**2/2)
    assert pi0*T*U**2 > 8*rho*10*R
    err = q**2*U**2*(mu**2+U**2)/(4*pi0**2*delta)
    compare(S, gain(R, 0), 70*10**9, err, 9)
    print('One mode, Q+ <', S, 'vacuum gain > 7e10')


def pair():
    R = 16*10**8
    S = 305*10**9
    assert F('.472')**2 > F(2, 9) and F('.4083')**2 > F(24, 144)
    upper(S, X+F('.4083')*c*R, 2*F('.472')*X*R+c*R**2/12)
    assert F('.958')**2 > F(11, 12) and F('.9428')**2 < F(8, 9)
    assert F('.958')*R+U < 16*10**8 and pi0*T*U**2 > 8*rho*R
    dw = F(1, 20000)
    G = 0
    for i in range(1, 49):
        w = dw*i
        transverse2 = (F('.958')*R)**2*w**7
        assert transverse2 < 4
        length = F('.9428')*(1-w)**5*R-2
        assert length > 0
        G += dw*gain(length, transverse2)
    err = 48*dw*q**2*U**2*(mu**2+(U+2)**2)/(4*pi0**2*delta)
    compare(S, G, 310*10**9, err, 2)
    print('Two modes, Q+ <', S, 'summed polar gain > 3.1e11')


if __name__ == '__main__':
    variation()
    single()
    pair()
