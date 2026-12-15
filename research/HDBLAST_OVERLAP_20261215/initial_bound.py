"""Exact checks for the finite initial interval in initial_bound.md."""
from fractions import Fraction as F
from math import factorial

N, MAX_BLOCK, QI = 160, 54, 20
G, MU, ETA, DELTA = map(F, ('5.1e-7', '.01', '.0001', '.1'))
B0, B1 = F('1.477'), F('1.478')
K0 = F('.99979')
LOW, HIGH = 1-DELTA/2, 1+DELTA/2
END, ROOT_END = F('.01'), F('.1')
SCALE = 1/(1-END)               # exp(n) <= 1/(1-n)
TC0, TC1 = F('.53'), F('.541')
G0, G1 = F('.00132'), F('.00138')
RATE = F('5.7')
GAIN_VOLUME = F('2.6')
SWEEP = F('1.031')
V0, V1 = F('.00060'), F('.00072')
T0, T1 = F('.082'), F('.089')


def setup():
    assert K0**2 < 1-4*MU**2
    assert SCALE < F('1.011') and SCALE**3 < SWEEP
    assert ROOT_END**2 == END
    assert (1+F('.000021'))**2 > 1+4*MU**2*(HIGH**2-1)
    assert 399-(1+F('.000021'))*(SWEEP-1)/(3*B0) > F('398.98')
    assert B0*F('398.98')/(QI*SWEEP) > 28
    assert F(28**5, factorial(5)) > 10**5

    def radiation(beta, pi):
        return 90*N*beta/(F('106.75')*24*pi**4)

    assert TC0**4 < radiation(B0, F(22,7))
    assert radiation(B1, F('3.14')) < TC1**4
    assert 16*(TC1/K0)**3 < GAIN_VOLUME
    assert MAX_BLOCK*ETA*MU*HIGH*SCALE**2/(G*QI) < RATE

    blocks = (54,53,53)
    variance = sum(F(b*(b+1), 12*(b-1)) for b in blocks)/N
    assert sum(blocks) == N
    assert 1+DELTA**2*variance < F('1.001')
    assert 2*K0**3*ETA*MU**2/(B1*G*QI) > G0
    assert 2*ETA*MU**2*F('1.001')*SCALE**3/(B0*G*QI) < G1


def bootstrap():
    # Test U <= V1*n^2 via monotonicity of the right side divided by U.
    small = F('5e-6')
    assert (V1*END**2)**3 < small**4
    assert G1*(SWEEP+RATE*GAIN_VOLUME*small)/2 < V1

    # Minimum post-jump eigenvalue, propagated by exp(-RATE*n) >= 1-RATE*n.
    assert RATE*END/2 == F('.0285')
    floor = (F('.99999')-RATE*END/2)*(1-RATE*END)
    assert floor > F('.916')
    # The inverse power divided by n costs at most
    # GAIN_VOLUME * V1^(3/4) * sqrt(END).
    assert (GAIN_VOLUME*ROOT_END)**4*V1**3 < F('.002')**4
    assert G0*F('.914') > 2*V0
    assert (TC0/SCALE)**4*V0 > T0**4
    assert TC1**4*V1 < T1**4
    print("Checked energy and temperature bounds for 0 < log(a) <= 0.01.")


def caps():
    c = F('.427')
    assert c > F(1,4) and (4*c-1)**2 > F(1,2)
    rate = MAX_BLOCK*ETA*MU*HIGH
    assert rate == F('.0000567')
    lower_h = F('.494')
    assert K0/(2*SCALE) > lower_h
    shell_rate = F('1.206e-6')
    assert MAX_BLOCK*ETA*MU**2*HIGH**2/lower_h < shell_rate

    def integral(width, h):
        return 5*width*(2*c*ROOT_END/T0+END/(2*h))

    all_modes = integral(rate, MU*LOW)
    tracked = integral(shell_rate, lower_h)
    assert all_modes < F('.000445')
    assert tracked < F('6.35e-6')
    assert 5*shell_rate*(c/(T0*F('.01'))+1/(2*lower_h)) < F('.0032')
    ratio = HIGH/LOW
    assert F(54,156)*ratio < F('.62')**2
    extra = 3*F('.62')*DELTA*MU**2*SWEEP/(K0*G*QI)*F('6.35e-6')/5
    assert extra < F('2.4e-6')
    print("Integrated cap ceilings, all and tracked", float(all_modes), float(tracked))
    print("Tracked projected collision allowance", float(extra))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    setup()
    bootstrap()
    caps()
