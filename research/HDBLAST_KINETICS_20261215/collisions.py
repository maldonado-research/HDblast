"""Exact inequalities for collisions.md. Run with python3 -I -B collisions.py."""
from fractions import Fraction as F
from math import exp, hypot, pi, sqrt

END, MU, G, ETA = map(F, ('.01', '.01', '5.1e-7', '.0001'))
N = 160
BMIN, BMAX = F('1.477'), F('1.478')
PI_LO, PI_HI = F('3.14'), F(22, 7)
H0, H1 = F('.494'), F('.501')
S0, S1 = F('.00238'), F('.00290')
V0, V1 = F('.00060'), F('.00072')
A0, A1 = 288000, 295000
INVERSE = F('.24')
L0, L1 = 342, 428
D0, D1 = V0*L0/5, V1*L1/5


def constants():
    # Use q in [20/a^2,20/a^(3/2)] and a <= 1/(1-END).
    assert (N*BMIN)**2*(1-END)**3 > (A0*8*PI_HI**2*G*20)**2
    assert N*BMAX < A1*8*PI_LO**2*G*20
    kap = F('.99979')
    assert kap**2 < 1-4*MU**2 and kap*(1-END)/2 > H0
    assert (1-4*MU**2)/4+(MU*F('1.05'))**2 < H1**2
    assert H0/F('.0089') > 10 and 10**6 > 1000*720
    assert F('.00132')*F('.916')*F('.999')*(1-END)/H1 > S0
    assert (V1*END**2)**3 < F('5e-6')**4
    assert F('.00138')*(F('1.031')/H0 +
                        F('5.7')*F('2.6')*F('5e-6')/F('.0095')) < S1

    # Bose and Fermi state factors of the inactive daughters are not included.
    assert F('1.54')**2*27 > 64
    assert 1+1+F(1,2)+F(1,6)+F(1,24) > F('2.7')
    assert 16*(F('.541')/kap)**3 < F('2.6')
    inv = F('.00138')*F('2.6')*F('1.54')*2*F('.541')/(F('2.7')*F('.0095'))
    assert inv < INVERSE
    assert F('.54')**4 < 90*N*BMIN/(F('106.75')*24*PI_HI**4)
    assert 90*N*BMAX/(F('106.75')*24*PI_LO**4) < F('.541')**4
    assert S0*A0/2 > L0 and S1*A1/2 < L1
    assert D0 == F('.04104') and D1 == F('.061632')
    assert D1/V0 == F('102.72')
    print('Inverse coefficient bound', float(inv))


def thresholds():
    # Use exp(-x) >= 1-x. Each row uses its own lower cross section.
    for sigma, level in (('2000','.00467'), ('50','.00199'), ('.5','.000630'),
                         ('.005','.000199'), ('5e-6','.0000354')):
        s = F(sigma)
        low = D0*s*END**5*(1-L1*s*END**3/3-INVERSE*END)
        assert low > (F(level)/F('.54'))**4
        print('Minimum m²σ', sigma, 'lower B', float(low), 'aT above', level)
    for t, rad, tau in (('.000252628','3.32e-6','4.61e-6'), ('.000437645','1.73e-5','2.40e-5')):
        x = 2000*F(t)**3
        assert D1/V0*x < F(rad)
        assert L1*x/3 < F(tau)
        print('At n', t, 'upper B/V', float(D1/V0*x), 'upper optical depth', float(L1*x/3))


def example():
    # Illustrative floating-point evaluation only. No interval claims here.
    beta, hidden, delta = 1.4773856488888, .00035474112295445, .0001
    ratios = [1+delta*(j/(b-1)-.5) for b in (54,53,53) for j in range(b)]
    assert len(ratios) == N
    kappa = sqrt(1-4*float(MU)**2)
    jump = 1-exp(-beta*20*(1-hidden)/kappa**2)
    h = [hypot(kappa/2, float(MU)*r) for r in ratios]
    base = kappa**3*jump*float(ETA*MU**2)/(N*beta*float(G)*20)
    C = base*sum(r*r for r in ratios)
    D = base*sum(r*r/u for r,u in zip(ratios, h))
    K = N*beta/(8*pi*pi)
    freq = K*D/(20*float(G))
    print('K, C, D, hazard, B coefficient, B/V coefficient')
    print(K, C, D, freq, freq*C/5, freq/5)
    assert abs(freq-389.31333)<.00001 and abs(freq*C/5-.05163862)<1e-8


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled.')
    constants()
    thresholds()
    example()
