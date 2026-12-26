"""Rational inequalities for the gradual, delayed source in source.md."""
from fractions import Fraction as Q
from math import factorial


e, ref, margin = Q('1.8'), Q('.10278215'), Q('1.01')
a_lo, a_hi = Q('2.05912602'), Q('2.05912603')
b_lo, b_hi = Q('1.33073821'), Q('1.33073822')
g_lo = 3*a_lo/e - e/a_lo
g_hi = 3*a_hi/e - e/a_hi
s_lo, s_hi = (a_lo-b_hi)/(2*e), (a_hi-b_lo)/(2*e)


def exp_bracket(x):
    assert 0 <= x < 2
    partial = sum(x**k / factorial(k) for k in range(21))
    return partial, partial + 2*x**21/factorial(21)


def at(age):
    """Evaluate enclosing intervals at an effective age, not a wall time."""
    x = Q(age)
    low = g_lo/(8+(g_hi/s_lo-8)*exp_bracket(g_hi*x)[1])
    high = g_hi/(8+(g_lo/s_hi-8)*exp_bracket(g_lo*x)[0])
    assert 0 < low < high and g_lo > 8*high
    dr_lo, dr_hi = g_lo-8*high, g_hi-8*low
    b_min, b_max = a_lo-2*e*high, a_hi-2*e*low
    assert b_min > 0
    scale = (margin/800)**2*ref**5
    return (low, b_min, e*dr_lo/(6*b_max), e*dr_hi/(6*b_min),
            scale*dr_lo**2/high**3, scale*dr_hi**2/low**3)


def modes():
    # Retained spherical degrees. Recheck the bounds of the previous modes.md.
    h = Q(1, 2000)
    def tail(k):
        return Q(3, 8)**23 * sum(Q(factorial(k)*23**j, factorial(j))
                                  for j in range(k+1))

    low = (Q('.2')+h)**4
    loss = 24*h+h*h*(3+2*h)+low+2*tail(4)
    assert 1-loss/24 > Q('.9994')
    extra = 6-6*h-h*(2+2*h)-low-tail(3)
    assert 24*(1+Q(1, 32)+Q(1, 64)) == Q('25.125')
    assert extra/(Q('25.125')+correction(h)) > Q('.237')
    assert h*(24+4*h*6+6*h*h*2+5*h**3) < Q('.0121')
    k = Q('1e-6')
    assert (6*k*12+12*k*k*4+8*k**3*2)/24 < Q('1e-5')
    assert 4350*(1+Q('1e-5')) < 4484


def correction(h):
    """Upper power bound over all nonradial degrees, minus I_4."""
    return 24*h+4*h*(8+6*h)+6*h*h*(3+2*h)+5*h**3*(2+h)


def verify():
    assert a_lo**2 < 1+e*e < a_hi**2
    assert b_lo**2 < 1+e*e-8/e**2 < b_hi**2
    b, j = Q('1.33'), Q('.205')
    assert b_lo > b and Q('2.55') < g_lo < g_hi < Q('2.56')
    assert 0 < s_lo < s_hi < Q('.203') and 8*s_hi < g_lo
    assert g_hi**2/32 < j and 800**2*(s_hi/ref)**5 < 4350**2
    assert 2*e*g_hi < 8*a_lo and 3*g_lo/2 > 4*s_hi
    assert at('.05')[0] > Q('.192') and at('.47')[1] > Q('1.66')
    sigma, _, _, beta, _, width_sq = at('.75')
    assert sigma > Q('.064') and beta < Q('.336')
    f = Q('.000532')
    assert width_sq < f**2

    # D is concave in the angular range. Use the mean of G, not its maximum.
    peak, floor = Q('.005'), Q('1e-8')
    assert (peak*(2-peak))**3 < Q('.001')**2
    q0 = floor+Q('.001')
    d, edge = Q('.0061'), Q('.0071')
    assert (q0+Q(5,4)*f)**2 < (edge*(2-edge))**3
    assert (q0+Q(5,8)*f)**2 < (d*(2-d))**3
    assert edge*(2-edge) < Q(1,2)
    pi = Q(22,7)
    assert peak**2*27*pi**2/(16*Q('.124')**2) < Q('.165')**2
    assert (f*Q(5,8))**2 < Q('.0048')**3
    width_rate = Q('.0063')
    assert (3*g_hi/2)*Q('.0048')/(3*(1-edge)) < width_rate
    assert Q('.165')+width_rate < Q('.172')

    # Ramp, then full launch before and during steering.
    assert e*(g_hi-8*Q('.192'))/(6*b) < Q('.24') and Q('2.5')*Q('.24') < 1
    assert -Q('.70') < 16*Q('.192')-g_hi-2*e*j/b
    assert 16*Q('.203')-g_lo < Q('.70')
    assert e/(6*b)*(Q('.70')+width_rate) < Q('.16')
    assert j+2*e*j/(6*b)*(Q('.70')+5*pi+width_rate) < Q('1.73')
    assert Q('.70')+width_rate-30*(1-d) < 0
    assert max(g_hi,16*s_hi-g_lo) < Q('2.56')
    for lapse, rate in ((b,width_rate), (Q('1.66'),Q('.172'))):
        assert e/(6*lapse)*(rate+d*(Q('2.56')+2*e*j/lapse)) < Q('.036')
    assert j*(1+2*Q('.036')) < Q('.220')
    print('Source slopes and store bounds hold for all response times.')

    # Spectral power at every angle, then entropy integrated over the support.
    assert Q('.336')*d < Q('.24')
    assert (e*10**6)**2*Q('.064')*Q('.76') > 10**12*ref
    assert 10**18*floor > 2000**3
    modes()
    gl, gh = Q('1.1322'), Q('1.1323')
    assert (12*(gl-1))**3 < 4 < (12*(gh-1))**3
    for jac, fraction, bound in ((gl,Q('.88'),Q('.879')), (1,1,Q('.996'))):
        assert (margin*jac*bound)**2*(1-Q('.336')*d)**5 > 1
        assert bound < fraction*Q('.9994')
    assert 24/(2*margin) > 11
    assert Q('.237')*(1-Q('.0121')*Q(5,4)/11) > Q('.236')
    print('Soft edges pass with 12% uniform capacity loss. Both profiles pass at zero loss.')
    print('Local entropy excess above 0.236 per energy at launch fraction >= 1/2.')

    # At s=.60 (effective age .55), even the unsteered pair member fails at 12.5%.
    _, _, beta_min, _, width_min_sq, _ = at('.55')
    f_min = Q('.00026')
    assert beta_min > Q('.31') and width_min_sq > f_min**2
    assert (Q(5,4)*f_min)**2 > (4*Q('.00118'))**3
    assert (margin*gh*Q('.8752'))**2*(1-Q('.31')*Q('.00118'))**5 < 1
    assert 10**18*Q(5,8)*f_min > 50000**3
    assert Q('.875')*(1+correction(Q(1,50000))/24) < Q('.8752')
    print('At 12.5% loss the prescribed soft profile fails at s=0.60 for every delay.')

    # A bracket on the amount of angular broadening at 10% uniform loss.
    c_lo, c_hi = Q('1.058'), Q('1.0584')
    assert (3*c_lo)**3 < 32 < (3*c_hi)**3
    supply = Q('.9')*Q('.9994')
    jac = 1+c_lo*Q('.101')
    assert (margin*jac*supply)**2*(1-Q('.336')*d)**5 > 1
    assert f_min**2 > (4*Q('.001'))**3 and 10**18*f_min/2 > 50000**3
    upper = Q('.9')*(1+correction(Q(1,50000))/24)
    jac = 1+c_hi*Q('.095')
    assert (margin*jac*upper)**2*(1-Q('.31')*Q('.001'))**5 < 1
    print('At 10% loss, taper <= 0.095 fails and 0.101 to 0.125 passes.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    verify()
