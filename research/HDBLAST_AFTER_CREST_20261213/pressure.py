"""Rational checks for support, recovery time and integrated pressure bounds."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

p, A, b = map(F, ('.01272', '.0452588', '.013058'))


def P(v):
    return 4*v+2*v*v


C = P(p)
g = C-A
k2 = 2*C
t0_lo = F('2.72817')
marginal = F('.00437502')


def trace():
    # The old trace constant leaves enough room for the factor D on Hdot.
    xi, trace_cap, gap = map(F, ('2.4e-45', '.000314', '1e-17'))
    lower_radius = F('.94')
    assert k2 > 0 and C*lower_radius**2 < A and xi*b*b < F('2.2e-48')
    allowance = F('.0000105')
    d_cap = 2*xi*(2+p)
    assert d_cap < F('1e-43')
    assert A/lower_radius**2+2*b*b < 1
    assert 1/F('4.7')**2-allowance-A > F('5e-8') > d_cap
    # For z>=1, positive trace is below .001 z^2. D-1<1e-43 z.
    assert trace_cap*(2+p)/lower_radius < F('.001')
    assert 2*gap+d_cap < 1


def wait(v):
    # For Q=P(v), t_min=b/(Q-A) sum [(2Q b^2)/(Q-A)^2]^j/(2j+1).
    Q = P(v)
    assert Q>A
    r = 2*Q*b*b/(Q-A)**2
    assert 0 < r < 1
    scale = num = 10**18
    partial = 0
    for j in range(800):
        partial += num//(2*j+1)
        num = (num*r.numerator)//r.denominator
    return b*partial/(scale*(Q-A))


def support():
    # Qcrit=A+b^2+b sqrt(2A+b^2). Check strict lower bounds by squaring.
    q = F('.0493616584')
    assert q>A+b*b and (q-A-b*b)**2 < b*b*(2*A+b*b)
    assert q>P(p*F('.964245')) and q>C*F('.96402')
    assert P(F('.01125'))<A
    assert g*g > k2*b*b and g*g < k2*F('.01858')**2
    for fraction, t in [('1','2.72817'),('.99','3.1719'),('.98','3.8733'),
                        ('.97','5.3945'),('.965','8.5888')]:
        assert wait(F(fraction)*p) > F(t)
        print('Potential cap fraction',fraction,'requires more than',t,'proper units')


def integrated():
    # w0=(A+sqrt(g^2-2C b^2))/C. Show C-A/w0<marginal.
    w_max = A/(C-marginal)
    assert 0 < w_max < 1
    assert C*w_max > A and (C*w_max-A)**2 > g*g-k2*b*b
    for row in [('3','.001190','.9922','.231'),('3.6','.003815','.9793','.741'),
                ('4','.005565','.9728','1.081'),('5','.009940','.9611','1.931')]:
        T, cap, frac, duration = map(F, row)
        budget = marginal*(T-t0_lo)
        assert 0<budget<cap
        assert budget<T*C*(1-frac)
        assert budget<duration*(C-P(F('.9')*p))
        print('Deadline',row[0],'requires mean potential fraction above',row[2])


if __name__=='__main__':
    trace()
    support()
    integrated()
    print("Verified the support threshold, waiting times and deficit budgets.")
