"""Entropy test for two thermal reservoirs. Python 3.12, standard library."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F


def certificate():
    """Cancel the unknown exchange coefficient exactly at fixed bath energy."""
    d, z = F(1, 1000), F(1, 100)
    a, b = (1+d)**4, (1-2*z)**4
    x = 20
    gain = z*x/(1+1/(1+(1-z)*x))
    w = d*b/(2*z*a+d*b)
    assert gain == F(104, 545)
    assert 0 < w < 1
    assert -(1-w)*d/a+w*2*z/b == 0
    # Weighted upper bound on the entropy rate divided by beta_B J_0
    # is slope*r + offset. The slope is positive and 0 <= r <= 1.
    slope = (1-w)*d-2*w*z
    offset = -w*z*gain
    assert slope == 2*w*z*(a/b-1) > 0
    margin = -(slope+offset)
    assert margin > F(6, 10**6)
    print('Exact minimum guaranteed deficit in units of beta_B J_0',
          margin, f'({float(margin):.10g})')
    return margin


def trial(x, capacity, r, lam, ratios):
    """Direct one-mode derivative from the entropy and energy equations.

    Set beta_B = B = 1 and e*gamma/(g*q) = 1. The equilibrium energy of
    the other reservoir is capacity. lam is the actual exchange rate.
    """
    beta_h, beta_u = ratios
    pop = 1/(1+(x*beta_h).exp())
    target = 1/(1+x.exp())
    pop_dot = (target-pop)/x
    power = -x*pop_dot
    overlap = r*min(pop, target)
    exchange = lam*capacity/beta_u**4
    du = max(power, 0)+overlap-exchange
    db = exchange-max(-power, 0)-overlap
    assert abs(db+du-power) < D('1e-50')*target
    ds = ((1-pop)/pop).ln()*pop_dot + db + beta_u*du
    return ds/target


def spot_checks(margin):
    """Spot checks include the tuned rate, both extremes and fractional r."""
    examples = 0
    for x in map(D, ['20', '35', '100']):
        target = 1/(1+x.exp())
        for capacity in map(D, ['0.1', '1', '10']):
            for r in map(D, ['0', '0.25', '1']):
                for normalized in [D(0), r, D('1.005'), D(10)]:
                    lam = normalized*target/capacity
                    p = trial(x, capacity, r, lam, (D(1), D('1.001')))
                    q = trial(x, capacity, r, lam, (D('0.99'), D('0.98')))
                    assert min(p, q) < -D(margin.numerator)/margin.denominator
                    if x == 20 and capacity == 1 and r == normalized == 1:
                        print('Tuned rate at x=20, normalized entropy rates',
                              f'{p:.10g}', f'{q:.10g}')
                    examples += 1
    assert examples == 108
    print('One-mode paired spot checks', examples)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with localcontext() as ctx:
        ctx.prec = 80
        spot_checks(certificate())
