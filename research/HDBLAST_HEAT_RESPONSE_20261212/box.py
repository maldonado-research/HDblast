"""An exact sufficient condition around a numerical state; no evolution error bound."""
from fractions import Fraction as Q


def box(snapshot):
    """Check a box with independent coordinates (a, H, W, r, mu)."""
    a, h, e, r, mu = (Q(snapshot[k]) for k in ('a', 'H', 'density', 'r', 'mu'))
    delta = Q(1, 10**7)
    w = e-r-delta
    low = max(Q(0), r-delta)
    if min(a-delta, mu-delta, w, -h-delta) <= 0 or (a-delta)**2 <= 2*(mu+delta):
        raise ValueError('Outside contracting comparison domain')
    b = low*(a-delta)**4
    # The lower polynomial has second derivative >=2A on the whole line.
    # The approximate minimizer only selects a point for an exact inequality.
    A = mu-delta+2*(1+w)*b
    k = 1/(a+delta)**2
    d = max(k,Q(snapshot['minimizer']))
    def value(z):
        return w*(2+w)-z+A*z*z+b*b*z**4
    def derivative(z):
        return 2*A*z+4*b*b*z**3-1
    floor = value(k) if derivative(k)>=0 else value(d)-derivative(d)**2/(4*A)
    if floor <= Q(4, 10**7):
        raise ValueError('Unresolved radiation test')
    return float(floor)
