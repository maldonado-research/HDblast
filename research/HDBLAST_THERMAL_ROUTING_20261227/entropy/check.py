"""Exact checks for the stationary entropy and two-epoch work bounds."""
from fractions import Fraction as F
from math import factorial, isqrt

P = 10**15


def icbrt(n):
    """Floor cube root with integer Newton iteration."""
    v = 1 << ((n.bit_length() + 2) // 3)
    while v**3 > n:
        v = (2*v + n//v**2)//3
    assert v**3 <= n < (v+1)**3
    return v


def sqrt_bounds(x):
    lo = isqrt(int(x*P**2))
    return F(lo, P), F(lo+1, P)


def exp_sum(x, degree):
    return sum(x**k / factorial(k) for k in range(degree+1))


def shell(s):
    """Enclose Sigma, J, f and K for the post-ramp solution."""
    e = F('1.8')
    al, ah = sqrt_bounds(1+e**2)
    bl, bh = sqrt_bounds(1+e**2-8/e**2)
    gl, gh = 3*al/e-e/al, 3*ah/e-e/ah
    il, ih = (al-bh)/(2*e), (ah-bl)/(2*e)
    assert gl/ih > 8
    xl, xh = gl*(s-F('.05')), gh*(s-F('.05'))
    assert 0 < xl <= xh < 2
    el = exp_sum(xl, 24)
    eh = exp_sum(xh, 24)+2*xh**25/factorial(25)
    sl = gl/(8+(gh/il-8)*eh)
    sh = gh/(8+(gl/ih-8)*el)
    assert 0 < sl <= sh < min(gl/8, al/(2*e))
    jl, jh = sl*(gl-8*sh), sh*(gh-8*sl)
    sr = F('.10278215')
    cl = 800*(sl/sr)**2*sqrt_bounds(sl/sr)[0]
    ch = 800*(sh/sr)**2*sqrt_bounds(sh/sr)[1]
    fl, fh = F('1.01')*jl/ch, F('1.01')*jh/cl
    kl, kh = e/(6*(ah-2*e*sl)), e/(6*(al-2*e*sh))
    return (sl, sh), (jl, jh), (fl, fh), (kl, kh)


def deficit(f, upper, cells=20_000):
    """One-sided Riemann bound. Angles and deficits rounded in units of 1/P."""
    assert P % cells == 0
    r = [icbrt(i*P**3//cells) for i in range(cells+1)]
    total = 0
    for i in range(int(upper), cells+int(upper)):
        diff = P + r[i] - r[cells-i]
        if upper:
            g = i*P//cells + (diff+1+7)//8
            q = P//10**8 + (f.numerator*g+f.denominator-1)//f.denominator
            y = icbrt(q*q*P)+1
            total += P-isqrt(P*(P-y))
        else:
            g = max(0, i*P//cells + (diff-1)//8)
            q = P//10**8 + f.numerator*g//f.denominator
            y = icbrt(q*q*P)
            total += P-isqrt(P*(P-y))-1
    return F(total, cells*P)


def work():
    (_, _), (_, j0), (fmin, f0), (_, k0) = shell(F('.10001'))
    (_, _), (j1, jmax), (f1, _), (k1, _) = shell(F('.52'))
    assert j0 < F('.196') and jmax < F('.184') and fmin > F('.00004')
    d0 = deficit(F('.000051382'), True)
    d1 = deficit(F('.00019990'), False)
    assert f0 < F('.000051382') and f1 > F('.00019990')
    v0, v1 = k0*j0*d0, k1*j1*d1
    assert v0 < F('.00002090') and v1 > F('.00003975')
    diff = F('.00003975')-F('.00002090')
    assert 3*diff/F('.184') > F('.000307')
    assert diff-F('.184')*F('.0000013')/3 > F('.0000187')
    assert diff-F('.184')*F('.000201')/3 > F('.00000652')
    print("V* upper at .10001, lower at .52", float(v0), float(v1))


def entropy():
    # I_j = j! zeta(j+1). Use the integral test for upper bounds.
    for j, hi in [(1, 2), (2, 3), (3, 8), (4, F('25.125'))]:
        assert factorial(j)*(1+F(1, 2**(j+1))+F(1, j*2**j)) <= hi
    assert sum(F(1, i*i) for i in range(1, 251)) > F('1.64')
    h = F('.000025')
    assert (h*F('1.8')*680000)**3*F('.00004') > 1
    eps = F('.000051')
    assert (6*h*8+12*h*h*3+8*h**3*2)/24 < eps
    for w, b, length, lam, floor in [
            ('1', '.987', '2', '.144', '.0613'),
            ('1', '.9', '2', '.13', '.0496'),
            ('.5', '.9', '2', '.05', '.0220'),
            ('1', '1', '1.25025', '.37', '.1288'),
            ('.5', '1', '1.25025', '.11', '.0476')]:
        w, b, length, lam = map(F, (w, b, length, lam))
        bound = lam*b - F('1.01')*length/w*(lam*(1+eps)-(1-(1+lam)**-4)/4)
        assert bound > F(floor)
        if b == F('.987'):
            black_limit = F('1.01')*length/w*(1+eps)
            assert black_limit < F('2.021')
            assert bound-lam/32*F('2.021') > F('.0522')
        print("w, b, L, surplus fraction lower", *map(float, (w, b, length, bound)))
    # Black power and the external port at launch.
    temp, n = 1_350_000, 1_300_000
    d = F('1.8')*temp
    assert n < d*F('.54')
    assert 17/(exp_sum(F(16), 36)-1) < F('.000002')
    full = (800*F('1.35')**5/(F('.196')*F('25.125'))
            * (n**3-3)/d**3*(F('1.64')-F('.54')-F('.000002')))
    cone = 2*F('1.01')*(1+eps)
    assert full > 122 and cone < F('2.021')
    assert F('.1')/(122-F('2.021')) < F('.000834')
    assert F('.013')/(122-F('2.021')) < F('.000109')
    print("black power / J, total lower, cone upper", float(full), float(cone))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without optimization to enable all checks.")
    entropy()
    work()
