"""Conditional entropy bounds per unit source area. Run python3 -IB thermal.py."""
from fractions import Fraction as Q
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Enable assertions")


def root(x):
    den = 10**16
    i = isqrt(x.numerator * den**2 // x.denominator)
    return Q(i, den), Q(i+1, den)


def exp_bounds(x):
    assert 0 <= x < 2
    v = sum(x**k / factorial(k) for k in range(26))
    return v, v + x**26 / factorial(26) / (1-x/27)


e, ref, reserve = Q("1.8"), Q(".10278215"), Q(".000005")
a, A = root(1+e**2)
b, B = root(1+e**2-8/e**2)
g, G = 3*a/e-e/a, 3*A/e-e/A
s, S = (a-B)/(2*e), (A-b)/(2*e)
vlo, vhi = e*s*(g-8*S)/(6*B), e*S*(G-8*s)/(6*b)
ulo, uhi = s-vhi, S-vlo
assert g > 8*S and ulo > 0


def surface(u):
    age = Q(u)-Q(".05")
    assert age >= Q(".05")
    low = g/(8+(G/s-8)*exp_bounds(G*age)[1])
    high = G/(8+(g/S-8)*exp_bounds(g*age)[0])
    return low, high


def entropy_drop(start_min, end_max):
    assert start_min > end_max > 0
    return 2*(root(ref*start_min)[0]-root(ref*end_max)[1])


assert surface(".2646070225")[0] > uhi+reserve
assert surface(".2646070226")[1] < ulo+reserve
print("Initial Sigma, V, U", float(s), float(vlo), float(ulo))
print("Coherent budget crossing in (.2646070225, .2646070226)")
end_min, end_max = surface(".52")
drop = entropy_drop(ulo, end_max-reserve)
energy = S-end_min
assert drop > Q(".044284") and energy < Q(".093225")
print("Through .52, weighted export above, energy below", float(drop), float(energy))

# Reuse the published analytic bounds on W, L, J0 and K for index 3.
t0, dt = Q(".096"), Q(".004")
sine = 5*Q("3.142")*dt
loss = Q(".189")*dt*(1-sine**2/3)
z = Q("3.55")*t0**2
vmax = Q(".226")*(Q(".20")*sine**2+(8/e**2-Q("1.10")**2)*z**2/2)
lo, hi = surface(".1")
short = entropy_drop(lo+loss-vmax, hi-Q(".000009"))
assert vmax < Q(".000331") and short > Q(".000316")
print("Last .004, V upper, weighted export above", float(vmax), float(short))

# Continuous one-way bosonic channels, fixed spectral normalization.
# I_j = j! zeta(j+1) using integral comparison for the series tail.
def moment(j):
    low = factorial(j)*sum(Q(1, i**(j+1)) for i in range(1, 65))
    return low, low+Q(factorial(j), j*64**j)


i1, i2, i3 = (moment(j)[1] for j in (1, 2, 3))
i4 = moment(4)[0]
per_copy = 3*800*i1/(i4*(e*10**6)**3)
for length, transfer, emitted, theta, fraction, copies in (
        (Q(".52"), drop, energy, Q(".096"), Q(".0365"), 371*10**12),
        (dt, short, dt*Q(".20"), Q(".094"), Q(".0297"), 287*10**12)):
    d = e*10**6*theta
    correction = (2*i3/d + 6*i2/d**2 + 8*i1/d**3)/i4
    assert correction < Q(".000005")
    ceiling = 800*theta**5*(Q(1, 4)+correction)
    incoherent = theta*transfer-length*ceiling
    channels = transfer**2/(4*per_copy*length*emitted)
    assert incoherent > emitted*fraction and channels > copies
    print("Duration", float(length), "noise fraction above", float(incoherent/emitted),
          "necessary copies above", int(channels))
