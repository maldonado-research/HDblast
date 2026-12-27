"""Rational checks for stationary feedback driven by a split thermal port."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions on")


def exp_lo(x):
    return sum(x**i / factorial(i) for i in range(31))


def thermal_tail(k, x):
    return factorial(k)*sum(x**i/factorial(i) for i in range(k+1))/(exp_lo(x)-1)


def bose_moment(k):
    low = factorial(k)*sum(F(1, n**(k+1)) for n in range(1, 41))
    return low, low + F(factorial(k), k*40**k)


h = F(".0005")
cold, hot = F(680000), F(1410000)
assert (F("1.8")*cold*h)**3*F("1e-8") > 1
assert exp_lo(F("3.92")) > 50 and F("3.92")**3*F(".08") < 5
i2, j2 = bose_moment(2)
i4, j4 = bose_moment(4)
i6, j6 = bose_moment(6)
assert F("2.403") < i2 < j2 < F("2.405")
assert F("24.88") < i4 < j4 < F("24.89")
assert j6 < 727
lower = i4-10*h-h**4/4
upper = j4+10*h+h**2*(j2+4*h)
assert F("24.875") < lower < upper < F("25.1")
assert lower/j4 > F(".99979") and upper/i4 < F("1.00021")
hi2 = F("29.4")
lom2 = F(".097")
assert (j6+1440*h+h*h*(j4+10*h))/lower < hi2
assert (j2+4*h+2*h+h*h)/lower < lom2
print("Incident power / continuum", float(lower/j4), float(upper/i4))

k, l, j = F("30.25"), F("27.5"), F("2.5")
eps, lag, center = F(".0001"), F("2e-10"), F(1000)
lam = 1-eps
a, b = F(15625), F("7812.5")
assert a*F(".00016") == b*F(".00032") == j
assert j*j+2*j == F("11.25")
assert 2*(k*j-l-l*j) == -F("41.25")
assert l*l-2*k*l == -F("907.5")
assert 2*(l+j*k) == F("206.25")
assert l*(l-j) == F("687.5")
assert k*(1+k)*lam < F("945.313")
assert (1+k*eps)**2-1 < F(".00606")
assert lag*22560000 < 3
print("Inverse gain coefficients checked")


def error(gamma, freq, positive=1, inverse=1):
    return (F(".00606") + F("945.313")*(freq*lag)**2*positive
            + F("11.25")*(gamma**2+center**2)*inverse/freq**2)


def dark(freq, inverse=1):
    return ((a-b)**2*(1+center**2/a**2)/4
            *((j*j+F("687.5")*eps**2)*inverse/freq**2+F("687.5")*lag**2))


def inventory(gamma, freq, inverse=1):
    return k*lag + j/gamma*(gamma**2+center**2)*inverse/freq**2


def band_power(gamma, low, high):
    assert center < low < high and high*lag < 3
    return 1/(1+max(error(gamma, x) for x in (low, high)))


lo, hi = F(680000), F(22560000)
gain = min(band_power(g, lo, hi) for g in (a, b))
leak = dark(lo)
assert gain > F(".9753") and leak < F(".00021")
assert gain-leak > F(".975")
assert max(inventory(g, lo) for g in (a, b)) < F("9.1e-8")
angle = F(".03")/2
assert gain*(angle-angle**3/6)**2 > leak
print("Band common power above", float(gain-leak), "difference below", float(leak))

each = max(error(a, x, hi2, lom2) for x in (cold, hot))
both = max(sum(error(g, x, hi2, lom2) for g in (a, b)) for x in (cold, hot))
cap = sum(inventory(g, cold, lom2) for g in (a, b))
dark_all = dark(cold, lom2)
assert each < F(".00841") and both < F(".01671")
assert dark_all < F(".000021") and 1-both/2-dark_all > F(".9916")
assert cap/2 < F("1.23e-8")
print("Thermal common power above", float(1-both/2-dark_all))
print("Thermal difference power below", float(dark_all))
print("Thermal storage / input below", float(cap/2))
assert (1-lam**2)*k < F(".00605")

# Exact interval of carrier arguments used in the sign tests.
left, right = F(".4"), F(12)
assert (i2-left**2/2-thermal_tail(2,right)-8*h) > F("2.31")
assert (i4-left**4/4-thermal_tail(4,right)-20*h)/upper > F(".98")
alpha = F("206.25")*lam*lag*(a-b)
assert 11000**2 < a*b < 11100**2
assert 1+center/F(11000) < F("1.091")
assert (11100+center)/2 < a-b
assert F("11.25")-F("41.25")*eps-F("907.5")*eps**2 > F("11.24")
cross = F("1.091")*alpha
adjust = F("928.125")*lag**2*(a*a+center**2)
assert cross+adjust < F(".000352")


def sign_factors(theta):
    low, high = left*theta, right*theta
    m = low-center
    denom = (1+(a/m)**2)*(1+(b/m)**2)
    eta = band_power(a, low, high)*band_power(b, low, high)
    return denom, eta


den, eta = sign_factors(cold)
top = cross+adjust-F("11.24")*(a*a-b*b)/cold**2/den*eta*F("2.31")/F("25.1")
assert top < -F(".00003")
theta = F(1350000)
den, eta = sign_factors(theta)
contrib = alpha*(1-(right*theta*lag)**2/6)*(1-a*b/(left*theta-center)**2)/den
bottom = contrib*eta*F(".98")-F(".02")*cross-F("11.25")*(a*a+center**2)*lom2/theta**2
assert bottom > F(".00015")
print("Mean efficiency difference at 680000 below", float(top),
      "at 1350000 above", float(bottom))

# Rms and random phase checks.
assert dark_all < F(".00459")**2
assert 1-both/2-(F(".00459")+F(".19")/2)**2 > F(".981")
assert (F(".00459")+F(".19")/2)**2 < F(".01")
delta = F(".001")
assert (1-both/2)/(1+k*delta)**2-(F(".00459")+k*delta)**2 > F(".933")
print("Phase tolerances checked")
