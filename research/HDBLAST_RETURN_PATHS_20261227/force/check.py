"""Outward bounds for coherent delayed reuse in the unsteered cone."""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled")

GRID = 10**15
PI_HI = F(355, 113)
DELAY = F(".00003927")
assert PI_HI/80000 < DELAY


def down(x):
    return F(x * GRID // 1, GRID)


def up(x):
    return -down(-x)


def sqrtlo(x):
    return F(isqrt(x * GRID**2 // 1), GRID)


def sqrthi(x):
    return sqrtlo(x) + F(1, GRID)


def icbrt(n):
    if n == 0:
        return 0
    z = 1 << ((n.bit_length() + 2)//3)
    while True:
        nxt = (2*z + n//(z*z))//3
        if nxt >= z:
            assert z**3 <= n < (z+1)**3
            return z
        z = nxt


def cbrtlo(x):
    return F(icbrt(x * GRID**3 // 1), GRID)


# Integrate G^(2/3) with a lower sum. At v=i/n the grid values
# for cbrt(v) are lower bounds, so add one unit for cbrt(1-v).
n = 20000
roots = [icbrt(i * GRID**3 // n) for i in range(n+1)]
lower = 0
for i in range(n):
    value = i * GRID // n + (GRID + roots[i] - roots[n-i] - 1)//8
    lower += icbrt(max(0, value)**2 * GRID)
moment = F(lower, n*GRID)
assert moment > F(".7023")
print("Integral G^(2/3) exceeds", float(moment))

# Angular and temporal derivative constants at fixed q.
# x^3=min(v,1-v), d=x^2+[1+(x/y)^2]/24, y^3=1-x^3.
m = F(".4")
dmin = m*m+F(1, 24)
pG = F("4.8")
assert m*m/dmin < F(".794")
assert 1/(1+cbrtlo(4)/12) < F(".884")
assert 384/sqrtlo(120)*F(5, 6)**3 < F("20.3")
assert 24**2*sqrthi(24)/36 < F("78.4")
assert m/(36*dmin**3) < F("1.36")
assert 1/(36*dmin**2*sqrtlo(dmin)) < F("3.34")
assert 5*PI_HI < F("15.72")
assert F("15.72")+pG*F("20.3") < 114
assert F("15.72")+pG*F("1.36") < 23
assert F("15.72")+pG*F("78.4")/2 < 204
assert F("15.72")+pG*F("3.34")/2 < 24
assert F("15.72")+pG*F(".884")/2 < 18
assert 1536*5*PI_HI/(32*sqrtlo(24)) < 154
assert 2*(F("15.72")**2+(pG/2)**2*154) < 2304

# Powers and integrated line inventory. All durations are source proper ages.
t_lo = F(".00016")
t_hi = 2*t_lo
rows = [(t_lo, F("1.025"), F(".016")), (t_hi, F(".92"), F(".032"))]
prompt = 0
base = 0
extra = 0
assert 1/(1-F("6.4")*DELAY) < F("1.00026")
assert 1/(1-F("2.56")*DELAY) < F("1.00011")
for T, a, z in rows:
    b = F(".8")*(1-z)
    loss_lo = 1-a*sqrthi(b)
    loss_hi = 1-a*sqrtlo(b)
    assert 0 < loss_lo <= loss_hi
    k2 = loss_lo**2/(5*z*a*a)
    assert k2 > F(".3")**2
    assert F(".8")*a*a < 1-z  # k(z) decreases in z
    r_lo = loss_lo**2/z + F(".8")*a*a - 1
    r_hi = loss_hi**2/z + F(".8")*a*a - 1
    A = F("2.5")*loss_hi**2/z
    M = 5*a*a*k2/(k2-F(".09"))
    assert 0 < r_lo and r_hi < F(".811")
    assert r_hi*F("1.00026")*DELAY*114 < F(".0037")
    assert T*(a*a+A/2) < F(".000725")
    assert T*a*a < F(".000272")
    assert M*T*T*204**2 < F(".072")
    assert M*T*T*24**2 < F(".001")
    prompt += z*(1+r_hi)/2
    base += (T*a*a+DELAY*F("1.00011")*r_hi)/2
    extra += DELAY*F("1.00011")*(A*T*18+M*T*T*2304)/2
    print("T, k lower, r upper, A upper, M upper", *map(float, (T, sqrtlo(k2), r_hi, A, M)))
print("Prompt/J, base/J, extra/J0 below", *map(float, (prompt, base, extra)))
assert prompt < F(".03979")
assert base < F(".00024232")
assert extra < F(".00000051")

# Check all shell states with cells of width .0001 in effective age xi.
# Use a recursive outward exponential bracket to avoid floating point.
e = F("1.8")
Al, Ah = sqrtlo(1+e*e), sqrthi(1+e*e)
gl = down(3*Al/e-e/Al)
gh = up(3*Ah/e-e/Ah)
si_l = down((Al-sqrthi(1+e*e-8/e**2))/(2*e))
si_h = up((Ah-sqrtlo(1+e*e-8/e**2))/(2*e))
cl = down(gl/si_h-8)
ch = up(gh/si_l-8)
assert 0 < cl < ch and gh < F("2.56")
step = F(".0001")
assert gh*step < 1
ratio_l = down(sum((gl*step)**i/factorial(i) for i in range(8)))
ratio_h = up(sum((gh*step)**i/factorial(i) for i in range(8))
             +2*(gh*step)**8/factorial(8))
el = eh = F(1)
ref = F(".10278215")
reserve = F(".000005")
gap = F(1)
for i in range(4700):
    # Bound each state throughout the closed cell [xi, xi+step].
    xi = i*step
    eh = up(eh*ratio_h)
    sl = down(gl/(8+ch*eh))
    sh = up(gh/(8+cl*el))
    el = down(el*ratio_l)
    kl = down(e/(6*(Ah-2*e*sl)))
    kh = up(e/(6*(Al-2*e*sh)))
    jl = down(sl*(gl-8*sh))
    jh = up(sh*(gh-8*sl))
    assert sl > ref and jl > F(".13")
    assert gh-8*sl < F("2.56") and 3*gh/2-4*sl < F("3.84")
    assert 3*gl/2-4*sh > 0
    assert kh*(gh-8*sl) < F(".336")
    if xi < F(".05"):
        assert kh*(gh-8*sl) < F(".24")
    fl = down(F("1.01")*jl/(800*(sh/ref)**2*sqrthi(sh/ref)))
    fh = up(F("1.01")*jh/(800*(sl/ref)**2*sqrtlo(sl/ref)))
    dl = down(cbrtlo(fl**2)*F(".7023")/2)
    assert (F("1e-8")+F("1.25")*fh)**2 < (1-(1-F(".0071"))**2)**3
    # Upper bound w using sin(5*pi*y)>=10*y, y=.10-s >= .05-xi.
    w_hi = 1-100*max(0, F(".05")-xi-step)**2
    floor = 3*(kl*(1-w_hi+w_hi*dl)-reserve/jl)
    gap = min(gap, floor - F(".00024232")*w_hi - F(".00000051"))
print("Minimum lower margin for [3(V_*-reserve)-B-L]/J0", float(gap))
assert gap > F(".0000003")

# With the enclosed inventory, bound thermal density and compare fresh power.
assert F(".336")*F(".0071")+F(2, 3)*F(".00024283")*F("2.56") < F(".00281")
assert 1-F(".24")-F(".00281") > F(".75")
for qcoef, qder, quad in [(F(".794"), 114, F(".072")), (F(".884"), 23, F(".001"))]:
    pad = F(".0037")+max(F(".000725")*qder, F(".000272")*qder+quad)
    for w in [0, 1]:
        need = qcoef*w+pad
        have = F("2.02")*F(".452")*(1-F("2.5")*(F(".24")*(1-w)+F(".00281")))
        assert need < have
print("Fresh demand below .452 of the continuum heat-power scale per branch")
