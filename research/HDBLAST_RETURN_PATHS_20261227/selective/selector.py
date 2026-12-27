"""A pressure test for a passive frequency sorter. Python 3 standard library."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Enable assertions")

q_offset, f_min = F("1e-8"), F(".00005")
edge = F(".05")
margin = edge/(F("1.25")+q_offset/f_min)
temp_min, lower, upper = 1350000, 136000, 22560000
ceiling = F(".0002435")
tolerance = F(".1")/(2*F(".00016"))
spacing = F(80000, 256)
assert tolerance == spacing
assert margin > F(".039")
for step, claim, overlap, relaxed in [
    (spacing, F(".001439"), F(".83"), F(".00024463")),
    (F(640), F(".000702"), F(".65"), F(".0002457")),
]:
    assert step == spacing or step > 2*tolerance
    assert upper-lower > 2*step
    assert 0 < step < lower
    # q(omega +/- step) = q(omega) * (omega/(omega +/- step))**3.
    assert (lower/(lower-step))**3-1 < F(".015")
    assert 1-(lower/(lower+step))**3 < F(".015")
    # Thermal mass per angular frequency falls by at most exp(-step/Theta)
    # in the sense g(omega+step) >= exp(-step/Theta)*g(omega).
    assert step < temp_min
    ratio = 1/(1-step/temp_min)
    bound = (1-2*edge)/(step*(1+ratio))
    assert bound > claim > ceiling
    assert (1-overlap)*claim == relaxed > ceiling
    print("step", float(step), "selector inventory/J >", float(claim),
          "at overlap <=", float(overlap), "inventory/J >", float(relaxed),
          "pressure ceiling/J <", float(ceiling))

# A sharp parity boundary strictly inside the aperture, for the final corollary.
n, center = 229000, 4000000
assert (center-1000)//80000 == 49 and (center+1000)//80000 == 50
for freq in [center-1000, center+1000]:
    q2 = F(n*n-1)**3 / (F("1.8")*freq)**6
    assert q_offset**2 < F(".000032")**2 < q2 < F(".000033")**2 < f_min**2
print("Interior parity change at n=229000 verified")
