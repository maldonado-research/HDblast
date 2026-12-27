"""Rational arithmetic for a frozen thermal bank of one-pole paths.

A carrier can feed one pole at one of up to N distinct centers per class
and direction. The direct and center-frequency scattering responses of
each path are contractions. No path recirculates through another pole.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled")

x0 = F('3.92')
assert sum(x0**i/factorial(i) for i in range(10)) > 50
h = F('.0005')
assert x0**3*(4-x0) + 2*h*h < F('4.82') < 5
assert (F('.4745') - F('.25')/24)*F('24.88') > F('11.5')
g = 5/F('11.5')
# One unpartitioned class and the frozen coherent control.
D = F('.032')
assert D == F(4,125)
for T, A, real, sent, phase in (
        (F('.00016'), F('.0065'), F('.081'), F('.037'), F('.05855')),
        (F('.00032'), F('.00336'), F('.058'), F('.0346'), F('.05032'))):
    outer = g*(h+F(22,7)/(2*T*680000))
    assert outer < A < real**2
    assert D+F('.768')*A < sent
    assert 2*F('.64')*A < 1
    gap = phase-D-F('.59904')*A
    assert gap > 0 and gap**2 > F('.2816')**2*A*(1-F('.64')*A)
    print("Lifetime", float(T), "one-center upper estimate", float(outer))

# Arbitrary disjoint assignment to one-pole paths.
n = 200
a = n*g*h
limits = []
for T, lam, b, cap in (
        (F('.00016'), F('3.35'), F('.9543'), F('.795')),
        (F('.00032'), F('2.55'), F('.5126'), F('.597'))):
    # The normalized frequency offsets have CDF at most min(1, a+b*v).
    assert lam > 1 and (b*T*680000)**2 * (1-1/lam) > (n*g)**2
    # Average of 1/(1+v^2) is at most a+b*atan((1-a)/b).
    # Use atan(z)=pi/4+atan((z-1)/(z+1)) and pi < 22/7.
    t = (1-a-b)/(1-a+b)
    assert 0 < t < 1
    upper = a+b*(F(22,28)+t-t**3/3+t**5/5)
    print("Lifetime", float(T), "spectral upper estimate", float(upper))
    assert upper < cap
    limits.append((lam, cap))
required = sum(1/(2*cap) for _,cap in limits)
required -= F('.04008')*max(lam/cap for lam,cap in limits)
assert required > F('1.295') > F('1.264')
print("Full input / target must exceed", float(required))

# Hot launch slice. Include the full slider range using outward bounds.
assert (F('.4745')-F('.25')/24)*F('24.88') > F('11.54')
assert (F('1.8')*1350000*F('.000192'))**3*F('1e-8') > 1
sharp = F('4.82')/F('11.54')
def required_input(n):
    a = n*sharp*F('.000192')
    assert 0 < a < 1
    limits = []
    for T, lam, slope in ((F('.00016'), F('3.33'), F('1.026396')),
                          (F('.00032'), F('2.53'), F('.552021'))):
        b = slope*n/444
        assert (b*T*1350000)**2*(1-1/lam) > (n*sharp)**2
        t = (1-a-b)/(1-a+b)
        assert abs(t) < F('.61')
        angle = sum((-1)**i*t**(2*i+1)/(2*i+1) for i in range(32))
        angle += abs(t)**65/65 + F('3.141592653589794')/4
        limits.append((lam,a+b*angle))
    return sum(1/(2*v) for _,v in limits)-F('.04008')*max(l/v for l,v in limits)
if __name__ == '__main__':
    for n in range(200,601):
        lower = required_input(n)
        assert (lower > F('1.264')) == (n <= 444)
    print("Hot launch, 444 centers require more than",float(required_input(444)))
    assert required_input(444) > F('1.2646')
