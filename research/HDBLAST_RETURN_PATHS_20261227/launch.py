"""Rational bounds for inversion of the detuned two-port with a return line.

Uses published shell, angular and harmonic bounds listed in launch.md.
Run with python3 -IB launch.py.  Times are source proper times.
"""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Enable assertions")


def upper_root(a):
    grid = 10**14
    return F(1 + isqrt(int(a * grid**2)), grid)


delay = F("2e-10")
attenuation = F(".0001")   # amplitude lost at the end of the line
omega0 = 1000
gamma_min, gamma_max = F("2.5") / F(".00032"), F("2.5") / F(".00016")
slope = F(4200)
log_slope = F(100)
floor = F(".997")
peak = F(".94")
T_ref = F(".10278215")

# Geometry, temperature and taper estimates. External inputs are rational
# weakenings of the cited prior bounds.
assert F("1.1322") * peak**2 > 1
assert 24**5 < (72 * F("39.2"))**2
assert F(".064")*(floor-F(".24")) > T_ref*F(".68")**2
assert F(".203") < T_ref*F("1.41")**2
theta_rate = (F("2.56")+F(".24")*16/(floor-F(".24")))/2
M = F("1.25")*F("2.56") + (1+F("22.56")/F(".68")) * theta_rate/2
assert M < log_slope
assert 16 + peak*log_slope + F("39.2")*F("102.8") < slope
# At fixed q, |d y/ds| <= slope * K * alpha_n.
drift = 1/(1-log_slope/gamma_min)
assert drift/(1-log_slope*delay) < F("1.02")
cap = F("2.02")*(F(".4745")-F(1,96))
limit = F(".995")  # fraction of the floor-spectrum power
for low, high in [(680000, 4000000), (4000000, 22560000)]:
    m = gamma_max/(low-omega0)
    error = slope*drift/(low-omega0)
    phase = high*delay
    real = 1+F("2.5")*m*m+F("30.25")*(attenuation+phase**2/2)
    imag = max(F("2.5")*m, F("30.25")*phase)
    gain = upper_root(real**2 + imag**2)
    offset = (F("2.5")*error + F("27.5")*(phase+attenuation)*(peak*m+error)
              + F("5.5")*F("10.5")*slope*delay*F("1.02"))
    # z=sqrt(w) in [0,1]. Subtract the input upper bound squared
    # from a tangent lower bound on limit * cap * temperature^5.
    def gap(z):
        return limit*cap*(1-F("2.5")*(1-floor+F(".24")*(1-z*z))) - (gain*peak*z+offset)**2
    assert limit*cap*F(".6") < (gain*peak)**2
    assert min(gap(0),gap(1)) > 0
    assert peak*m+error < F(".028")
    print(low, high, "gain, offset, minimum squared slack",
          *(float(x) for x in [gain, offset, min(gap(0), gap(1))]))

shift, width = F(".000716"), F(".000199")
assert (F(".004")*2)**3 < shift**2
assert F("1.25") + shift/width < 5
h = F(".028")
r = F("5.5")*peak + 5*h
inventory = F(".00003")
assert 5*(F(".00032")*h*h + delay*r*r/(1-F("2.56")*delay)) < F(".0000013")
assert F(".0000013") < inventory
assert F(".336")*F(".0071")+F(2,3)*F("2.56")*inventory < 1-floor
# Conservative lower bound on K_shell * d - reserve / J0.
# D>=q^(2/3)/2, G(v)>=v, f>4e-5, K_shell>.145 and J0>.13.
assert F(".00004")**2 > F(".00116")**3
assert F(".145")*F(".3")*F(".00116")-F(".000005")/F(".13") > inventory/3
print("Full swept cone B/J0 < 0.0000013, pressure reserve and temperature floor pass")

# Independent necessary conditions on the same output histories through
# the unsteered hot interval. Include a possible initial inventory.
width_factor = upper_root(F("1.25"))
p = (1-F(".8")*width_factor*h)**2
ret = (F("5.5")-5*width_factor*h)**2
assert p > F(".95") and ret > F("28.5")
# Apply loss to every arrival from s0+delay to s1. Duration > .419.
loss_power = F(".01")
assert loss_power*ret*(1-delay*F(".205")/(F(".419")*F(".13"))) > (
    F(".264")+F(".0000013")*F(".205")/(F(".419")*F(".13")))
print("Direct component > .95 J, return > 28.5 J, 1% power loss excluded")
