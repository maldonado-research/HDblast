"""Rational margins in contactlimit.md. Also run contact.py and logshell.py."""

from fractions import Fraction as F


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def main():
    R = 10**6
    k = F(".005")
    lo, mu = F(".28"), F(".287")
    v, w, j = F("3e-14"), F("4e-12"), F("7.5e-15")
    eps = F("2.001e-25")
    pi0, pi1 = F("3.141"), F("3.142")
    check(F(".303")**2 < 2*k*pi0**2, "angular factor")
    check(j/lo**2 < F(".01"), "small graph")
    b = F(".01")
    check(2+2*b*(1+b)+2*(1+b)**2 < 8, "graph remainder variation")
    check(F("2.7")**14 > R and k*14/2 <= F(".035"), "log R")
    check(F("2.7")**3 > 3/lo and mu < 1, "energy bracket")
    check(F(5,4)*mu**2*w + 3*mu*v**2/2 < w, "radial residual")
    check(F(5,4)*mu**2+4*j < 1, "radial Lipschitz")
    current = F("1.5e-13")
    current_lip = F(".036")
    current_tail = F("2e-20")
    check(k*(w/(2*R)+12*j**2) < current_tail, "current tail times K")
    check(12*k*j**2*pi1/(4*lo)+F(".035")*w+current_tail/R < current, "current")
    check(F(".035")+k/(2*R**2) < current_lip, "current variation")
    energy = F("1e-29")
    energy_tail = F("2e-28")
    check(k*(v**2+j**4*pi1/lo**4+j*w/R) < energy, "energy")
    check(k*(5*mu**2*v**2/(16*R)+j**4/R**3+w*j) < energy_tail, "energy tail times K")

    check(F('2.72')**11 < (2/mu)**6, "log lower bound")
    check(F('.28611')*F('.000045')/452540942 > F('2.8e-14'), "initial slope")
    check(F('.303')**2/(2*pi1**2) > F('.004'), "angular factor lower")
    check(k*(j**4*pi1/lo**4+j*w/R) < F('2e-34'), "initial corrections")
    check(F('1.999e-25')*(F('.004')*F('2.8e-14')**2/8 - F('2e-34')) > F('7e-56'),
          "initial modified density")
    e, trace = F("1e-53"), F("1e-37")
    check(eps*(energy+F("5.01e-36")) < e and eps*current < trace, "density")
    check(current+F("5.65e-9")*F("3.17e-18") < F("2e-13"), "wave image")
    check(1/F("4.699")**2+2*F(".000046")**2+2*e**2+
          2*F("1e-17")+(1+e)*trace < 1, "H image")
    check(4*e+6+trace < 7 and 7*eps*k*j/R+2*eps*current_lip < F("1e-24"),
          "H variation")
    lip = F(".037")
    check(current_lip+F("1e-24") < lip, "contraction")
    change = F("2.1e-20")
    check(current_tail+eps*(7*energy_tail+2*current_tail) < change, "map tail times K")
    check(change/(1-lip) < F("3e-20"), "fixed point tail times K")
    print("Contact limit margins checked, contraction < 0.037 and error < 3e-20/K.")


if __name__ == "__main__":
    main()
