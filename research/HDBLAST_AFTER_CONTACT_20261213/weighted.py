"""Rational margins for weighted.md, supplementing electric.py."""
from fractions import Fraction as F


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def main():
    a0, a1 = F(".00155"), F(".001551")
    c, mu = F("5.65e-9"), F(".287")
    T, Rt, R, U = 906000, 952, 10**6, 25*10**9
    e0, e1 = F("2.7"), F("2.72")
    pi = F("3.142")
    C, A = F(".978"), F(".96")
    check(T < Rt**2 and 3/F(".28611") < e0**3, "static coefficient")
    check((2*R+1)**2 > 4*(R**2+mu**2), "upper radius")
    b = max(1-2/(1+3*a1)+1/C,1/C-1)
    p = max(1-2/(1+3*a1)+1/A,1/A-1)
    check(b < F(".0318") and p < F(".051"), "step bounds")
    eta = c*c*T**2/2
    top = (1+p)/(1-eta/A)
    check(top < F("1.052"), "history bound")
    check(b+(1+1/A)*eta*top < F(".032"), "step and current")
    check(p+(1+1/A)*eta*top < F(".052"), "variation and current")

    check(1+(2*U+1)**2*T**2 < e0**80, "finite range log")
    M = F("1.125")
    check((A-40*a1-c*c*T**2)*M > 1, "finite coercivity")
    check(1+F("2.1")**2 < e0**2 and c*c < a0, "large radius log")
    check(F(".75")*mu**2 < F(".062") and F(".062")/C**2 < F(".07"), "contact")
    check(F(".062")*Rt/(R*1000)+F(".887") < F(".9")
          and pi/4 < F(".887")**2, "integrated tail")
    check(a1*a1*pi*(2*R+1)/2 < F("2.8")**2, "initial source")
    check(F("2.8")+c*c*T*Rt < F("2.81") and F("2.81")/C < F("2.88"),
          "full source")
    for inverse, weight, target in ((M,e1,F(".015")),(1/a0,1,1700)):
        margin = F(".07")*a1*(1+Rt*inverse*F("2.81"))/(R*1000)
        margin += F(".9")*a1*inverse**2*F("2.88")
        total = weight*(1+eta)*margin
        check(total < target, "weighted comparison")
        print("Acceleration and subtracted current error factor below", float(total))
    print("Checked finite, weighted and step comparisons.")


if __name__ == "__main__":
    main()
