"""Rational checks for the outgoing-source resolution bounds in resolution.md."""
from fractions import Fraction as F
from math import factorial


def check(claim):
    if not claim:
        raise ArithmeticError("Resolution inequality failed")


def verify():
    # Machin's formula with alternating arctangent bounds.
    x, y = F(1, 5), F(1, 239)
    s = x - x**3/3 + x**5/5 - x**7/7
    pi0, pi1 = F("3.1415"), F("3.1416")
    check(pi0 < 16*s - 4*y and 16*(s+x**9/9) - 4*(y-y**3/3) < pi1)
    e0 = sum(F(1, factorial(i)) for i in range(10))
    check(F(".4")**2*2*pi0 > 1 and F(".484")**2*pi0*e0 > 2)

    E, Emax, edge = F("2.24"), F("2.26"), F(".96")
    d, hmax = F(1, 8), F(".0025")
    v = F(".06") + hmax*hmax
    m, r = E-1-d, edge-d
    C = {1: F(1), 3: F("1.28"), 4: F("1.73"), 5: F("2.65")}
    for j, bound in C.items():
        # Upper and lower bounds for m^(-j/2), upper bound for (m-r)^(-j/2).
        lo, hi, edge_hi = {
            1: (".94702", ".94703", "1.88983"),
            3: (".84935", ".84936", "6.74937"),
            4: (".80435", ".80436", "12.75511"),
            5: (".76175", ".76176", "24.10488"),
        }[j]
        lo, hi, edge_hi = map(F, (lo, hi, edge_hi))
        check(lo*lo*m**j < 1 < hi*hi*m**j and edge_hi**2*(m-r)**j > 1)
        check(hi + v/r**2*(edge_hi-lo*(1+j*r/(2*m))) < bound)
    Lmin, xmin, xmax, dt = map(F, (".938", ".623", ".669", ".254"))
    check(Lmin**2*(Emax-1-d) < 1 and xmin**2*Emax < Lmin**2)
    check(E*xmax**2 > 1 and 3*C[5]/8 < 1)
    check(xmax/(1+xmin)**2 < dt and 2*dt/(1+xmin) < F(".314"))
    check(2*(1-xmin)*xmax/(1+xmin)**3 < F(".12"))
    check(2*xmin/(1+xmin)**2 > F(".47"))

    cond = tuple(map(F, ("1.06", ".277", ".083")))
    full = tuple(map(F, (".845", ".139", ".0415")))
    check(3*C[5]/(8*Lmin) < cond[0])
    check(3*C[4]*F(".4")/(8*Lmin) < cond[1])
    check(C[3]*F(".484")/(8*Lmin) < cond[2])
    check(F(".314") + cond[0]/2 < full[0])
    check(cond[1]/2 < full[1] and cond[2]/2 <= full[2])
    h = F(".00125")
    for sigma, cap in ((".01", ".000672"), (".005", ".00264"), (".001", ".0651")):
        check(h*h*sum(c/F(sigma)**j for j,c in enumerate(full)) < F(cap))

    # Pure-state comparison, followed by the smooth packet example.
    check(2*(1+xmax)*dt**2 < F(".465")**2)
    check(F(".465")*(1+F(".465")*hmax**2/2) < F(".47"))
    u, z = F(".82"), 1+xmin
    check(E*u**4 > 1)
    x1 = xmax*(C[3]+1/E)/2
    x2 = xmax*(3*C[5]/4+C[3]/(2*E)+3/(4*E**2))
    w0 = u/z
    w1 = w0/(4*E) + u*x1/z**2
    w2 = 5*w0/(16*E**2) + u*x1/(2*E*z**2) + u*(2*x1*x1/z**3+x2/z**2)
    a, b, c = map(F, (".51", ".24", ".72"))
    check(w0 < a and w1 < b and w2 < c)
    width, root3 = F(".02"), F("1.732")
    check(root3*root3 < 3)
    first = 2*pi1/(root3*width)
    second = 4*pi1**2/(root3*width**2)
    check(h*h*(F(".47") + a*(a*second+2*b*first+c)+(a*first+b)**2) < F(".037"))
    print("All scalar inequalities passed.")


if __name__ == "__main__":
    verify()
