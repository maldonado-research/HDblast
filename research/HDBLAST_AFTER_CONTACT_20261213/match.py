"""Exact margin checks for match.md. Also run the mode and initial-state checks."""
from fractions import Fraction as F


def check(truth, label):
    if not truth:
        raise ArithmeticError(label)


def main():
    R, Kmax = 10**6, 25*10**9
    lo, mu, lam, H = F(".28"), F(".287"), 452540941, F(".000046")
    k, eps, j = F(".005"), F("2.001e-25"), F("7.5e-15")
    c, P, d = F("5.65e-9"), F("3.61"), F("3e-26")
    a, b = F(".0016"), F(".0019")  # susceptibility bracket
    phi = 1+F("2e-16")
    check(P**2 > 13 and 12 < c*F("4.699")*lam, "waves")
    check((4*lo**2-c*c)*phi > 4*lo**2, "profile multiplier")
    scale = F("1.5e-18")
    v = F("2.92e-14")
    check(F(".28612")*H < v*lam, "initial slope")
    check(mu*(1+2*H*H)/lam**2+3*v*v/lo+P*phi*d < scale, "second term")
    check(v/4+scale/(8*lo) < j, "graph norm")
    check(F("2.718")**26 > 2*Kmax/lo+1 and 4*k*j*j*26 < F("3e-29"), "raw energy")
    i4 = F("3.142")/(4*lo)
    i5 = 1/(3*lo**2)
    rem, eng = F("7e-16"), F("2e-16")
    check(4*k*j*i5*phi < rem and k*j*i4*phi < eng, "Lipschitz")
    check(F("1e-29")+eng*d < F("2e-29"), "subtracted energy")
    check(F("1.5e-13")+rem*d < F("2e-13"), "subtracted mass")
    e, tr, gap = F("1e-53"), F("1e-37"), F("1e-17")
    check(eps*(F("2e-29")+F("5.01e-36")) < e and eps*F("2e-13") < tr, "gravity")
    check(1/F("4.699")**2+2*H**2+2*e**2+2*gap+(1+e)*tr < 1, "H image")
    check(c*F("3.17e-18")+(b+rem)*d < F("1.8e-26"), "wave image")
    check(rem/(1+a-rem) < F("1e-15"), "relative acceleration")
    m = mu/lam**2
    check(m < F("2e-18") and 4*e+6+tr < 7, "M and gap factors")
    lip = b+(F(".036")*m)+rem
    check(lip < F(".002") and eps*(7*eng+2*lip) < F("1e-27"), "map components")
    check(lip+F("1e-27") < F(".002"), "contraction")

    # All differences in the following uniform estimates are multiplied by K^2.
    check((1+b)**2*F(".001") < F(".0011"), "susceptibility difference")
    check(F(".001")*c**2*phi**2/(4*lo**2) < F("1e-18"), "multiplier difference")
    dw = F("2e-43")
    check(P*d*F("1e-18") < dw, "coefficient change")
    shift = F("2e-58")
    check(max(rem, eng)*dw < shift, "change on retained ball")
    eltail, mtail, etail = F("4e-29"), F("4e-21"), F("2e-31")
    check(F(".0011")*d+2*k*j*phi*d+shift < eltail, "electric tail")
    check(F(5,4)*mu**2*scale+3*mu*v*v/2 < scale, "mass integrand")
    check(k*(scale+4*mu*j*j+4*j*scale)/2+shift < mtail, "mass tail")
    check(k*(5*mu**2*v*v/16+scale**2/32+j**4/R**2)+shift < etail, "energy tail")
    check((eltail+eps*(7*etail+2*mtail))/(1-F(".002")) < F("5e-29"), "fixed point")
    print("Matched contact, contraction < .002, cutoff error < 5e-29/K^2.")


if __name__ == "__main__":
    main()
