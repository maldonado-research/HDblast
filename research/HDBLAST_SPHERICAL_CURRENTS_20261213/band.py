"""Check the transport and scalar-work estimates for the enlarged band in band.md.

Run excursion.py as well for the shared shell enclosures.
"""
from fractions import Fraction as F


def require(ok,reason):
    if not ok:
        raise ArithmeticError(reason)


def main():
    degree=16
    count=sum(k*k for k in range(1,degree+2))
    derivatives=sum((k*k-1)*k*k for k in range(1,degree+2))
    require(count < 43**2 and derivatives < 3*330**2,'point evaluation')
    horizon=906000
    trial=F(".125")*horizon
    x0=F("3.17e-18")
    c=F("5.65e-9")*degree/12
    angular=horizon/(F("4.699")*452540941)
    # Allow both helicities as well as the gradient sector.
    electric=2*(330+43)*angular
    magnetic=43*horizon*(x0/trial+c)
    require(electric+magnetic < F(".612"),'transport error')
    budget=F("5.01e-36")+F("1.98")*(2*x0*trial+c*trial**2)
    length=F(".388")*trial
    exponent=F(".258")*horizon/length
    require(0<exponent<4096,'rate exponent')
    exp_lower=(1-exponent/4096)**4096
    cost=F(".00147")*length**3*exp_lower/(F("2.72")*horizon)-F("1e-23")*trial*horizon
    require(cost > 246 and budget < 192,'impulse hit')
    cap=F("2.001e-25")*budget/F(".9999")**4
    require(cap < F("3.9e-23") < F("2e-13"),'density')
    require(cap < F("5.6e-21")*F(".118")**2/2,'kinetic ratio')
    print("Scalar dimension",count,"and total gradient norm squared",derivatives)
    print("Electric and magnetic error fractions (upper, rounded)",float(electric),float(magnetic))
    print("Particle cost lower, total budget upper, density upper (rounded)",
          float(cost),float(budget),float(cap))


if __name__=="__main__":
    main()
