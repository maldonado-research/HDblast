"""Rational checks for the moving-particle envelope. Run excursion.py first."""
from fractions import Fraction as F
from math import factorial

T=906000
sigma=1/(F("4.699")*452540941)
X=F("3.17e-18")


def require(condition,why):
    if not condition:raise ArithmeticError(why)


def mean_upper(z):
    # (exp(z)-1)/z = sum z^i/(i+1)!. Bound the tail by a geometric series.
    require(0<z<1,'exp range')
    return sum(z**i/factorial(i+1) for i in range(10))+z**10/factorial(11)/(1-z/12)


def check(n,xi,rho,loss,limit):
    xi,rho,loss,limit=map(F,[xi,rho,loss,limit])
    R=T*rho
    z=sigma*T*(n+1)
    H=(2*sigma*(n+2)+X/R)*T*mean_upper(z)
    require(H<loss<1,'transport')
    L=(1-loss)*R
    v=F(".258")*T/L
    require(0<v<4096,'production')
    cost=xi*F(".00147")*L**3*(1-v/4096)**4096/(F("2.72")*T)-F("1e-23")*T*R
    budget=F("5.01e-36")+F("1.98")*(2*X*R+F("5.65e-9")*n/12*R**2)
    cap=F("2.001e-25")*budget/F(".9999")**4
    print('%4d  %7.1g  %9g  %.8f  %.7g  %.7g  %.7g' %
          (n,xi,rho,H,cost,budget,cap))
    require(cost>budget,'energy')
    require(cap<limit<F("2e-13"),'shell')
    if n==900:
        require(cost>73000000 and budget<69000000,'example')
        require(cap<F("2e-15")*F(".118")**2/2,'kinetic fraction')


def moving(n,a,rho,loss,limit):
    # Compare cost/R^2 and budget/R^2 at any hit of an increasing radius.
    Rmax=T*rho
    Rmin=Rmax/F("2.72")**a
    z=sigma*T*(n+1)
    m=mean_upper(z)
    historical=(1+z*m-F("2.72")**(-a))/(z+a)
    H=sigma*T*(n+2)*(m+historical)+X*T*m/Rmin
    loss=F(loss)
    require(0<H<loss<1,'increasing envelope')
    v=F(".258")*T/((1-loss)*Rmin)
    require(0<v<4096,'production')
    cost=F(".00147")*(1-loss)**3*Rmin*(1-v/4096)**4096/(F("2.72")*T)-F("1e-23")*T/Rmin
    def work(r):
        return F("5.01e-36")+F("1.98")*(2*X*r+F("5.65e-9")*n/12*r**2)
    cap=F("2.001e-25")*work(Rmax)/F(".9999")**4
    ratio=cost*Rmin**2/work(Rmin)
    print('%4d %d %5d %.8f %.6g %.6g'%(n,a,rho,H,ratio,cap))
    require(ratio>(F("1.42") if n==1024 else F("1.19")) and cap<F(limit)<F("2e-13"),'increasing radius')
    if n==1200:require(cap<F("2.7e-13")*F(".118")**2/2,'late ratio')


if __name__=='__main__':
    print('N   fraction   R/T*   loss bound   cost min   budget max   r max (rounded)')
    for args in [
        (16,'1','.037','.016','3.4e-24'),
        (128,'1','.057','.114','6.4e-23'),
        (256,'1','.08','.233','2.6e-22'),
        (512,'1','.17','.49','2.3e-21'),
        (512,'.001','10','.49','7.9e-18'),
        (800,'1','1','.815','1.3e-19'),
        (900,'1','10','.937','1.4e-17')]:
        check(*args)

    require(T*sigma<F('.000427'),'angular range')
    print('N   a  Rmax/T*   loss bound  cost/budget min  r max (rounded)')
    moving(1024,2,8,'.802','1.01e-17')
    moving(1200,3,100,'.905','1.85e-15')
