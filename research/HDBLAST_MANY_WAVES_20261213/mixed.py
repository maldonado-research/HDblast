"""Rational checks of the delayed scattering estimate for several wavelengths."""
from fractions import Fraction as F
from math import comb, factorial, isqrt

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

pi0, pi1, eu = F("3.141"), F("3.142"), F("2.72")
T, mu, q = 456000, F(".28612"), F(".303")
delta = F(".002")
rho = 1-2*delta
step = F("1e-14")


def down(x):
    return isqrt(x//(step*step))*step


def up(x):
    return down(x)+step


def weight(m):
    return F((2*m+1)*comb(2*m,m), (m+1)*4**m)


# Last azimuthal index, weighted impulse cap and cutoff floor in millions,
# budget and conditional excitation floor in comoving units.
rows = [
    (2,400,1000,730000000,1000000000),
    (3,1200,3500,10000000000,12000000000),
    (4,3000,10000,87000000000,95000000000),
    (5,7000,24900,620000000000,640000000000),
]


def early():
    assert T==906000-450000
    assert sum(F(9**j,factorial(j)) for j in range(7))>1000
    assert sum(F(1,factorial(j)) for j in range(6))+F(7,6*720)<eu
    # Consequence of the prefix Q ceilings in spectrum.py.
    widths = (400000,20000,20000,10000)
    caps = (F(".4"),26,1710,14000)
    assert sum(widths)==450000
    assert sum(w*up(c/F(".48")) for w,c in zip(widths,caps))<3500000
    assert 1+F("1.01")/delta < 510
    assert 1+F(7,9)*F(".6")**2==F("1.28")
    assert 4/(F("4.71")*452540942)>F("1.4e-9")
    assert 12/(F("4.699")*452540941)<F("5.65e-9")
    assert F("3.17e-18")**2/(2*F("1.4e-9")) < F("4e-27")


def check(M,r,k,budget,cost):
    R, K = r*10**6, k*10**6
    assert 2<=M<=5 and 4*10**6<=K<=25*10**9
    w = F("1.3")
    for m in range(1,M+1):
        a = w if m<M else F(1)
        assert 1<=a/weight(m)<4
        assert (2*m+2)*a/weight(m) <= (2*M+2)/weight(M)
        assert m*m*a <= M*M
        # The averaged squared amplitude before normalization.
        integral = sum(F(comb(m,i)*(-1)**i,2*i+1) for i in range(m+1))
        assert (m+1)*integral*weight(m)==1
    P = F("4e-27")+F("3.17e-18")*2*R+F("5.65e-9")*(2*M+2)*R**2/(24*weight(M))
    assert 2*P < budget < cost
    density=F("2.002e-25")*budget
    assert density < F("1.242e-13") and 2*density/F(".118")**2 < F("1.79e-11")
    # The profile estimates in a thin equatorial region.
    eps=F(3500000,R)
    assert eps<1
    D=up(2*(1+w*(M-1)))
    Lmax=D*(1+eps)*R
    U=isqrt((9*Lmax)//(pi0*T))+1
    C=2*down(F(2))*M
    Cp=2*up(F(2))*M
    H=10*U/(C*R)
    assert H<F("1e-5")
    err=4*M*H**2*(1+eps)
    assert err*D < F(".0001")
    assert 1001*err**2*M < F(".01")
    assert pi0*T*U**2 >= 9*Lmax
    Bmax=Cp*R*H*up(F(M))*(1+eps)
    assert Lmax+Bmax+U+15*3500000 < K
    assert Bmax < F(".01")*F(".001")*R
    # Weighted angular estimate and both projection errors.
    b2=F("1.001")*(1+eps)**2+F(".01")
    lower=down(w)*(1-eps)-F(".0011")
    assert lower>0
    a=pi1*T*mu**2/rho
    L=lower**2-4*a*up(w)*(1+eps)/(7*R)
    assert L>0
    L74=down(down(L**7))
    c34=up(up(F("1.28")**3))
    pref=F(".999")**2*q*q*rho**2*down(rho)/(2*pi1**3*eu*T*up(F(T)))
    G=pref*R**2*down(F(R))*L74/(Cp*up(b2)*c34)
    E=2*H*q*q*U**2*(mu**2+(U+Bmax)**2)/(4*pi0*pi0*delta)
    assert down(G)-up(E)-up(F(510*14000)) > up(F(cost))
    print("Mixed",2*M,"waves, U",U,"Q below",budget,"cost above",cost)


if __name__=="__main__":
    early()
    for row in rows:
        check(*row)
