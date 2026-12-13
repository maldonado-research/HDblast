"""Rational checks for the nonlinear trajectory comparison in compare.md."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit('Run with assertions enabled.')


def main():
    eps, T, B, lam = F('2.001e-25'), 20000, 5201360000, 452540941
    d, X, y = F('2e-25'), F('3.85e-18'), F('4.5e-15')
    H, alpha, u, j = F('.00067'), F('.9999'), F('.0095'), F('1.72')
    density, trace = F('3e-48'), F('1e-27')
    assert F('8.01')*F('4e-13')**2*26*F('.005') < d
    assert eps*(d+(X**2+y**2)/2)/alpha**4 + F('2.2e-48') < density
    assert (eps*F('.028')*25*10**9/alpha**3)**2*d < (trace-F('5e-42'))**2
    assert eps*B*X*y/alpha**4 < F('1e-46')

    # V_phi=(.07632/.0012) v(1-v), v=phi/.0012.
    b, db, dV, ddV = 151, 154*10**6, 30, 90000
    assert b*10**6*(1+F(1,69)) < db
    assert F('63.6')*F(4,9) < dV and F('63.6')*F(5,3)/F('.0012') < ddV
    r, E = j+b*u, F('.0132')
    du = (2*r*db+ddV)/40000+b*b+3*H+3*u
    dE = F(dV,40000)+u
    pressure = 3*u*u+4*density+trace
    dH = (2/(F('4.699')**2*alpha**3)+4*H+(4+4*E+pressure)*dE+
          (1+E)*6*u+2*r*(b+u*db/40000))
    assert max(40000, du, dH, H+1) < 50000
    residual = F('5e-17')
    assert (4+4*E+pressure)*2*density+(1+E)*(8*density+2*trace)+F('4e-17') < residual
    tau = F('.0000443')
    assert F(T,lam) < tau and 50000*tau < F(9,4)
    assert F('2.72')**9 < 10**4 and residual*(10-1)/50000 < F('1e-20')
    clock = F('5e-25')
    assert tau*F('1e-20')/alpha**2 < clock
    assert 2*b*j+(b*b+3*H)*u+dV+F('1e-46') < 800
    assert F(B,lam)*((1+u)*F('1e-20')+(800+u*H)*clock) < F('2e-19')

    c = F('5.65e-9')
    diff = T*X*F('2e-19')+F('6e-21')+F('.001')*y/(4*10**6)**2
    Y = F('6.7e-21')
    assert 851*c*T < F('.097') and diff < Y*(1-851*c*T)
    assert Y <= F('.0000056')*F('1.2e-15') and c*T*Y < F('7.6e-25')
    b = F('.9997')
    err = F('6.4e-21')
    assert (F('3e-21')+T*X*(F('3e-8')+c+F('2e-19')))/(b-F('.097')) < err
    ratio = err/F('1.2e-15')
    assert (1+F('.001939'))*(1-ratio)-ratio-1 > F('.00192')
    assert (1+F('.001942')/(b-F('.097')))*(1+ratio)+ratio-1 < F('.00217')
    assert F('.00192') > 340*F('.0000056')
    assert F('.000024') < F('.015')*F('.00164')
    print('Checked shell clocks, scalar stability, wave spread and signed work remainder.')


if __name__ == '__main__':
    main()
