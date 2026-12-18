"""Uniform estimates and a one-sided static radius limit. Standard library."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")
b = run_path(str(Path(__file__).with_name('bounds.py')))
Jet,I,num,point = (b[n] for n in ('Jet','I','num','point'))
zero,one,two = num(0),num(1),num(2)


def check_adjoint():
    x,h,m = Q('1.588'), Q('.463'), Q('18.1')
    assert Q(17,64)-Q('1.844')/36 > h*h
    assert 1/(3*x*h)<Q('.454')
    # The quadratic governing the derivative of the limiting cap.
    def derivative(t):
        return -16*t*t+Q('17.4')*t-Q('3.6')
    assert derivative(Q('.809'))>0>derivative(Q('.810'))
    assert 100*Q('.810')**2*Q('.191')*(4*Q('.810')-Q('1.8')) < m
    # Ratio t=D/A on the low mass interval, and the general derivative.
    assert 1-Q('1.4')/(Q('1.635')**2*(1+Q('1.635')**2))>Q('.92')**2
    assert -16*Q('.92')**2+3*(4+Q('1.8'))*Q('.92')-2*Q('1.8') < 0
    for r,k,lower,minimum in [('1.635',Q(79,15),'.72','3.24'),
                               ('1.8',Q('5.5'),'.65','3.15')]:
        assert 8*(1-k*Q('.454')/4096)**4096>Q(lower)
        a=point(r)
        A=(one+a*a).root()
        D=(one+a*a-point(lower)/(a*a)).root()
        L=two*a*D*D*(A-D)*(num(4)*D-two*A+one/A)
        assert L.lo>point(minimum).hi
    j=m*Q('.317')/(160*x*h*h)
    assert 0<j<1 and (1-j/32)**(-32)<Q('1.13')
    assert Q(1,160)/h**3<Q('.066')
    p=Q('1.13')*m
    assert 0<1-Q('.066')*p*Q('.092')
    assert p*(Q('.317')+Q('.092'))/(1-Q('.066')*p*Q('.092'))<10
    assert 1/Q('1.13')-Q('.066')*10>0
    assert min(Q('1.4')/8,Q('3.15')/m)*Q('.271')>Q('.046')
    # Derivative magnitudes in the limiting D, Y equations.
    assert m/(8*Q('1.73')*x*h)<2 and m/(2*x*x*h)<8


def coefficients(z0,init,order):
    """Clock s=1/2-z. At e=2 use D instead of the mass as first state."""
    D,Y = Jet([init[0]]),Jet([init[1]])
    for n in range(order):
        unit,two0,four,five,A,B = [Jet([q]+[zero]*n) for q in
                                      (one,two,num(4),num(5),num(5).root(),num(9,8))]
        z = Jet(([z0,-one]+[zero]*n)[:n+1])
        k = z*z
        mu = four*(five-D*D)
        sigma = B+Y*k*k
        H = (sigma*sigma-unit-k+mu*k*k).root()
        x = H+sigma
        # L = 4 D^2 (A-D)(4D - 2A + 1/A) and dmu = -8D dD.
        speed = D*(A-D)*(four*D-two0*A+unit/A)/(two0*x*H)
        gain = four*D*speed/x
        D.a.append(speed.a[n]/num(n+1))
        Y.a.append(gain.a[n]/num(n+1))
    return D.a,Y.a


def envelope(steps=128,order=9):
    h=num(1,3*steps)
    state=[num(3).root(),zero]
    for i in range(steps):
        z=num(1,2)-num(i,3*steps)
        local=coefficients(z,state,order-1)
        tube=[q+I(-r*h.hi,r*h.hi) for q,r in zip(state,(2,8),strict=True)]
        high=coefficients(I(z.lo-h.hi,z.hi),tube,order)
        for j,(a,r) in enumerate(zip(local,high,strict=True)):
            t=r[order]
            for term in reversed(a):
                t=term+h*t
            state[j]=t
    D,Y=state
    mu=num(4)*(num(5)-D*D)
    return mu,Y,Y*(num(9,8)+num(15,64).root())/num(4)


if __name__=='__main__':
    check_adjoint()
    print('Uniform static power and adjoint margins verified')
    mass,Y,frac=envelope()
    print('limiting mass',mass.show())
    print('limiting Y',Y.show())
    print('fraction of unrestricted total',frac.show())
    assert mass.inside(Q('2.11161255'),Q('2.11161256'))
    assert Y.inside(Q('1.7762642675062'),Q('1.7762642675064'))
    assert frac.inside(Q('.7145568854397'),Q('.7145568854398'))
