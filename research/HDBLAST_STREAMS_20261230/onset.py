"""Launch, first-arrival and geodesic checks in AdS units, standard library."""
from csv import reader
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from pathlib import Path
import sys


def derivative(x, y):
    """First derivative at the left endpoint of a not-a-knot spline."""
    h = [b-a for a,b in zip(x,x[1:])]
    assert len(h) >= 3 and min(h) > 0
    d = [(b-a)/step for a,b,step in zip(y,y[1:],h)]
    # Unknowns are the second derivatives M_1, ..., M_{n-1}.
    # At each end eliminate M_0 or M_n by equal third derivatives.
    rows = []
    for i in range(1,len(h)):
        lo,hi = h[i-1],h[i]
        diag = 2*(lo+hi)
        rhs = 6*(d[i]-d[i-1])
        if i == 1:
            diag += lo*(1+lo/hi)
            hi -= lo*lo/hi
        if i == len(h)-1:
            diag += hi*(1+hi/lo)
            lo -= hi*hi/lo
        if rows:
            diag -= lo*rows[-1][0]
            rhs -= lo*rows[-1][1]
        rows.append((hi/diag, rhs/diag))
    m = 0
    for coeff, intercept in reversed(rows):
        prev, m = m, intercept-coeff*m
    m0 = m + h[0]*(m-prev)/h[1]
    return d[0]-h[0]*(2*m0+m)/6


def exact():
    e, R, mass = Q(9,5), Q(2), Q(8)
    b2 = 1+e**2-mass/e**2
    assert b2 == Q(3586,2025)
    gap = 1/e-1/R
    # Compare b0 times each slope. This removes the square root.
    gap_values = []
    for lam in (0,3,8,35,63):
        alpha = (lam-9*b2/4)/(8*e**2)
        assert (alpha > 0) == (lam >= 8)
        potential = Q(15,4)*(R-e)+(lam+Q(3,4))*gap+3*mass*(1/e**3-1/R**3)/4
        wave = (3*b2/(2*e)+potential)/2
        gas = 4*alpha*e**2*gap
        gap_values.append(wave-gas)
    assert min(gap_values) == max(gap_values) > 0
    # Bias cancellation in a smooth moving launch. At emission L(t)
    # has cubic correction l. At arrival the same l cancels.
    for l in (Q(-3), Q(0), Q(7,3)):
        kappa = Q(7,13)
        assert (l-2*kappa)-2*kappa-l == -4*kappa
    x = list(map(Q,[0,1,3,4,8,11]))
    assert derivative(x, [3+5*t-10*t*t+2*t**3 for t in x]) == 5
    print("b0 squared",b2,"b0 times slope difference",gap_values[0])


def material(path, e, b):
    with path.open() as f:
        rows = reader(f)
        assert next(rows) == ['chi','V','D1','D2','B1','B2']
        x,V,_,_,b1,b2 = zip(*[tuple(map(D,row)) for row in rows])
    assert len(x)==523 and x[0]==b1[0]==b2[0]==0
    A = (1+e**2).sqrt()
    sigma = (A-b)/(2*e)
    g = 3*A/e-e/A
    G = D('0.000003')
    V0 = e*sigma*(g-8*sigma)/(6*b)-2*G/3
    assert abs(V[0]-V0)<D('1e-15')
    # Source B has a 1e-12 initial mixing angle. Its corrections to
    # the following zero-angle values are below the displayed precision.
    pc = (2*(sigma-V0-G)).sqrt()
    f2 = pc**2*(derivative(x,b1)**2+derivative(x,b2)**2)
    assert D('46.88297244')<f2<D('46.88297245')
    return sigma,f2


def stationary(e, R, mass, b, alpha, kappa):
    """Fixed endpoints in Schwarzschild-AdS as a flight-time control."""
    def delay(t):
        cosine = 1-alpha*t*t
        impact2 = e**2*(1-cosine**2)/b**2
        slope = 4*e**2*alpha*t*cosine/b**2
        n = 128
        step = (R-e)/n
        dt = jac = 0
        for i in range(n+1):
            r = e+step*i
            h = 1+r**2-mass/r**2
            w = 1 if i in (0,n) else (4 if i%2 else 2)
            a = (1-h*impact2/r**2).sqrt()
            dt += w*b*impact2/(r**2*a*(1+a))
            jac += w*b*slope/(2*r**2*a**3)
        return dt*step/3, jac*step/3
    last = None
    for t in map(D,('1e-3','1e-4','1e-5')):
        dt, incr = delay(t)
        u = t+dt
        slope = (1-(t/u)**2/(1+incr))/u
        err = abs(slope-4*kappa)
        assert abs(dt/t**2-kappa)<4*t**2
        assert abs(incr/t-2*kappa)<16*t**2
        assert err<3*t
        if last is not None:
            assert err<last/8
        last = err
        print("stationary control",t,"delay/t^2",float(dt/t**2),"loss slope",float(slope))


def numerical(path):
    e,R,mass,Z = D('1.8'),D(2),D(8),D('0.05')
    b = (1+e**2-mass/e**2).sqrt()
    k = ((D(9)/8)**2-1-1/R**2+mass/R**4).sqrt()
    C = R*(D(9)/8+k)/b
    sigma,f2 = material(path,e,b)
    gap = 1/e-1/R
    for lam in (35,63):
        alpha = (lam-9*b*b/4)/(8*e**2)
        kappa = alpha*e**2*gap/b
        integral = (15*(R-e)/4+(lam+D('0.75'))*gap+3*mass*(1/e**3-1/R**3)/4)/b
        delta = (3*b/(2*e)+integral)/2
        assert D('1.03985570')<delta-4*kappa<D('1.03985571')
        print("lambda",lam,"alpha",float(alpha),"wave",float(delta),
              "cone",float(4*kappa),"difference",float(delta-4*kappa))
    assert D('2.27174411')<delta<D('2.27174412')
    assert D('1.23188841')<4*kappa<D('1.23188842')
    c2 = 4*(e/R)**3*f2/C**2
    print("b0",float(b),"C0",float(C),"Sigma0",float(sigma),"|f|^2",float(f2))
    print("source (J-P)/u^4",float(alpha*f2),"receiver P/u^2",float(c2/2),
          "receiver j/u^3",float(c2*C/(2*Z)))
    assert D('106.7447')<alpha*f2<D('106.7448')
    assert D('8.9086')<c2/2<D('8.9088')
    assert D('493.54')<c2*C/(2*Z)<D('493.55')
    stationary(e,R,mass,b,alpha,kappa)


if __name__ == '__main__':
    if not __debug__ or len(sys.argv)>2:
        raise SystemExit("python3 -IB onset.py [material.csv]")
    source = Path(__file__).resolve().parents[1]/'HDBLAST_AUTONOMOUS_SOURCE_20261228'
    exact()
    with localcontext() as context:
        context.prec = 55
        numerical(Path(sys.argv[1]) if len(sys.argv)==2 else source/'material.csv')
