"""Rational checks on the conditional Landau-level energy ceiling."""
from fractions import Fraction as Q
from math import factorial
import json


def need(ok):
    if not ok:
        raise ArithmeticError('Pair-energy certificate failed')


def prove():
    lo,hi,T=map(Q,('4.69','4.71','.002346'))
    q,m,d=map(Q,('.303','.000511','2.6e-12'))
    L=Q('50e-6')/Q('1.973269804e-16')
    M2=6*(Q('2.435e18')*L)**2
    pi=Q('3.141593')
    need(Q('.011')<T*lo and 1-Q('.03')**2>Q('.999')**2)
    x=Q('.189')
    need(2*pi*Q('.03')/Q('.999')<x)
    need(sum((-x)**j/factorial(j) for j in range(4))>Q('.82'))
    need(q**10*M2>(Q('5e11')*4*pi**3)**4)
    need((pi*m*m*(hi*L)**2)**2<d*d*q*q*M2)
    X0=Q('2.3e-29')
    initial=hi**4*Q('1e-60')
    need(initial<X0**2 and Q('.708')**2>Q('.5'))
    # F = F0 / h^2. Multiply the work and cost by h^4. For 0 < h <= 1
    # the initial terms and mass suppression are worst at h=1.
    bounds={}
    for N,F,retained,wmax,dmin,rmax,divisor in (
            (3,'6e-12','.985','2.81e-13','3.05e-13','6e-16',100),
            (6,'3e-11','.942','1.405e-11','1.53e-11','3e-14',30)):
        F,retained,wmax,dmin,rmax=map(Q,(F,retained,wmax,dmin,rmax))
        field=retained*F
        need(Q('.999')**2*(F*F-(T/Q('.03'))**2*(X0+N*F*Q('.708'))**2)>field**2)
        work=initial+Q('5.202e9')*F*(X0+N*F/2)
        need(work<wmax<dmin and wmax/lo**4<rmax)
        need(d*T<field)
        cost2=(Q('5e11')*Q('.82')*T*(1-d*T/field))**2*(field/T)**5
        need(cost2>dmin**2)
        need(rmax*divisor**4<Q('7.5e-8'))
        bounds[N]=dict(work_upper=float(wmax),debit_lower=float(dmin),
                       density_upper=float(rmax),reduced_cost_fraction='1/'+str(divisor),
                       reduced_cost_density_upper=float(rmax*divisor**4))
    # C^4 = 6(M4 L)^2/Dg. Bound [Dg K/(kappa C)]^2 (u/.1)^4.
    Dg=Q('3.14159')**2*16/30
    floor2=(Dg*1000/Q('1e-5'))**4*Q('.38')**8*Dg/M2
    need(floor2>Q('8e-15')**2 and Q('7.5e-8')>=125000000*Q('6e-16'))
    return bounds


if __name__=='__main__':
    print(json.dumps(prove(),indent=2))
