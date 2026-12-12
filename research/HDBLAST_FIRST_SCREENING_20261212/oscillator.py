"""Rational bounds for the first electric maximum of the reduced oscillator."""
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
RATE, B = Q('452540941.06380904'), Q('5201356182.053545')
MU, CHARGE = Q('.28611890789888017'), Q('.303')
C = 3 / (Q('4.7') * RATE)
SCALE, N = 10**27, 2048
# Proposed centers in billionths, checked independently at both edges.
PEAKS = {120:31060822, 130:31311638, 150:31769487, 155:31876142,
         156:31897137, 157:31918023, 160:31980041}
FACTORS = {'0.001':90990379, '0.01':57948796, '0.1':41477830,
           '0.5':34319566, '2':29772393, '10':25729530}


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def angle(n):
    # Two consecutive partial sums bracketing arctan(1/n).
    lower = sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(18))
    return lower,lower+Q(1,37*n**37)


a,b = angle(5)
d,e = angle(239)
PI0,PI1 = 16*a-4*e,16*b-4*d


def exp_bounds(lo,hi,div):
    """Enclose exp(-x)*SCALE for lo/div <= x <= hi/div in directed integers."""
    if lo>=60*div:
        return 0,SCALE//10**24  # exp(5)>100
    require(hi<64*div,'exponent reduction')
    left = lo*SCALE//(64*div)
    right = -((-hi*SCALE)//(64*div))
    L = U = term_l = term_u = SCALE
    for j in range(1,23):
        denom = SCALE*j
        term_l = term_l*left//denom
        term_u = -((-term_u*right)//denom)
        if j%2:
            L -= term_u
            U -= term_l
        else:
            if j<22:  # Stop lower at odd degree 21.
                L += term_l
            U += term_u
    require(0<L<=U,'Taylor bounds')
    for _ in range(6):
        L = L*L//SCALE
        U = -((-U*U)//SCALE)
    return L,U


def integral(p):
    """Composite Simpson enclosure of integral_0^1 t^2 exp(-r/t) dt."""
    r0,r1 = PI0*MU**2/p, PI1*MU**2/p
    lo = r0.numerator*N*SCALE//r0.denominator
    hi = -((-r1.numerator*N*SCALE)//r1.denominator)
    A = D = 0
    for j in range(1,N+1):
        w = j*j*(1 if j==N else 4 if j%2 else 2)
        lower,upper = exp_bounds(lo,hi,j*SCALE)
        A += w*lower
        D += w*upper
    err = Q(1200,180*N**4)/r0**2
    return Q(A,3*SCALE*N**3)-err,Q(D,3*SCALE*N**3)+err


def multiplier(speed,p):
    # Source multiplier that makes p a stationary value of y.
    g = (B*speed-Q(30,47))/RATE
    work = (C*g+g*g*Q('1e-35')/p**2)/(CHARGE**2*p)
    small,large = integral(p)
    require(0<small<=large and g>0,'positive inputs')
    return work*PI0**3/large,work*PI1**3/small


def decimal(billionths):
    return '0.'+str(billionths).zfill(9)


def bracket(speed,h,center):
    lo,hi = decimal(center-1),decimal(center+1)
    require(multiplier(speed,Q(lo))[0]>h and multiplier(speed,Q(hi))[1]<h,
            ('peak bracket',speed,h))
    return [lo,hi]


def time_bounds(peak):
    # Lower and upper peak times for u=.156 with the nominal source.
    g = (B*Q('.156')-Q(30,47))/RATE
    lo,hi = map(Q,peak)
    m0 = 9
    require(1+PI0*MU**2/hi > m0,'curvature exponent')
    w0,w1 = Q('.0000502891'),Q('.0000502892')
    require(w0**2 < C*g < w1**2,'growth rate')
    def sinh2(v):
        E = Q(v,SCALE)
        return ((1/E-E)/2)**2
    # sinh is decreasing as a function of exp(-s).
    left = sinh2(exp_bounds(27061,27061,1000)[0])
    right = sinh2(exp_bounds(27062,27062,1000)[1])
    require(left < lo**2*C/(g*Q('1e-35')) and hi**2*C/(g*Q('1e-35')) < right,
            'inverse hyperbolic sine')
    require(2*exp_bounds(694,694,1000)[1] < SCALE,'log 2')
    require(538107 < Q('27.061')/w1 and (Q('27.062')+2*Q('.694')/m0)/w0 < 541196,
            'peak time')
    return [538107,541196]


def calculate():
    require(sum(Q(5**i,factorial(i)) for i in range(8))>100 and N%2==0,'constants')
    fixed = {f'0.{v}':bracket(Q(v,1000),1,p) for v,p in PEAKS.items()}
    varied = {k:bracket(Q('.156'),Q(k),p) for k,p in FACTORS.items()}
    low,high = multiplier(Q('.156'),Q('.1'))
    threshold = ['0.000674587','0.000674588']
    require(Q(threshold[0])<low<=high<Q(threshold[1]),'critical multiplier')
    return dict(rate=str(float(RATE)),B=str(float(B)),mu=str(float(MU)),q='.303',
                x0_squared='1e-35',a='4.7',simpson_intervals=N,
                peak_by_u_at_unit_multiplier=fixed,
                peak_time_at_u_0156=time_bounds(fixed['0.156']),
                peak_by_multiplier_at_u_0156=varied,
                multiplier_for_peak_01_at_u_0156=threshold)


if __name__=='__main__':
    result = calculate()
    require(result==json.loads((HERE/'oscillator.json').read_text()),'archived result')
    print(json.dumps(result,indent=2))
