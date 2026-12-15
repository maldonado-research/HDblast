"""Two-sided occupation tests for the reversible collision equation. See onset.md."""
import argparse
import csv
import math
from pathlib import Path

from mpmath import iv
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
iv.dps = 45
I, exp, sqrt = iv.mpf, iv.exp, iv.sqrt
mu, qi, g = I('.01'), I(20), I('5.1e-7')
kap = sqrt(1-4*mu**2)
p = kap/2
r = I('.26')
h = I('3.5')

# Each pair consists of a comparison deadline and a log momentum offset.
# Direct witnesses suffice, no optimization or fitted crossing time is needed.
CASES = {
    '1e-10': ('.1828 .3093 .4006',
              '.255 .403   .526 .706   .76 .939   .260 .410   .571 .752'),
    '1e-8':  ('.02065 .03792 .05205',
              '.0215 .04206  .0408 .0783  .0574 .108  .0216 .0422  .041 .0787'),
    '1e-6':  ('.002094 .00389 .00539',
              '.00211 .00421  .00394 .00785  .00548 .0109  .00212 .00422  .00394 .00785'),
    '1e-4':  ('.0002097 .000390 .000541',
              '.000211 .0004219  .000392 .0007837  .000545 .001089  .000212 .000423  .000393 .000785')
}
FIELDS = ('eta threshold loss_coeff early deadline offset momentum early_gap '
          'gain loss late_gap parent_floor hard_tail optical_factor visible_bound '
          'unswept_gain k_min k_max phase_min phase_max mean_delta mismatch_span coherence_floor').split()


def get_inputs():
    with (HERE.parent/'HDBLAST_SEQUENCE_20261215'/'late.csv').open() as f:
        row, = [u for u in csv.DictReader(f) if
                [u[k] for k in 'case stretch drag q0 start model'.split()]
                == ['0-16384','1','0.3','0.333333333333','20','sweep']]
    return I(row['beta']), qi**2*I(row['hidden_start'])


beta, W = get_inputs()
b = kap**3/beta
tc = (90/(I('106.75')*iv.pi**2)*160*beta/(24*iv.pi**2))**I('.25')


def background(T, C):
    j = qi**2-W-b*(exp(3*T)-1)/3
    assert j > 0
    Q = sqrt(j+W*exp(-T))
    return j, Q, C*qi/Q


def integral(T,t,A,J):
    # Piecewise antiderivative plus a separate floating-point quadrature.
    def e(k,x):
        return (exp(k*x)-1)/k
    m = t/2
    base = e(h,T)-e(h-1,m)-exp(-t)*(e(h+1,T)-e(h+1,m))
    second = (exp(h*T)*((h*T)**2-2*h*T+2)-2)/h**3
    exact = A*base-J*second
    T,t,A,J = (float(x.mid) for x in (T,t,A,J))
    def kernel(v):
        return math.exp(3.5*v)*(-A*math.expm1(-min(v,t-v))-J*v*v)
    check = quad(kernel,0,T,points=[t/2],epsabs=1e-22,epsrel=2e-13)[0]
    assert exact > 0 and math.isclose(float(exact.mid),check,rel_tol=3e-12)
    return exact


def trial(eta,B,c,U,T,t):
    assert 0 < U < T < t < 2*T
    C = eta*mu**2/(g*qi)
    target = iv.log(1+B)
    _,_,Cu = background(U,C)
    soft = 16*p**3*U**2/(2*mu**4*(1-r**4))
    hard = 4*exp(2*U)/(mu*r)**2*(3*p**3*U)**(I(1)/3)*3*U/4
    early_gap = target-160*Cu*exp(3*U/2)*max(soft,hard)
    assert early_gap > 0

    j,Q,C1 = background(T,C)
    R = sqrt(1+4*mu**2*(exp(2*T)-1))
    F = 1-exp(-beta*j*exp(-3*T/2)/(qi*kap**2))-2*(1+B)*C1*exp(5*T/2)*T
    y0 = (1+kap)*exp(-t)/4
    x0 = mu**2*exp(t)/(1+kap)
    assert F > 0 and y0 > mu/2 and x0 < (1+kap)/4
    J = (I(640)/12)*C1*(1+B)*p**3*exp(3*T/2)/(6*(1-(mu/(2*y0))**2)*y0**3)
    A = kap**2*F/(2*R)
    assert A*(1-exp(T-t))-J*T*T > 0
    gain = 160*C*integral(T,t,A,J)/x0**2
    D = tc*((1+B)*C1*b)**I('.25')/(Q*g)*2*T*sqrt(T)*exp(15*T/8)/3
    loss = c*B*D/(1+B)
    late_gap = gain-loss-target
    share = b*C1*(1+B)*exp(9*T/2)*T**2/j
    assert late_gap > 0 and share < I('.001')
    # Swept states alone nearly exhaust the injected number, bounding tails.
    eps = 1-F
    soft = 16*p**3*eps*T**2/(2*mu**4*(1-r**4))
    hard = 4*exp(2*T)/(mu*r)**2*(3*p**3*eps*T)**(I(1)/3)*3*T/4
    tail = 160*C1*exp(3*T/2)*max(soft,hard)
    assert 0 < tail < target
    edge = mu**2/(1+kap)
    kmin = edge*exp(edge*sqrt((target-tail)*exp(-3*T/2)/(40*C1*kap**2)))
    kmax = sqrt(160*C1*exp(7*T/2)*kap**2*T**2/(4*(target-tail)))
    phase_lo = 2*kmin*(exp(U/2)-1)/(g*qi)
    phase_hi = 2*kmax*(exp(T/2)-1)/(g*Q)
    assert kmin < kmax and phase_lo < phase_hi
    # Bound the mean collision correction for any crossed parent shell.
    emitted = (1+B)*C1*exp(3*T/2)*p**3*(2*exp(T)+eps/mu)*T**2/2
    mH = (3*160*emitted*B**2)**(I(1)/3)*exp(T)/p
    mL = (160*emitted)**(I(1)/3)*exp(T)/p
    delta = max(mH,mL+eps*mH)
    # Finite-duration diagnostic for fixed parent and scalar wave vectors.
    assert kmax < p
    span = max(2*phase_hi,4*edge*(exp(5*T/2)-1)/(5*g*Q))
    coherence = iv.cos(span/2)**2 if span < iv.pi else I(0)
    if B==1:
        assert phase_hi < 2*iv.pi
    result = [eta,B,c,U,T,t,x0,early_gap,gain,loss,late_gap,F,J*T**2,D,share,tail,kmin,kmax,phase_lo,phase_hi,delta,span,coherence]
    assert all(z.delta < I('1e-29') for z in result)
    return [float(z.mid) for z in result]


def main(write):
    table = []
    for eta,(early,pairs) in CASES.items():
        ends = list(map(I,pairs.split()))
        starts = list(map(I,early.split()))
        for i,B in enumerate((1,10,100,1,10)):
            c = I(0 if i<3 else '.001')
            row = trial(I(eta),I(B),c,starts[i%3],*ends[2*i:2*i+2])
            table.append(row)
    path = HERE/'onset.csv'
    if write:
        with path.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(FIELDS)
            w.writerows([[format(x,'.13g') for x in row] for row in table])
    with path.open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==20 and list(rows[0])==FIELDS
    for row,ref in zip(rows,table,strict=True):
        for key,value in zip(FIELDS,ref,strict=True):
            assert math.isclose(float(row[key]),value,rel_tol=1e-11)
    print('Verified 20 onset brackets. Smallest log gaps',
          min(x[7] for x in table),min(x[10] for x in table))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
