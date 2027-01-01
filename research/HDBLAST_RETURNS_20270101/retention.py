"""Rational outward comparisons for a grey thermal channel. Run python3 -IB retention.py."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys

q = F
A_MAX, Y_MIN, Y_MAX, HC = map(q, ('3.592', '.123', '.129', '.01'))
r0, r1 = map(q, ('.00826830', '.00826831'))
h0, h1 = map(q, ('.12886025', '.12886034'))
b0, b1 = map(q, ('.1901646', '.1901648'))
residual, heat, margin = map(q, ('1.01e-11', '2.1e-7', '3e-8'))
delta, p_ret, p_emit = map(q, ('.01356', '.00162', '.58905'))
rho_max = r1*(1+q('1e-6'))
TICKS = 10**17
HERE = Path(__file__).resolve().parent


def floor_tick(x):
    return q((x*TICKS)//1,TICKS)


def ceil_tick(x):
    return -floor_tick(-x)


def sqrt_down(x):
    return q(isqrt(x*TICKS*TICKS//1), TICKS)


def cap(a):
    # Decreasing comoving-energy allowance per emitted energy.
    u = Y_MAX/a**2-q('.034045')/a
    return min(delta, q('1.511')*u*u)


def emitted(a, eps):
    return (1+heat-(1+b1*eps*(a-1)/Y_MIN)**-4)/(1-delta)


def absorbed(eps, n):
    # Upper Stieltjes sum by parts. Only cumulative emission is bounded.
    if eps == 0:
        return q(0)
    result, prev = q(0), q(0)
    for j in range(n):
        left = 1+(A_MAX-1)*j/n
        right = 1+(A_MAX-1)*(j+1)/n
        cumulative = emitted(right,eps)
        result += ceil_tick(cap(left)*(cumulative-prev))
        prev = cumulative
    return result


def setup():
    assert 1 < Y_MAX/HC < A_MAX**2
    duration = (A_MAX**2-1)/(2*Y_MIN)
    assert duration < 49 and A_MAX**4*residual/r0 < heat
    assert r1*(1+heat)+A_MAX**4*residual < rho_max
    assert (q('1e-52')+4*(1+rho_max)*A_MAX**2*residual)*duration < margin
    assert h1+margin < Y_MAX
    assert h0-margin-rho_max**2/(2*Y_MIN)-r1*(p_emit+p_ret)*(1+heat)/(1-delta)>Y_MIN
    assert q('3.14159266')*3/16 < p_emit
    assert q('1.511')**2*(1-q('.11810')**2)>q('1.5')**2
    a=q('.095')
    assert Y_MAX+q('1e-26')-HC*(1-a*a) < q('.1191')
    assert 3*q('.1191')*a*a-2*a**3 < p_ret
    assert Y_MAX > A_MAX*q('.034045')
    assert q('.129')**2+q('1e-52') < q('.1290000001')**2


def enclose(low, high, n=256):
    """All constant emissivities in [low, high], all allowed encounters."""
    assert 0<=low<=high<=1
    h = h1+margin
    minimum = floor_tick(h0-margin-rho_max**2/(2*Y_MIN)
                         -r1*(p_emit+p_ret)*emitted(A_MAX,high))
    assert minimum>Y_MIN
    a0 = sqrt_down(minimum/HC)
    floor_w = (1+b1*high*(A_MAX-1)/Y_MIN)**-4
    d = floor_tick(r0*r0*floor_w**2/(2*Y_MAX))
    maximum = ceil_tick(h-d*(1-a0**-4))
    a1 = sqrt_down(maximum/HC)+q(1,TICKS)
    assert 1<a0<=a1<A_MAX
    integral_min = (a0-1)/h+d*(a0-1-(1-a0**-3)/3)/h**2
    integral_max = (a1-1)/minimum
    lower = floor_tick((1+b1*high*integral_max)**-4)
    recovered = absorbed(high,n)
    upper = min(1+heat,ceil_tick((1+b0*low*integral_min)**-4+heat+recovered))
    # Bulk fraction U/(H^2+R^-2) at the first H=.01 crossing.
    density_lo = r0*lower/a1**4
    density_hi = r1*upper/a0**4+residual
    bulk_lo = max(q(0),floor_tick(1-density_hi*(2+density_hi)/HC**2))
    bulk_hi = ceil_tick(1-density_lo*(2+density_lo)/(HC**2+q('1e-52')))
    assert 0<lower<=upper and 0<=bulk_lo<=bulk_hi<=1
    return dict(w_min=lower,w_max=upper,absorbed_max=recovered,
                bulk_min=bulk_lo,bulk_max=bulk_hi,y_min=minimum,y_max=maximum)


def rounded(x, upper):
    k=10**9
    n=-(-x*k//1) if upper else x*k//1
    return f'{n//k}.{n%k:09d}'


def verify(write):
    setup()
    rows=[]
    for s in ['0','.0001','.00065','.000657','.000658','.000659','.000660',
              '.001','.003','.01','.05','.1','.3','.5','.7','1']:
        data=enclose(q(s),q(s))
        for key,value in enclose(q(s),q(s),128).items():
            if key.endswith('_max'):
                assert data[key]<=value+q('1e-12')
        rows.append(dict(epsilon=s,**{k:rounded(v,k.endswith('_max'))
                                      for k,v in data.items()}))
    ranges=['0','.000657','.000660','.0008','.01','1']
    for i in [0,2,3,4]:
        a,b=map(q,ranges[i:i+2])
        row=enclose(a,b)
        if i==0:
            assert row['w_min']>q('.99')*(1+heat)
        else:
            assert row['w_max']<q('.99')
        print('epsilon interval',ranges[i:i+2],float(row['w_min']),float(row['w_max']))
    assert q(rows[-1]['w_max'])<q('.0098') and q(rows[-1]['bulk_min'])>q('.9894')
    path=HERE/'retention.csv'
    if write:
        with path.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with path.open(newline='') as f:
        assert list(csv.DictReader(f))==rows


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    verify('--write' in sys.argv)
