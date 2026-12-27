"""Rational early-time energy bounds with a passive exterior. Python 3.12."""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Enable assertions")

N = 1300000
E = F('1.8')
DEPTH = F('2e-6')
COLD = 1350000
UNIT = 10**12

def up(x):
    return -((-x*UNIT)//1)

def sqrt_up(x):
    return F(isqrt(int(x*UNIT**2))+1, UNIT)

def sin_upper(x):
    assert 0 < x < F('1.5')
    return sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(9))

def inverse_polynomial():
    # Coefficient bounds on the six real quadratic factors.
    poly = [F(1)]
    for k in range(1,12,2):
        hi = 2*sin_upper(F('3.1415927')*k/24)
        new = [F(0)]*(len(poly)+2)
        for j,p in enumerate(poly):
            new[j] += p
            new[j+1] += hi*p
            new[j+2] += p
        poly = new
    assert len(poly)==13 and poly[0]==1
    # Coefficients of the regular inverse kernel on the unit interval.
    co = [F(up(p/factorial(i)),UNIT) for i,p in enumerate(poly[1:])]
    # Its Hilbert-Schmidt norm squared is a polynomial in cutoff times duration.
    result = [F(0)]*25
    for j,a in enumerate(co,1):
        for k,b in enumerate(co,1):
            result[j+k] += a*b/((j+k-1)*(j+k))
    return result

def copies(n):
    return max(0,n*(n+1)*(2*n+1)//6-1)

def thermal_blocks():
    # I4 upper by integral test. I1 lower via pi squared.
    assert 24*(sum(F(1,k**5) for k in range(1,41))+F(1,4*40**4)) < F('24.89')
    assert F('3.1415926')**2/6 > F('1.644')
    assert F('.0375')**3 < F('1.06')*F('.00005')
    assert F('.687')*F('1.01')*F('1.4')*F('1.028') < 1
    mult = 3*800*F('1.35')**5/(F('.196')*F('24.89')*(E*COLD)**3)
    step = N//200
    assert step*200==N
    for n in range(step,N+1,step):
        y = n/(E*COLD)
        assert 0 < y < F('.54')
        hot = mult*(F('1.644')-y+y**2/4-y**3/36)
        yield n, (copies(n)-copies(n-step))*hot

def lower(poly, blocks, duration, beta, width):
    here = beyond = 0
    t = duration*F('1e-9')
    for n, hot in blocks:
        mu = n/E
        u = mu*t/width
        hs2 = F(0)
        for c in poly[::-1]:
            hs2 = u*hs2+c
        norm2 = 1+sqrt_up(2*hs2)+hs2
        delta = (mu*t)**2/4
        z = DEPTH*mu**2*t
        assert 0 < delta < 1 and 0 < z < 1
        contribution = beta*hot*(1-delta)/norm2
        here += (UNIT*contribution)//1
        beyond += (UNIT*contribution*(1-z))//1
    return F(here,UNIT),F(beyond,UNIT)

if __name__=='__main__':
    poly = inverse_polynomial()
    blocks = list(thermal_blocks())
    assert sum(w for n,w in blocks)>144
    print("beta floor, width floor, duration in 1e-9, source ratio floor, distant ratio floor")
    for b,r,rows in [
        ('.687','.0375',[(1,88),(10,32),(30,'5.9'),(50,'1.79'),(60,'1.11'),(62,'1.01')]),
        ('.80','.039',[(1,103),(10,39),(30,'7.4'),(50,'2.30'),(60,'1.43'),(F('67.9'),'1.03')]),
    ]:
        for t,minimum in rows:
            local, remote = lower(poly,blocks,t,F(b),F(r))
            assert local > remote > F(minimum)
            if t==50:
                assert local > (F('1.81') if b=='.687' else F('2.33'))
            if t==F('67.9'):
                assert local > F('1.04')
            print(b,r,float(t),float(local),float(remote))
