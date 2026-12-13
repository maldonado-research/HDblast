"""Verify current projections in closure.md with rational enclosures."""
from fractions import Fraction as F
from math import comb, lcm
from functools import lru_cache

K, M, N = 20, 64, 28
Q, POWER = 2**320, 150
D = 4*M*N


def need(cond, item):
    if not cond:
        raise ArithmeticError(item)


def ceil(a,b):
    return -(-a//b)


def gates(num,den):
    """Bounds in units of 1/Q for exp(-x) and h(x), x=num/den."""
    z=den << POWER
    need(0<num<z, 'power')
    a,b=(Q*(z-num))//z, ceil(Q*z,z+num)
    for _ in range(POWER):
        a,b=a*a//Q, ceil(b*b,Q)
    # r_256 between zero and 256/(2x), r_0 = h.
    scale=2*num
    lo,hi=0,ceil(256*Q*den,scale)
    for j in range(255,-1,-1):
        val=max(1,j)*Q*Q*den
        lo,hi=val//(scale*(Q+hi)),ceil(val,scale*(Q+lo))
    return a,b,lo,hi


@lru_cache(None)
def weights():
    # Integrate each cardinal polynomial at odd nodes on [0,2N].
    vals=[]
    for i in range(1,2*N,2):
        p=[1]
        scale=1
        for j in range(1,2*N,2):
            if j!=i:
                p=[a-j*b for a,b in zip([0]+p,p+[0])]
                scale*=i-j
        vals.append(sum(F(c*(2*N)**k,(k+1)*scale) for k,c in enumerate(p)))
    for k in range(N):
        need(sum(v*(2*i+1)**k for i,v in enumerate(vals))==F((2*N)**k,k+1),'rule')
    W=lcm(*(v.denominator for v in vals))
    return [int(v*W) for v in vals],W


@lru_cache(None)
def err(k):
    # Tail below t=1/2, then Taylor remainder for exact quadrature.
    w,W=weights()
    norm=F(sum(map(abs,w)),W)
    bound=comb(2*k+10,k)
    ratio=F(2,M)
    return (F(22*bound,2**176)
            +22*bound*F(9,8)**(10+k)*(1+norm)*ratio**N/(1-ratio))


@lru_cache(None)
def poly(k):
    # P_k^(0,10)(2t-1), coefficients in ascending powers of t.
    return [(-1)**(k-j)*comb(k,j)*comb(k+10+j,k) for j in range(k+1)]


@lru_cache(None)
def samples():
    w,_=weights()
    out=[]
    for j in range(M*N):
        i=D//2+2*j+1
        coeffs=[]
        for k in range(K+1):
            u=0
            for n,c in enumerate(reversed(poly(k))):
                u=u*i+c*D**n
            coeffs.append(w[j%N]*11*i**10*u)
        out.append((i,coeffs))
    return out


def integrate(A,laws):
    _,W=weights()
    # Extra entry for the norm, with polynomial P_0=1.
    sums={law:[[0,0] for _ in range(K+2)] for law in laws}
    for i,p in samples():
        a,b,l,h=gates(A.numerator*D**5,A.denominator*i**5)
        vals={'B':(a*(Q+l)//Q,ceil(b*(Q+h),Q)),
              'C':(a*i**5//D**5,ceil(b*i**5,D**5)),
              'F':(a,b)}
        for law in laws:
            low,high=vals[law]
            accum=sums[law]
            for k,u in enumerate(p):
                x,y=u*low,u*high
                accum[k][0]+=min(x,y)
                accum[k][1]+=max(x,y)
            x,y=p[0]*low**2,p[0]*high**2
            accum[-1][0]+=min(x,y)
            accum[-1][1]+=max(x,y)
    for law in laws:
        result=[]
        for k,(x,y) in enumerate(sums[law]):
            moment=k<=K
            j=k if moment else 0
            denom=2*M*W*D**(10+j)*Q**(1 if moment else 2)
            result.append((F(x,denom)-err(j), F(y,denom)+err(j)))
        report(A,law,result)


def fractions(k):
    l=10+2*k
    a,b,c=F((k+11)*(k+12),(l+1)*(l+2)),F(2*k*(k+11),l*(l+2)),F(k*(k-1),l*(l+1))
    need(a+b+c==1 and (l+2)*a-l*c==12,'split')
    return a,b,c


def report(A,law,data):
    dlo,dhi=data[-1]
    need(dhi>=dlo>0 and data[0][0]>0 and data[1][0]>0,'positive')
    vals=[]
    for k,(x,y) in enumerate(data[:-1]):
        z=F(2*k+11,11)
        vals.append((z*max(0,x,-y)**2/dhi,z*max(abs(x),abs(y))**2/dlo))
    p0,p1=vals[:2]
    r14=(F(6,7)*p1[0]/p0[1],F(6,7)*p1[1]/p0[0])
    tail=1-sum(a for a,b in vals)
    need(0<=tail<F(1,10**8),'tail')
    outcomes=[p0]
    for channel in range(3):
        lo=sum(fractions(k)[channel]*ab[0] for k,ab in enumerate(vals) if k)
        hi=sum(fractions(k)[channel]*ab[1] for k,ab in enumerate(vals) if k)+tail
        outcomes.append((lo,hi))
    target={
        'F':[438584,442075,114422,4919,744376],
        'B':[425462,450466,118725,5347,753150],
        'C':[394037,469762,129663,6538,773456],
    }[law]
    for (x,y),t in zip(outcomes+[r14],target):
        power=2 if (x,y)==r14 else 1
        need(F(t-1,10**6)**power<x<=y<F(t+1,10**6)**power,'table')
    if law=='F':
        need(p0[1]<F('.4386') and r14[0]>F('.7443')**2,'history')
        need((1-p0[1])/7>F('.0802'),'longitudinal')
    print(law, 'A', A, 'table in millionths', target, 'tail < 1e-8')


if __name__=='__main__':
    need(F('3.14159')*F('.28611')**2>F('.046')*F(11,2),'history cap')
    integrate(F(11,2),'F')
    integrate(F(23,4),'BC')
