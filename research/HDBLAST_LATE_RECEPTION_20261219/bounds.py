"""Sharp late flux ratio in the spherical comparison class. Standard library."""
from math import exp, sqrt, log, ceil
from fractions import Fraction
if not __debug__:
    raise RuntimeError("Enable assertions")

B, e = 9/8, 1.8
A = sqrt(1+e**2)
C = 2*A-1/A
h = sqrt(B**2-1)
g = 3*A/e-e/A
sigma0 = (A-sqrt(A**2-8/e**2))/(2*e)
turn = .50490940702548449
end = .78910003014914645


def proof_constants():
    q = Fraction
    z, x, X, H, W = map(q, ('.134','1.588','1.844','.463','.719'))
    lag = q('.00105')*z/(x*H)
    assert lag < q('.0002') and 4*H-2*W > q('.4')
    assert 2*lag/(4*H-2*W) < q('.001')
    bound = q('.25')/X-5*(q('.001')*z+10*z**3/(2*x))-4*lag*z/x
    assert bound > q('.096')


def mass(u):
    sigma = g/(8+(g/sigma0-8)*exp(g*u))
    b = A-2*e*sigma
    return b, e**2*(A*A-b*b), 2*e*b*b*(A-b)*(4*b-C)


def geometry(mu, z, Y):
    # (H-h)/z is regular at zero.
    delta = z*(-1+z*z*(mu+2*B*Y+Y**2*z**4))
    H = sqrt(h*h+z*delta)
    return H, B+Y*z**4+H, delta/(H+h)


def full(u, s):
    z,Y,_ = s
    b,mu,L = mass(u)
    H,x,excess = geometry(mu,z,Y)
    return -H*x/b, L/(2*b*x), excess*x/b


def advance(lo, hi, state, n):
    steps = max(1,ceil(n*(hi-lo)))
    dt = (hi-lo)/steps
    for i in range(steps):
        u = lo+i*dt
        def step(f,s):
            return tuple(a+f*dt*b for a,b in zip(state,s,strict=True))
        k = full(u,state)
        m = full(u+dt/2,step(.5,k))
        l = full(u+dt/2,step(.5,m))
        r = full(u+dt,step(1,l))
        state = step(1/6,tuple(a+2*b+2*c+d for a,b,c,d in zip(k,m,l,r,strict=True)))
    return state


def run(n):
    z0 = .40539201703575862
    start = advance(0.,turn,(z0,0.,0.),n)
    zs, Ys, Cs = start
    _, mus, Ls = mass(turn)

    def off(z):
        # Composite Simpson quadrature with fixed retained mass and yield.
        def f(q):
            H,_,excess = geometry(mus,q,Ys)
            return excess/H
        d = (zs-z)/n
        return (f(z)+f(zs)+sum((2+2*(i%2))*f(z+i*d) for i in range(1,n)))*d/3

    out = {}
    for u in (.55,.60,.65,.70,.75,.78,end):
        z,Y,C1 = advance(turn,u,start,n)
        if u == end:
            assert abs(z)<1e-12
            z = 0.
        _,mu,L = mass(u)
        H,x,_ = geometry(mu,z,Y)
        r = 0.
        for _ in range(10):
            zo = z*exp(-r)
            r = off(zo)-(C1-Cs)
        assert abs(r-(off(z*exp(-r))-(C1-Cs))) < 1e-14 and 0<r<.0002
        _,xo,_ = geometry(mus,zo,Ys)
        ratio = Ls/L*exp(-5*r)*(x/xo)**2
        age = (log(z0/z)-C1)/h if z else float('inf')
        if z:
            assert abs(h*age-(log(z0/zo)-Cs-off(zo))) < 2e-13
        out[u] = (ratio, Ys/Y*exp(-4*r), Ys/Y, r, age)
    return out


if __name__=='__main__':
    proof_constants()
    lo,hi = run(1024),run(2048)
    print('u    upper flux ratio   lower density ratio   yield ratio   log radius ratio   wall age')
    last = 1.
    for u,row in hi.items():
        print('%.8f'%u, *(format(v,'.12g') for v in row))
        assert max(abs(x-y) for x,y in zip(lo[u][:4],row[:4],strict=True))<2e-11
        assert row[0]>last and row[1]<row[2]<1
        last = row[0]
