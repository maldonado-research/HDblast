"""Independent proper-time checks of radial.py and bounds.py. Requires SciPy.

No imports from the main calculation. Trace the first return, then integrate
the wall to age 80. Every upper-envelope sample restores the full cap on a
different ray. Also check the limiting ratio by a regular integral in 1/a.
"""
from math import exp, log, sqrt
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

e, B = 1.8, 9/8
A, h = sqrt(1+e**2), sqrt(B**2-1)
g = 3*A/e-e/A
sigma0 = (A-sqrt(A**2-8/e**2))/(2*e)
end_age = 80.


def first_light():
    gap = quad(lambda r: 1/(1+r*r-8/r**2), e, 2, epsabs=1e-14, epsrel=2e-14)[0]

    def flight(z):
        H = sqrt(h*h-z*z+8*z**4)
        return 1/((B+H)*H)

    return brentq(lambda z: quad(flight,z,.5,epsabs=1e-14,epsrel=2e-14)[0]-gap, .25,.5, xtol=1e-16)


def data(sigma):
    b = A-2*e*sigma
    return b, e**2*(A**2-b*b), 4*e**3*b*b*sigma*(g-8*sigma)


def metric(z, Y, mu):
    S = B+Y*z**4
    H = sqrt(S*S-1-z*z+mu*z**4)
    return H, S+H


def trajectory(age, state, alpha, stop=None):
    def rhs(t, row):
        u,sigma,lna,Y = row[:4]
        b,mu,L = data(sigma)
        z = exp(-lna)
        H,x = metric(z,Y,mu)
        k = z/x
        base = (b*k, -alpha*sigma*(g-8*sigma)*b*k, H, alpha*L*k/(2*x))
        if len(row) == 4:
            return base
        # Inward light path from first receipt until it reaches the source.
        v = row[4]
        return base+(k*(1+v*v-mu*v**4)/2,)

    if stop is not None:
        stop.terminal = True
    sol = solve_ivp(rhs,(age,end_age),state,method='DOP853',dense_output=True,
                    events=stop,max_step=.125,rtol=4e-14,atol=2e-16)
    assert sol.success and (stop is None or sol.status == 1)
    return sol


def read(row):
    u,sigma,lna,Y = row
    _,mu,L = data(sigma)
    z = exp(-lna)
    _,x = metric(z,Y,mu)
    return L*z**5/(2*x*x), Y*z**4


def regularized(row, alpha):
    # Instead of wall age use distance in inverse radius to the first return.
    # Integrate T = integral (1/H-1/h) dz/z with the zero factored out.
    _, sigma, lna, Y0 = row
    z0 = exp(-lna)
    mu0 = data(sigma)[1]

    def rhs(s, fields):
        z = z0-s
        mu,Y,_ = fields
        b = sqrt(A*A-mu/e**2)
        L = 2*e*b*b*(A-b)*(4*b-2*A+1/A)
        H,x = metric(z,Y,mu)
        loss = alpha*L/(x*H)
        dT = z*(1-z*z*(mu+2*B*Y)-z**6*Y*Y)/(H*h*(H+h))
        return -loss,loss/(2*x),dT

    sol = solve_ivp(rhs,(0.,z0),(mu0,Y0,0.),method='DOP853',max_step=.002,
                    atol=2e-16,rtol=4e-14)
    assert sol.success
    mu,Y,T = sol.y[:,-1]
    b = sqrt(A*A-mu/e**2)
    return 2*e*b*b*(A-b)*(4*b-2*A+1/A),Y,T


def run():
    z = first_light()
    launch = trajectory(0.,(0.,sigma0,-log(z),0.,z),1., lambda t,y: y[4]-1/e)
    t0 = launch.t[-1]
    state = launch.y[:4,-1]
    assert abs(state[0]-.504909407025484) < 2e-12
    print("First return, wall age and emitter label", t0, state[0])
    full = trajectory(t0,state,1.)
    off = trajectory(t0,state,0.)
    labels = (.55,.575,.60,.65,.70,.75,.78)
    ages = {u:brentq(lambda t: full.sol(t)[0]-u,t0,12.,xtol=1e-14) for u in labels}
    print("Full u, wall age, restoration u, flux ratio, density ratio")
    prev = (1.,1.)
    for t in (*ages.values(),end_age):
        y1,y2 = full.sol(t),off.sol(t)
        Q1,R1 = read(y1)
        Q2,R2 = read(y2)
        print(*(f"{v:.13g}" for v in (y1[0],t,y2[0],Q2/Q1,R2/R1)))
        assert Q2/Q1 > prev[0] and R2/R1 < prev[1]
        prev = Q2/Q1,R2/R1

    L1,Y1,T1 = regularized(state,1.)
    L2,Y2,T2 = regularized(state,0.)
    r = h*(T1-T2)
    limits = L2/L1*exp(-5*r), Y2/Y1*exp(-4*r)
    print("Limits from regular integrals", *limits)
    assert max(abs(x-y) for x,y in zip(limits,prev,strict=True)) < 2e-11
    assert abs(limits[0]-1.20612454266) < 1e-11

    t = ages[.55]
    reduced = trajectory(t,full.sol(t),.5,lambda t,y: y[0]-.60)
    resumed = trajectory(reduced.t[-1],reduced.y[:,-1],1.)
    print("Half-power example, full u, fractional changes in flux and density")
    for u,expected in ((.575,(-.497533229685,-.021102900028)),
                       (.65,(.016463814596,-.036307595126)),
                       (.70,(.021167886575,-.032805265569))):
        t = ages[u]
        active = t < reduced.t[-1]
        Q,R = read(full.sol(t))
        q,rho = read((reduced if active else resumed).sol(t))
        changes = (.5 if active else 1.)*q/Q-1, rho/R-1
        print(u,*changes)
        assert max(abs(x-y) for x,y in zip(changes,expected,strict=True)) < 2e-11


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run()
