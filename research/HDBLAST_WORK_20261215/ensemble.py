"""Common comoving subtraction scale for a continuous birth ensemble."""
import argparse
import csv
from functools import cache
from math import exp, expm1, log, log1p, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
MU, GQ = .01, 5.1e-7*20
P0 = sqrt(1-4*MU**2)/2
TIMES = (.31486,.0258997,.00253203,.000252628)
CLOCKS = ('conformal','proper')
DURATIONS = (25.,6400.)


@cache
def grid(n):
    x, w = roots_legendre(n)
    return (1+x)/2, w/2


def edges(lifetime, tau):
    if lifetime <= tau:
        return np.array([0.,1.])
    width = tau/lifetime
    left = [0.,min(width,1-width)]
    while left[-1] < .2:
        left.append(min(.5,3*left[-1]))
    if left[-1] < .5:
        left.append(.5)
    return np.array(left+[1-z for z in left[-2::-1]])


def integral(T, span, clock, tau, n):
    # A parent with y = exp(v/2) in [u,U] over its lifetime.
    U = exp(T/2)
    u = U-span
    P = P0*u*u
    L = 2*span/GQ
    proper = clock == 'proper'
    life = L*(U**2+u*U+u**2)/3 if proper else L
    cuts = edges(life,tau)
    if proper:
        # Invert proper time to the conformal time fraction.
        y = np.cbrt(u**3 + cuts*span*(U**2+u*U+u**2))
        cuts = cuts*(U**2+u*U+u**2)/(y*y+u*y+u*u)
        cuts[-1] = 1.
    last_mass = MU*U**2
    last = np.hypot(P,last_mass)
    last_gap = last_mass**2/(last+P)

    def sample(r):
        y = u+span*r
        if proper:
            start = L*r*(y*y+u*y+u*u)/3
            finish = L*(1-r)*(y*y+U*y+U*U)/3
            jac = L*y*y
        else:
            start, finish, jac = L*r, L*(1-r), L
        a, b = np.minimum(start/tau,1.), np.minimum(finish/tau,1.)
        on, off = a*a*(3-2*a), b*b*(3-2*b)
        h = on*off
        hp = 6*jac/tau*(a*(1-a)*off-b*(1-b)*on)
        mass = MU*y*y
        om = np.hypot(P,mass)
        gap = mass**2/(om+P)
        op = 2*MU*span*y*mass/om
        rest = MU**2*span*(1-r)*(U+y)*(U*U+y*y)/(last+om)
        spin = np.stack((np.sqrt((om+P)/om),mass/np.sqrt((om+P)*om)),axis=-1)
        sp = np.array([-1.,1.])*(.5*P*op/om**2)[...,None]/spin
        # Integrate the rationalized phase gap with a binomial expansion.
        phi = 0.
        coeff = P*L*u
        x = np.log1p(span*r/u)
        for j in range(1,8):
            coeff *= (1.5-j)/j*(MU/P0)**2
            phi += coeff*np.expm1((4*j+1)*x)/(span*(4*j+1))
        wave = np.exp(1j*phi)[...,None]
        f = wave*spin*h[...,None]
        v = (L*gap)[...,None]*f-1j*wave*(spin*hp[...,None]+sp*h[...,None])
        return f,v,op,rest,h

    # The triangular projection weights are indexed by the later time r.
    x,w = grid(n)
    idx = np.repeat(np.arange(len(cuts)-1),n)
    left, width = cuts[idx], np.diff(cuts)[idx]
    r = left+width*np.tile(x*x*(3-2*x), len(cuts)-1)
    wr = width*np.tile(w*6*x*(1-x),len(cuts)-1)
    A,D,op,rest,h = sample(r)
    # Strictly earlier panels. Endpoint grading resolves corner kernels.
    kernel = np.zeros((len(r),len(r)))
    np.divide(wr[None,:],r[:,None]-r[None,:],out=kernel,where=idx[:,None]>idx[None,:])
    F = kernel@np.column_stack((A,D,np.ones(len(r))))
    C,E,H = F[:,:2],F[:,2:4],F[:,4,None].real
    # Same panel. Integrate from the left edge to r, including the Jacobian.
    s = left[:,None]+(r-left)[:,None]*x
    f,v,*_ = sample(s)
    sc = w/(1-x)
    C = C+np.einsum('ijh,j->ih',f,sc)
    E = E+np.einsum('ijh,j->ih',v,sc)
    H = H+sum(sc)
    def proj(a,b,c,d):
        return .5*(a.conj()*b).real-(a.conj()*d-c.conj()*b).imag/(2*pi)
    j0 = proj(A,A,C,C)
    j1 = proj(A,D,C,E)
    j2 = proj(D,D,E,E)
    bd = (A.conj()*(C+(np.log(r)[:,None]+np.euler_gamma-H)*A)).real.sum(axis=1)/(4*pi)
    count = .5*j1.sum(axis=1)+P*L*j0[:,1]
    shifted = .5*j2.sum(axis=1)/L+P*j1[:,1]
    N = wr@count
    ref = last*N
    delta = wr@(shifted-last_gap*count)
    B = wr@(rest*count+op*bd)
    slope = wr@(op*h*h)/(2*pi)
    return np.array([N,ref,delta,B,slope,slope*log(L)])


def population(T,clock,tau,n,m):
    proper = clock=='proper'
    d = expm1(T/2)
    U = 1+d
    length = 2*expm1(1.5*T)/(3*GQ) if proper else 2*d/GQ
    cuts = [0.,min(length,tau)]
    while cuts[-1] < length:
        cuts.append(min(length,2*cuts[-1]))
    x,w = grid(m)
    result = np.zeros(6)
    norm = 0.
    for i,j in zip(cuts,cuts[1:]):
        for age,wa in zip(i+(j-i)*x,(j-i)*w):
            if proper:
                span = -U*expm1(log1p(-1.5*GQ*age/U**3)/3)
            else:
                span = GQ*age/2
            density = 3*GQ*(U-span)**(3 if proper else 5)/expm1(3*T)
            norm += wa*density
            result += wa*density*integral(T,span,clock,tau,n)
    assert abs(norm-1)<1e-12
    return result


def spectral(cutoff, m, degree):
    # Independent check for the shortest proper-time case with tau=25.
    # For every age the rise and fall overlap completely, so no interior joins.
    from scipy.special import spherical_jn
    from numpy.polynomial.legendre import legvander
    T = TIMES[-1]
    tau = DURATIONS[0]
    assert 2*expm1(1.5*T)/(3*GQ) < tau
    births, masses = grid(m)
    orders = np.arange(degree+1)
    s,ws = grid(degree+4)
    interp = legvander(2*s-1,degree)*((2*orders+1)*(-1j)**orders)
    phase_nodes, weights = grid(8)
    total = np.zeros(4)
    for z,wz in zip(T*births,T*masses):
        u = exp(z/2)
        a = u*expm1((T-z)/2)
        L = 2*a/GQ
        P = P0*u**2
        X = L*cutoff
        n = int(.35*X)+28
        x,wx = grid(n)
        x,wx = x*X,wx*X/(4*pi)
        r,wr = grid(n)
        r = np.r_[r,1.]
        def shape(y):
            b = u+a*y
            proper = L*y*(u**2+u*b+b**2)/3
            back = L*(1-y)*(b*b+b*(u+a)+(u+a)**2)/3
            b0,b1 = proper/tau,back/tau
            on,off = (3-2*b0)*b0**2,(3-2*b1)*b1**2
            H = on*off
            Hp = 6*L*b*b/tau*(b0*(1-b0)*off-b1*(1-b1)*on)
            mass = MU*b*b
            omega = np.hypot(P,mass)
            drift = 2*mass*MU*b*a/omega
            gap = mass*mass/(omega+P)
            spin = np.stack((np.sqrt(1+P/omega),np.sqrt(gap/omega)),axis=-1)
            sp = (drift*P/(2*omega**2))[...,None]*np.array([-1,1])/spin
            m2 = MU**2*(u+a*y[...,None]*phase_nodes)**4
            phi = L*y*(m2/(np.sqrt(P*P+m2)+P)@weights)
            return (H[...,None]*spin,
                    Hp[...,None]*spin+H[...,None]*sp,phi,drift,gap)
        h,_,phi,_,_ = shape(r[:,None]*s)
        # Expand on [0,r] in P_l(2t/r-1), then Fourier transform each term.
        coeff = np.einsum('rsh,rs,sl->rlh', h,ws*np.exp(1j*phi),interp)
        arg = .5*np.outer(r,x)
        transforms = spherical_jn(orders,arg[:,:,None])
        amp = np.einsum('rxl,rlh->rxh',transforms,coeff)
        amp *= (r[:,None]*np.exp(-1j*arg))[:,:,None]
        _,fp,phase,drift,d = shape(r)
        density = (x[:,None]+np.array([0.,2*P*L]))*wx[:,None]
        count = (abs(amp)**2*density).sum(axis=2)
        N = count[-1].sum()
        delta = count[-1]@(x/L-d[-1])
        B = (wr*drift[:-1])@count[:-1].sum(axis=1)
        phase_factor = np.exp(1j*(2*arg-phase[:,None]))
        W = -2/L*wr@((amp*phase_factor[:,:,None]).imag *
                       density[None,:,:]*fp[:,None,:]).sum(axis=(1,2))[:-1]
        total += 3*wz*exp(3*z)/expm1(3*T)*np.array([N,delta,B,W])
    return total


def overlap(T, clock, tau):
    # Integrate the normalized density where both ramps coexist.
    power = 3 if clock=='proper' else 1
    fraction = min(-expm1(-power*T/2), power*GQ*tau*exp(-power*T/2))
    return min(1.,expm1((6/power)*log1p(-fraction))/expm1(-3*T))


def check_spectrum(N, delta, B1, slope):
    # Integrate each work term independently with a common sigma cutoff.
    prev = np.full(3,np.inf)
    for cutoff in (4,8,16):
        low = spectral(cutoff,18,10)
        high = spectral(cutoff,9*cutoff+14,14)
        assert max(abs(low/high-1)) < 2e-6
        n,d,b,w = high
        err = abs(np.array([n/N,d/delta,(b-slope*log(cutoff))/B1])-1)
        residual = abs(w-b-d)
        print(f"cutoff {cutoff:2d}  relative differences in N, excess, B1 {err}  "
              f"|W-B-excess| {residual:.3g}")
        assert residual < 1e-11*abs(w)
        assert np.all(err < prev)
        prev = err
    assert np.all(prev < [1.1e-8,1.1e-6,3.1e-5])


def check_short_time():
    # Analytic short-horizon limit, including cases far below 1e-22.
    for tau in DURATIONS:
        for clock in CLOCKS:
            prev = np.full(4,np.inf)
            for L in [.001,.0001,.00001]:
                T = 2*log1p(GQ*L/2)
                N,_,D,_,C,Q = population(T,clock,tau,24,18)
                scale = (L/tau)**8
                theory = np.array([scale/(16*pi),27*scale/(280*L),
                    9*GQ*MU**2*L*scale/(700*pi),L*exp(-.1)])
                err = abs(np.array([N,D,C,exp(Q/C)])/theory-1)
                assert np.all(err < .11*prev)
                prev = err
            assert max(prev) < 5e-7
            print(f"Short-time check   {clock:10s} {tau:4g}   {max(prev):.3g}")


def compute():
    # Regression for the single birth at z=0 with conformal ramps L/5.
    T = TIMES[0]
    span = expm1(T/2)
    single = integral(T,span,'conformal',2*span/(5*GQ),54)
    np.testing.assert_allclose(single[[0,2,3,4]],
        [6.973065631,1.56497603118193e-5,.0002800039158405,.00001042148605674],
        rtol=2e-8,atol=0)
    rows = []
    drift = np.zeros(2)
    for T in TIMES:
        for tau in DURATIONS:
            for clock in CLOCKS:
                a,b,c = (population(T,clock,tau,n,m)
                         for n,m in [(18,12),(26,18),(36,24)])
                drift = np.maximum(drift,[max(abs(a/b-1)),max(abs(b/c-1))])
                N,ref,delta,Bstar,slope,logterm = c
                L_eff = exp(logterm/slope)
                assert slope > 0 and 0 < L_eff < 2*expm1(T/2)/GQ
                B1 = Bstar+logterm
                B2 = B1+slope*log(2)
                W1,W2 = B1+delta,B2+delta
                assert abs((W2-W1)-slope*log(2)) < 1e-14*max(abs(W2),abs(W1))
                if (T,tau,clock)==(TIMES[-1],DURATIONS[0],'proper'):
                    check_spectrum(N,delta,B1,slope)
                rows.append(dict(T=T,clock=clock,tau=tau,overlap=overlap(T,clock,tau),
                    N=N,reference=ref,pair=ref+delta,excess=delta,ratio=1+delta/ref,
                    B_age=Bstar,C=slope,C_log_L=logterm,L_eff=L_eff,
                    B1=B1,W1=W1,B2=B2,W2=W2))
    print("Max relative changes in six raw integrals",drift)
    assert np.all(drift < [9e-8,6e-9])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help="regenerate ensemble.csv")
    args = parser.parse_args()
    check_short_time()
    rows = compute()
    path = HERE/'ensemble.csv'
    if args.write:
        with path.open('w',newline='') as f:
            out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            out.writeheader()
            for row in rows:
                out.writerow({k:v if k=='clock' else format(v,'.13g') for k,v in row.items()})
    with path.open(newline='') as f:
        for actual,expected in zip(rows,csv.DictReader(f),strict=True):
            assert actual.keys()==expected.keys()
            assert actual['clock']==expected['clock']
            cols = [k for k in actual if k!='clock']
            np.testing.assert_allclose([actual[k] for k in cols],
                [float(expected[k]) for k in cols],rtol=1e-8,atol=0)
    print(f"Verified {len(rows)} ensembles")


if __name__=='__main__':
    main()
