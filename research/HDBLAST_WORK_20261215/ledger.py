"""Check one parent's two work terms by separate frequency and time integrals."""
import argparse
import csv
from functools import cache
from math import ceil, exp, expm1, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial import legendre as lg
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
G, QI, T, MU = 5.1e-7, 20, .31486, .01
P = sqrt(1-4*MU**2)/2
D = expm1(T/2)
L = 2*D/(G*QI)
GAP_T = (MU*exp(T))**2/(np.hypot(P,MU*exp(T))+P)
FIXED = 'LambdaL_pi W B WminusB count log_coeff B_doubling_ratio balance_abs'
TAPERS = ('moving LambdaL_pi W_extra B_extra Delta_extra N_extra work_motion '
          'balance_abs shift_limit motion_linear')


@cache
def gauss(n):
    r,w = roots_legendre(n)
    return (1+r)/2,w/2


def sampling(m,n):
    """Piecewise Legendre interpolation on 5m equal time panels."""
    r,w = gauss(n)
    panels = 5*m
    s = (np.arange(panels)[:,None]+r)/panels
    weights = np.tile(w/panels,panels)
    pol = lg.legvander(2*r-1,n-1)
    inv = pol.T*(2*np.arange(n)+1)[:,None]*w
    A = lg.legint(np.eye(n),lbnd=-1,axis=0)/2
    J = lg.legvander(2*r-1,n)@A@inv/panels
    assert np.max(abs(J.sum(1)-r/panels)) < 1e-15
    return s.ravel(),weights,J


def profile(s):
    """Pulse, time derivatives and spinor factors. Phase from direct quadrature."""
    u = np.minimum(1,5*np.minimum(s,1-s))
    h = u*u*(3-2*u)
    hp = 30*np.sign(.5-s)*u*(1-u)
    mass = MU*(1+D*s)**2
    dm = 2*MU*D*(1+D*s)
    omega = np.hypot(P,mass)
    gap = mass**2/(omega+P)
    op = mass*dm/omega
    b = np.stack([np.sqrt(1+P/omega),np.sqrt(gap/omega)])
    bp = np.array([[-1.],[1.]])*P*op/(2*omega**2*b)
    r,w = gauss(12)
    m = MU*(1+D*r[:,None]*s)**2
    phi = L*s*((m*m/(np.hypot(P,m)+P)).T@w)
    return phi,h,op,h*b,hp*b+h*bp,gap


def taper(y):
    """Value and derivative, with four derivatives continuous at both joins."""
    x = np.clip(2-y,0,1)
    return x**5*(126+x*(-420+x*(540+x*(-315+x*70)))), -630*(x*(1-x))**4


def band(lo,hi,n,nx,moving=None):
    """Integrate frequency x in [lo,hi]. moving=None is a sharp fixed band."""
    s,ws,J = sampling(ceil(hi/40),n)
    phase,h,op,f,fp,gap = profile(s)
    r,w = gauss(nx)
    panels = ceil((hi-lo)/(2*pi))
    dx = (hi-lo)/panels
    x = lo+dx*(np.arange(panels)[:,None]+r).ravel()
    wx = np.tile(w*dx,panels)/(4*pi)
    if moving is not None:
        rho = (1+moving*D*s)**2
        rhop = 2*moving*D*(1+moving*D*s)
    ans = np.zeros(6)
    for start in range(0,len(x),16):
        u = x[start:start+16,None]
        z = np.exp(1j*(phase-s*u))
        if moving is None:
            reg,rp = 1.,0.
        else:
            y = u/(lo*rho)
            reg,grad = taper(y)
            rp = -grad*y*rhop/rho
        for j in range(2):
            integrand = f[j]*z*reg
            full = (integrand*ws).reshape(len(u),-1,n).sum(-1).cumsum(axis=1)
            local = integrand.reshape(-1,n)@J.T
            F = local.reshape(len(u),-1,n)
            F[:,1:,:] += full[:,:-1,None]
            F = F.reshape(len(u),-1)
            end = abs(full[:,-1])**2
            v = (-2/L)*(F*z.conj()).imag
            motion = (v*rp)@(ws*f[j])
            work = (v*reg)@(ws*fp[j])+motion
            drift = (F.real**2+F.imag**2)@(ws*op)
            excess = (u[:,0]/L-GAP_T)*end
            weight = (u[:,0]+2*P*L*j)*wx[start:start+16]
            ans += np.array([work,drift,excess,end,motion,abs(work-drift-excess)])@weight
    if moving is None:
        return ans,ws@(op*h*h)/(2*pi)

    # Asymptotic comparisons for the additional band x >= lo.
    a,b = gauss(32)
    square = taper(1+a)[0]**2
    k = (b/(1+a))@square
    first = (b/(1+a)**2)@square
    area = 1+b@square
    shift = (ws*op*h*h)@(np.log(rho)+k)/(2*pi)
    lin = -lo*(ws*h*h)@rhop*area/(2*pi*L)
    sub = (ws*op*h*h*L*gap*(2+P/(gap+P)))@(1+(first-1)/rho)/(2*pi)
    return ans,shift,lin,sub


def fixed(n,nx):
    acc = np.zeros(6)
    table = []
    last = 0
    for power in range(3,11):
        v,c = band(last,2**power*pi,n,nx)
        last = 2**power*pi
        acc += v
        work,drift,excess,count,_,err = acc
        ratio = v[1]/(c*np.log(2)) if power>3 else 0
        table.append([2**power,work,drift,excess,count,c,ratio,err])
    return np.array(table)


def smooth(n,nx):
    table = []
    tails = []
    for moving in (0,1):
        for ell in (32,64,128,256,512):
            x = pi*ell
            upper = 2*x*(1+moving*D)**2
            ans,shift,lin,sub = band(x,upper,n,nx,moving)
            table.append([moving,ell,*ans,shift,lin])
            tails.append(sub)
    return np.array(table),np.array(tails)


def data(s):
    """Independent phase primitive by the binomial series for the gap."""
    u = np.minimum(1.,np.minimum(s,1-s)*5)
    h = u**2*(3-2*u)
    hp = 30*np.sign(.5-s)*u*(1-u)
    m = MU*(1+D*s)**2
    o = np.hypot(P,m)
    op = m*2*MU*D*(1+D*s)/o
    gap = m*m/(o+P)
    b = np.stack(((o+P)**.5/o**.5,m/(o+P)**.5/o**.5),axis=-1)
    bp = np.array([-1.,1.])*(.5*op*P/o**2)[...,None]/b
    phi = 0.
    c = P*L
    for k in range(1,9):
        c *= (1.5-k)/k*(MU/P)**2
        phi += c*np.expm1((4*k+1)*np.log1p(D*s))/(D*(4*k+1))
    z = np.exp(1j*phi)[...,None]
    f = z*b*h[...,None]
    v = -1j*z*(b*hp[...,None]+h[...,None]*bp)+L*gap[...,None]*f
    return f,v,gap,op,h


def finite(n):
    """Time-domain projection plus the first two cutoff corrections."""
    cuts = [0,.2,.8,1]
    r,w = gauss(n)

    def integrals(r,s,wr,ws):
        A,V,gap,op,_ = data(r)
        C,Z,*_ = data(s)
        dy = wr[:,None]*ws/(r[:,None]-s)

        def proj(a,v,c,z):
            y = a[:,None,:].conj()*z-c.conj()*v[:,None,:]
            return -(dy[:,:,None]*y.imag).sum(1)/(2*pi)

        J00 = proj(A,A,C,C)
        J01 = proj(A,V,C,Z)
        J11 = proj(V,V,Z,Z)
        edge = ((C-A[:,None,:]).conj()*A[:,None,:]).real
        boundary = (dy[:,:,None]*edge).sum(1)/(2*pi)
        return quantities(J00,J01,J11,boundary,gap,op)

    def quantities(j0,j1,j2,bdry,gap,op):
        count = .5*j1.sum(-1)+P*L*j0[:,1]
        delta = .5/L*j2.sum(-1)+P*j1[:,1]-GAP_T*count
        B = (GAP_T-gap)*count+.5*op*bdry.sum(-1)
        return np.array([count.sum(),delta.sum(),B.sum()])

    values = np.zeros(3)
    slope = tail = second = 0.
    for i,(a,b) in enumerate(zip(cuts,cuts[1:])):
        y = a+(b-a)*r
        wy = w*(b-a)
        f,v,gap,op,h = data(y)
        w1 = .5*wy[:,None]
        bdry = w1*abs(f)**2*(np.log(y)+np.euler_gamma)[:,None]/pi
        values += quantities(w1*abs(f)**2,w1*(f.conj()*v).real,w1*abs(v)**2,bdry,gap,op)
        o = P+gap
        slope += wy@(op*h*h)/(2*pi)
        tail += wy@(op*h*h*L*gap*(2+P/o))/(2*pi)
        u = np.minimum(1.,np.minimum(y,1-y)*5)
        hp = 30*np.sign(.5-y)*u*(1-u)
        hpp = np.where(u<1,150*(1-2*u),0)
        spin = (P*op/o)**2/(2*gap*(o+P))
        coeff = 2*hp**2-4*h*hpp+h*h*(3*spin+(6+4*P/o)*(L*gap)**2)
        second += wy@(op*coeff)/(4*pi)
        for j in range(i+1):
            left = cuts[j]
            if j+1==i:
                # Adjacent panels share a corner. Split the rectangle into
                # triangles and absorb the small denominator with the Jacobian.
                t = r[:,None]
                ww = (t*w[:,None]*w*(b-a)*(a-left)).ravel()
                for u,v in [(t+0*r,t*r),(t*r,t+0*r)]:
                    yy = a+(b-a)*u.ravel()
                    ss = a-(a-left)*v.ravel()[:,None]
                    values += integrals(yy,ss,ww,1.)
            else:
                width = (y[:,None] if i==j else cuts[j+1])-left
                values += integrals(y,left+r*width,wy,w*width)
    return np.r_[values,slope,tail,second]


def relative(low,high):
    nz = high!=0
    assert np.all(low[~nz]==0)
    return np.max(abs(low[nz]/high[nz]-1))


def tests():
    low = fixed(14,7)
    main = fixed(18,10)
    fixed_error = relative(low[:,:-1],main[:,:-1])
    assert fixed_error<1e-7 and max(main[:,-1])<1e-10
    assert main[0,3]<0 and main[-1,3]>0 and abs(main[-1,6]-1)<.01
    old,ref = finite(24),finite(48)
    N,delta,B,c,d1,d2 = ref
    print('N, delta, B*, C, D, E',list(map(float,ref)))
    print('Relative changes, fixed and time projection',fixed_error,relative(old,ref))
    np.testing.assert_allclose(old,ref,rtol=1e-9,atol=0)
    np.testing.assert_allclose(main[:,5],c,rtol=1e-12,atol=0)
    x = main[:,0]*pi
    rem = main[:,2]-c*np.log(x)-B
    r1 = -rem*x/d1
    r2 = -2*(rem+d1/x)*x*x/d2
    print('Last fixed cutoff, tail ratios',r1[-1],r2[-1])
    assert abs(main[-1,3]/delta-1)<3e-7 and abs(main[-1,4]/N-1)<1e-9
    assert abs(r1[-1]-1)<.01 and abs(r2[-1]-1)<.01
    print('After two corrections',rem[-2:]+d1/x[-2:]+d2/(2*x[-2:]**2))

    coarse,_ = smooth(16,6)
    fine,sub = smooth(20,9)
    error = relative(coarse[:,2:7],fine[:,2:7])
    print('Relative change for taper integrals',error)
    assert error<1e-5 and max(fine[:,7])<1e-10
    for i in (4,9):
        moving,ell,work,drift,excess,count,motion,err,shift,linear = fine[i]
        ratio = (drift-shift)*ell*pi/sub[i]
        print('Taper',moving,'shift and 1/X ratios',drift/shift,ratio)
        assert abs(drift/shift-1)<.01 and abs(ratio-1)<.02
        assert abs(excess)<3e-11 and count<5e-10
        if moving:
            print('Taper derivative constant ratio',-(motion-linear)/c)
            assert abs((motion-linear)/c+1)<.005
        else:
            assert motion==linear==0
    return main,fine


def compare(name,header,values,write,errcol):
    path = HERE/name
    if write:
        with path.open('w',newline='') as f:
            writer = csv.writer(f,lineterminator='\n')
            writer.writerow(header.split())
            writer.writerows([[format(x,'.14g') for x in row] for row in values])
    with path.open() as f:
        reader = csv.reader(f)
        assert next(reader)==header.split()
        saved = np.array(list(reader),dtype=float)
    assert saved.shape==values.shape
    assert np.all((saved[:,errcol]>=0)&(saved[:,errcol]<1e-10))
    # Residual norms near roundoff can vary by platform.
    np.testing.assert_allclose(np.delete(saved,errcol,axis=1),
                               np.delete(values,errcol,axis=1),rtol=1e-7,atol=0)
    print('Checked',len(values),name)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    sharp,extra = tests()
    compare('ledger.csv',FIXED,sharp,args.write,7)
    compare('moving.csv',TAPERS,extra,args.write,7)
