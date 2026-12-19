"""Receiver response to the source after the first echo, by null curvature transport."""
from pathlib import Path
from types import SimpleNamespace
import runpy
import numpy as np
from numpy.polynomial import legendre as lg

if not __debug__:
    raise RuntimeError("Enable assertions")

PRIOR = Path(__file__).resolve().parent.parent / 'HDBLAST_FIRST_ECHO_20261219'
echo = SimpleNamespace(**runpy.run_path(str(PRIOR/'curvature.py')))
weyl = SimpleNamespace(**echo.weyl)
e, A, c, a, d, RET = echo.e, echo.A, echo.c, echo.a, echo.d, echo.RET
lobatto, project, source, diag = echo.lobatto, echo.project, echo.source, echo.diag
A0, B0 = weyl.A0, weyl.B0


def mimic(times, ell, target):
    """An emitter with zero incoming difference and prescribed proper power."""
    n = len(times)
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    t, s = times[:,None], times[None,:]
    _, Q = lobatto(n, times[-1]-RET)
    Sig, j, B, Bt, mu = source(t)

    def radial(f):
        p = f@Q.T
        return p-diag(p)

    R = np.full((n,n),e)
    J = B.T/2+0*t
    for _ in range(50):
        rr = -Q@((1+R**2-mu/R**2)/(2*B))
        jj = -Q@((R+mu/R**3)*J/B)
        R, J = e+rr-diag(rr).T, B.T/2+jj-diag(jj).T
    b, bl = B/R, -(1+R**2-mu/R**2)/(R*B)
    eta, mass = 2*(Bt+R+mu/R**3)/B, mu/R**4
    r = np.tan(np.arctan(e)+(t-s)/(2*A))
    f = np.hypot(r,1.)
    h, ar, cr, Dm = f/(2*A), r/f, f/r, (L-3)/r**2
    layer = np.zeros((n,5))
    wc, vc, yc, wg, vg, yg, sg = np.zeros((7,n,n))
    for _ in range(120):
        q, theta, kap, bk, E = layer.T[:,:,None]
        M = (2*D*diag(yc)-E)/(3*c)
        P = M-diag(vc)/2
        K = -(kap+1.5*M)/D
        Z = -(theta+3*c*bk-1.5*P)/D
        F = target[:,None]/Sig-(j-8*Sig)*(q-j*(Q@q)/2)
        rhs = np.hstack([-2*theta+(8*Sig+j/2)*q-F,
                         lam*q/2+(3*c+a)*kap-3*c*F+E, -lam*bk-d*theta,
                         F-kap-d*q/2+M, -lam*P])
        new = (Q@rhs,
               diag(wg)-Sig*(18*K+24*Z)+radial(h*((2*ar-cr/2)*wc-1.5*cr*yc-.75*vc)),
               Q@(h*((ar-4*cr)*vc+4*Dm*wc/3)),
               Q@(h*(vc/4-cr*(yc-wc)/2)),
               Q@((eta+bl/4)*wg-.75*b*yg-.375*vg+3*mass*sg),
               diag(vc)+8*Sig*(bk+q)+radial(J/B*(4*(L-3)*wg/(3*R**2)-4*b*vg)),
               diag(yc)+2*Sig*K+radial(J/B*(vg/4-(b*yg+bl*wg)/2-2*mass*sg)),
               K+Z-radial(J/B*wg))
        old = layer,wc,vc,yc,wg,vg,yg,sg
        err = max(np.max(abs(i-k)) for i,k in zip(old,new))
        if err < 2e-24:
            break
        layer,wc,vc,yc,wg,vg,yg,sg = new
    assert err < 1e-20
    traces = dict(q=q, theta=theta, kappa=kap, bk=bk, F=F, E=E,
                  M=M, P=P, K=K, Z=Z, Wgap=diag(wg), Wcore=diag(wc))
    return {k:v.ravel() for k,v in traces.items()}


def surface(t, fields, ell):
    """Convert the emitter fields to outward radial initial conditions."""
    D = (ell*(ell+2)-3)/e**2
    q, theta, kap, bk, F, E, M, P, K, Z, wc = (
        fields[k] for k in ('q','theta','kappa','bk','F','E','M','P','K','Z','Wcore'))
    Sigma, j, B, Bt, mu = source(t)
    zc = wc-6*(weyl.deriv(t,M)-d*P)/D
    db = (theta+kap)/3-2*Sigma*q+B*q/(2*e)
    dbl = (theta-kap)/3+2*Sigma*q+B*q/(2*e)
    return np.column_stack((K+Z, 2*(M-P)+8*Sigma*(bk+q),
                            (E+3*c*M)/(2*D)+2*Sigma*K, q/2-bk,
                            (c*kap-E/2)/D, db, dbl, zc+Sigma*(18*K-24*Z),
                            q, F, db, fields['Wgap']))


def mesh(n, end):
    """Composite Legendre Lobatto primitive and blockwise derivative.

    Adjacent panels retain both copies of the shared endpoint. This permits
    one-sided derivatives at the start of the late response.
    """
    edges = [0.,.11,.22,.39,RET]+[z for z in (.59,.65,.70,.73) if z<end]+[end]
    nt = n*(len(edges)-1)
    t = np.zeros(nt)
    Q = np.zeros((nt,nt))
    D = np.zeros((nt,nt))
    lgl, integ = lobatto(n,1.)
    basis = lg.legvander(2*lgl-1,n-1)
    deriv = np.column_stack([lg.Legendre.basis(k).deriv()(2*lgl-1) for k in range(n)])
    for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
        p = slice(n*i,n*(i+1))
        t[p] = lo+(hi-lo)*lgl
        t[n*i], t[n*i+n-1] = lo, hi
        Q[p,p] = integ*(hi-lo)
        Q[n*(i+1):,p] = integ[-1]*(hi-lo)
        D[p,p] = np.linalg.solve(basis.T,deriv.T).T*2/(hi-lo)
    return t[:,None], Q, D


def solve(n=21,ell=2,rate=1.,gamma=None,end=.75):
    """Return physical, physical minus compensated, and two residual tables.

    Both profiles include identical background data t,tau,r,R,om,J.
    The small profile evolves separately, never by numerical subtraction.
    """
    if not RET < end <= .75 or n < 13 or ell < 2 or int(ell) != ell or not 0 < rate <= 5:
        raise ValueError('Require RET < end <= .75, n>=13, integer ell>=2, 0<rate<=5.')
    if gamma is not None and (ell != 2 or gamma < 0 or not np.isfinite(gamma)):
        raise ValueError('Gas requires ell=2 and nonnegative finite Gamma.')
    L = ell*(ell+2)
    t, Q, Dt = mesh(n,end)
    Sig, j, B, Bt, mu = source(t)
    nt, split = len(t), np.searchsorted(t[:,0], RET, side="right")-1
    panel = np.arange(nt)//n
    mask = panel[:,None] >= panel[None,:]

    ia = np.full_like(t,1/A0)
    U = np.zeros_like(t)
    for _ in range(80):
        Rr = U*ia**4
        H = np.sqrt((B0+Rr)**2-1-ia**2+mu*ia**4)
        X = H+B0+Rr
        ia, U = 1/A0-Q@(X*H/B), Q@(e**2*B*Bt/X)
    aw, om = 1/ia, B*ia/X
    Jw = Sig*j*(e*ia)**3*om**2
    Xdot = ia**2-2*mu*ia**4-4*Rr*X
    Jdot = Jw*(om*(8*Sig-j+2*Bt/B)-5*H-2*Xdot/X)
    tau = Q@(1/om)

    # The first index is the outgoing emission label. At fixed second
    # index integrate in that label from the receiver on the diagonal.
    # The upper part of each diagonal block is a quadrature extension.
    def back(z):
        p = Q@z
        return np.where(mask,p-diag(p).T,0.)

    ir = ia.T+0*t
    for _ in range(50):
        ir = ia.T+back((1+ir**2-mu*ir**4)/(2*B))
    R = 1/ir
    b, bl = B/R, -(1+R**2-mu/R**2)/(B*R)
    mass = mu*ir**4
    rho = Sig*j*(e/R)**3
    Ji = -(ia*H/om+(1+ia**2-mu*ia**4)/(2*B)).T*np.exp(back((ir-2*mu*ir**3)/B))
    J = -Ji*R**2
    fac = (B/B.T)**2*(R/aw.T)**.5*(diag(J).T/J)**2
    assert R.min() > 0 and J.min() > 0

    # Early radial data from the first inward ray, then late from the
    # emitter. s(t) is the label on that moving radial lower boundary.
    early, ray, drive = weyl.inner(37,ell,rate)
    te = t[:split,0]
    rows = project(early,te)@np.column_stack([v[:,-1] for v in ray]+[v[:,0] for v in drive])
    assert max(abs(rows[:,0]-R[:split,0])) < 1e-11
    u, base, dx, s, _, _ = echo.solve(31,ell,rate,gamma,end)
    interp = project(u,t[split:,0])
    late = interp@surface(u,{k:base[k]+dx[k] for k in base},ell)
    correction = interp@surface(u,mimic(u,ell,dx['proper']),ell)
    full = np.vstack((np.column_stack((rows[:,1:],np.zeros(split))),late))
    diff = np.vstack((np.zeros((split,12)),correction))
    foot = interp@s
    assert foot[-1] < t[n-1,0]
    take = project(t[:n,0],foot)
    def left(field):
        return np.sum(take*field[split:,:n],axis=1,keepdims=True)
    assert np.max(abs(left(R)-e)) < 2e-10
    r0 = R[:, :1].copy()
    r0[split:] = e

    # At fixed first index integrate outwards. At late times subtract
    # the primitive interpolated at the moving source endpoint.
    def radial(v):
        res = (v*J/B)@Q.T
        res[split:] -= left(res)
        return np.where(mask,res,0.)

    if gamma is not None:
        factor = (2*H+gamma-8*Rr/5)/om
        relax = np.linalg.solve(np.eye(nt)+Q*factor.T,Q)

    def evolve(data, small):
        sig0, vg0, yg0, zeta0, psi0, db0, dbl0, z0, qe, Fe, dbe, wg0 = data.T[:,:,None]
        wg = np.zeros_like(R)
        Pa, dr, Pi = np.zeros((3,nt,1))
        for _ in range(200):
            shear = sig0-radial(wg)
            vg = (r0/R)**4*vg0+radial(R**2*4*(L-3)*wg/3)/R**4
            yg = (np.sqrt(r0)*yg0+
                  radial(np.sqrt(R)*(vg/4-bl*wg/2-2*mass*shear)))/np.sqrt(R)
            zeta, psi, db, dbl, z, beta = weyl.opposite(
                L,R,b,bl,mass,rho,shear,vg,yg,radial,r0,(zeta0,psi0,db0,dbl0,z0))
            sw = diag(shear)/om-Pi
            displacement = ((sw-Pi)/om-diag(beta))/2
            alpha = Pa-diag(zeta)+diag(b)*displacement
            dH = X*Pa-diag(vg)/(4*om)-(L-3)*ia**2*(sw+Pi)/3-dr
            darea = 3*(e/B*dbe*(1-e/aw)+diag(b)*displacement)
            dJ = Jw*((Fe-8*Sig*qe)/j-darea-2*alpha)
            newpa = Q@((-3*H*Pa-4*Rr*alpha-dr+2*(L-3)*ia**2*Pi/3)/om)
            newdr = Q@((alpha*(2*Jw-4*H*Rr)+2*dJ-4*H*dr-4*Rr*dH+L*ia**2*Pa/3)/om)
            if gamma is not None:
                Pidot = -2*(Pa+4*Rr*sw)/5-(2*H+gamma)*Pi
                newpi = relax@(-2*(Pa+4*Rr*diag(shear)/om)/(5*om))
            else:
                Pidot, newpi = Pi, Pi
            wwall = om**4*diag(z)-4*om**2*(Pa+4*Rr*sw+Pidot-H*Pi)
            newwg = np.where(mask,fac*(wwall.T+back((-.75*b*yg-.375*vg+3*mass*shear)/fac)),0.)
            err = max(np.max(abs(wg-newwg)), np.max(abs(Pa-newpa)),
                      np.max(abs(dr-newdr)), np.max(abs(Pi-newpi)))
            if err < (1e-24 if small else 2e-14):
                break
            Pa, dr, wg, Pi = newpa,newdr,newwg,newpi
        assert err < (1e-20 if small else 1e-11), err
        ywall = diag(yg)
        plus, minus = wwall/om**2, om**2*diag(z)
        E4 = (plus+minus+6*ywall)/8+2*Rr*Pi
        psiwall = H*sw-ywall-(B0+Rr)*Pi
        clock = Q@(alpha/om)
        Pgeo = psiwall-H*clock
        Sgeo = sw-clock
        hgeo = Q@(Sgeo*ia**2/om)
        dgeo = dr-clock*(2*Jw-4*H*Rr)
        Jgeo = dJ-clock*Jdot
        # Fractional perturbation of the received power. The emitting
        # age, ray area and frequency terms use only optical variables.
        C = -Q@qe/2
        source_term = ((j-8*Sig)*(qe+j*C)+Fe)/j
        sample = (8*Sig-j)*(C-om*clock)
        beam = -darea+3*H*clock
        redshift = -qe-2*alpha+2*(H+Xdot/X-om*Bt/B)*clock
        fraction = Jgeo/Jw
        R3geo = 4*(L-3)*ia**2*Pgeo
        R4geo = -24*Rr*dgeo-12*Jgeo
        # Unused optical, constraint, derivative and boundary tests.
        # In particular the incoming field at the source was not imposed.
        tests = {
            'shear': om*(Dt@sw)-(alpha-(plus+ywall)/2-Pa-4*Rr*sw-Pidot
                                 +H*Pi+(B0-3*Rr)*Pi),
            'psi': om*(Dt@psiwall)-(dH+H*alpha+L*ia**2*sw/3),
            'tide': E4-(-om*(Dt@Sgeo)-Pgeo+H*Sgeo)/2,
            'identity': np.where(mask,vg+4*(db+(L-3)/R**2*shear/3-b*zeta),0.),
            'normal': diag(wg)-wwall,
            'wall': psiwall-diag(psi)-diag(b)*displacement,
            'split': fraction-source_term-sample-beam-redshift,
            'stress': om*(Dt@Pi)-Pidot,
            'emitter': left(wg)-wg0[split:],
            'residual': err}
        traces = dict(t=t,tau=tau,r=aw,R=Rr,om=om,T=clock,alpha=alpha,
                      D=displacement,P=psiwall,M=Pa,delta=dr,S=sw,Pi=Pi,
                      Wgap=wwall,w=plus,z=minus,y=ywall,Weyl=E4,J=Jw,dJ=dJ,
                      source=source_term,sample=sample,beam=beam,redshift=redshift,
                      fraction=fraction,flux=2*Jgeo,Mgeo=Pa+4*Rr*clock,
                      Pgeo=Pgeo,hgeo=hgeo,dgeo=dgeo,Jgeo=Jgeo,R3geo=R3geo,R4geo=R4geo)
        return {k:x.ravel() for k,x in traces.items()}, {k:np.max(abs(v)) for k,v in tests.items()}

    p, rp = evolve(full,False)
    m, rm = evolve(diff,True)
    return p,m,(rp,rm)


def event(profile, n, key, panel, derivative=False):
    """Find a bracketed zero of a polynomial or its derivative in one panel."""
    p = slice(n*panel, n*(panel+1))
    t = profile['t'][p]

    def poly(k):
        return lg.Legendre.fit(t, profile[k][p], n-1)

    f = poly(key)
    if derivative:
        f = f.deriv()
    lo, hi = t[0], t[-1]
    assert f(lo)*f(hi) < 0
    for _ in range(54):
        mid = (lo+hi)/2
        if f(mid)*f(lo) > 0:
            lo = mid
        else:
            hi = mid
    root = (lo+hi)/2
    return root, poly('r')(root), poly('tau')(root), poly(key)(root)


def check_case(ell, rate, gamma):
    """Check all panels on two independent receiver resolutions."""
    n0, n1 = 17, 23
    p0, x0, r0 = solve(n0, ell, rate, gamma)
    p1, x1, r1 = solve(n1, ell, rate, gamma)
    interp = project(p1['t'][:n1],p0['t'][:n0])
    print('ell',ell,'rate',rate,'Gamma',gamma)
    for idx, (lo, hi) in enumerate(((p0,p1),(x0,x1))):
        def error(k):
            converted = hi[k].reshape(-1,n1)@interp.T
            return np.max(abs(converted-lo[k].reshape(-1,n0)))
        keys = set(hi)-{'t','tau','r','R','om','J'}
        grid = max(error(k) for k in keys)
        residual = max(max(r0[idx].values()),max(r1[idx].values()))
        print(('physical','difference')[idx], 'grid %.3g residual %.3g' % (grid,residual))
        if idx == 0:
            assert max(grid,residual) < 1e-8
        else:
            assert max(grid,residual) < 1e-16
            assert error('Weyl') < 1e-18 and error('flux') < 1e-20
            assert max(abs(hi['Weyl'][:4*n1])) == 0.
            assert hi['Weyl'][-n1] < 0 < hi['Weyl'][-1]
            assert min(hi['flux'][-n1:]) > 0.
    # Compare the estimated crossing locations on the two resolutions.
    lo = event(x0,n0,'Weyl',8)
    hi = event(x1,n1,'Weyl',8)
    assert abs(lo[0]-hi[0]) < 1e-8
    print('difference tide zero u %.11g r %.10g tau %.10g' % hi[:3])
    if (ell,rate,gamma) == (2,1.,None):
        early = event(p1,n1,'fraction',2)
        spatial = event(x1,n1,'R3geo',7)
        assert abs(early[0]-.22911313393) < 1e-8
        assert abs(spatial[0]-.72529353) < 1e-7
        assert abs(hi[0]-.733509478) < 1e-8
        assert abs(event(p0,n0,'flux',2)[0]-early[0]) < 1e-8
        print('physical flux zero u %.12g r %.10g tau %.10g' % early[:3])
        print('difference spatial zero u %.10g r %.9g tau %.9g' % spatial[:3])
        for i in (-n1,-1):
            print('u %.5g' % p1['t'][i])
            for k in ('Weyl','w','z','y','flux','dgeo','R3geo','R4geo'):
                print('  %s full %.11g change %.11g' % (k,p1[k][i],x1[k][i]))


if __name__ == '__main__':
    for degree in (2,4):
        for speed in (.25,1.,4.):
            check_case(degree,speed,None)
    for damping in (0.,3.,100.):
        check_case(2,1.,damping)
