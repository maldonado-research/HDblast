"""Classical field and line energy before the GR handoff. See seedcost.md."""
from math import exp, floor, isclose, pi, sqrt
from history import History, hubble, MPL, HC
from power import kernel


class AtJoin(History):
    """Allow the initial k/(aH) to equal the value at t=0 exactly."""
    def clock(self, logk, x):
        z, u, w, A = self.state(0.)
        if isclose(x, exp(logk-A)/hubble(z,u,w), rel_tol=5e-13):
            return 0.
        return super().clock(logk,x)


def envelope(n, Hminus, index):
    """Upper bound on the log of the gain in the conformal energy."""
    x=1.4e4
    b2=95**2*(x*x+.01)**(-.2)/(1+(x/69)**2)**2
    assert b2<1e-5 and .03**2+4.4e6*.17*b2/x < .00091
    assert .014*(2+.014)<.17**2
    kappa=index/4.71
    I=exp(n)*(3*.17-Hminus+.01001+.00091*60)
    I+=2*60/(4.69**2*.97)+.5/.97**2
    return I/kappa+2*.17/((1-.3**2)*.97*kappa**2)


def conversion(B,L,k,strict):
    """Dual norm of the matched scalar transfer from the positive energy basis."""
    nu=exp(B.logk(L,k))
    z,u,w,A=B.state(0.)
    H=hubble(z,u,w)
    p=nu/exp(A)
    assert p/H>2.5
    fields=kernel(B,L,k,start=p/H,stop=0.,strict=strict)
    # Use the vacuum coefficient only to reconstruct the dual norm.
    gain=abs(u)/H**2*(MPL*L/HC)*sqrt(24*pi*pi*fields['vacuum'])
    return gain*(1+abs(B.row['H']-H)/p)


def run(matches):
    rows=[]
    for row in matches:
        if row['m']!=.03 or row['g']!=.01:
            continue
        B=AtJoin(row,strict=True)
        z,u,w,_=B.state(0.)
        H=hubble(z,u,w)
        for L in (B.length(.01),1.e-8):
            pivot=exp(B.logk(L,.05))
            for multiplier in (1.6,1.8,2.):
                j=floor(pivot*multiplier)
                nu=sqrt(j*j-1)
                k=.05*nu/pivot
                assert .079<k<=.1
                G=conversion(B,L,k,True)
                assert isclose(G,conversion(B,L,k,False),rel_tol=2e-6)
                J=envelope(row['n'],row['H'],nu)
                f=.5*(nu/(4.61*H))**4*u*u/.014 * (2.e-9/j)*exp(-J)/G**2
                rows.append(dict(case=row['case'],n=row['n'],length_m=L,K=B.K(L),
                                 j=j,k_Mpc=k,log_bound=J,gain_upper=G,
                                 min_fraction=f))
            assert sum(r['min_fraction'] for r in rows[-3:])>1
    assert len(rows)==24
    return rows
