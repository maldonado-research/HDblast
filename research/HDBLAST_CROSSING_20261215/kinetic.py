"""One vacuum production event followed by matter, scalar and radiation evolution.

The momentum grid uses Legendre nodes. Damping is solved in optical depth.
The time integrator uses log(1 + k_* t) and resolves the first U=0 event.
"""
import math
import numpy as np

from crossings import LABELS, MPL, NU, ROOT, compare, read, require

LAM = (0., 1e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2)
G = .01
SEED = 2*(8*math.pi*G)/math.pi**4
TRACK = ('sigma_turn', 'a_turn', 'S_turn', 'y_turn', 'V_turn', 'rho_f',
         'delta_flash', 'visible_fraction', 'gas_fraction', 'scalar_fraction')


def samples(rows, delays, species=(1,30)):
    return [(r,n,lam,t) for r in rows for n in species for lam in LAM for t in delays]


def solve(jobs, step, order, cutoff, inward=False, g=G):
    quad, wt = np.polynomial.legendre.leggauss(order)
    k = (quad+1)*(cutoff/2)
    weights = wt*(cutoff/2)*k**2*np.exp(-math.pi*k*k)
    require(abs(np.dot(weights,k)*2*math.pi**2-1) < 1e-11, 'first moment')
    require(abs(sum(weights)*4*math.pi-1) < 1e-11, 'number')

    mass, up, w, n, lam, delay = np.array([
        (r['mass_GeV'], r['U_star'], r['hidden'], n, lam, tau)
        for r,n,lam,tau in jobs]).T
    mu = np.sqrt(8*math.pi*g/n)*np.sqrt(6)*MPL/mass
    K = np.sqrt(mu*up)
    amp = 4*(8*math.pi*g)*up**2/math.pi**2
    seed = 2*(8*math.pi*g)/math.pi**4
    y0sq = up*up+w
    z = np.zeros((len(jobs),5+order))
    # S=-Z, U, a, visible comoving energy, integrated trace, optical depths
    z[:,1] = up
    z[:,2] = 1.
    z[:,4] = y0sq

    def bath(z, i):
        S, U, a, V, _ = z[:,:5].T
        ratio = mu[i]/K[i]
        m = ratio*S
        omega = np.sqrt((k/a[:,None])**2 + m[:,None]**2)
        f = weights*np.exp(-z[:,5:])
        scale = amp[i]/a**3
        rho = scale*(f*omega).sum(axis=1)
        friction = .5*scale*ratio*m*(f/omega).sum(axis=1)
        tau = lam[i]*K[i]*m**2
        heat = amp[i]*a*tau*f.sum(axis=1)
        return rho, friction, heat, tau[:,None]/omega

    def rhs(z, i, v, free):
        S,U,a,V,_ = z[:,:5].T
        if free:
            rho = force = heat = depth = 0.
        else:
            rho,force,heat,depth = bath(z,i)
        y = np.sqrt(U*U+S*S+rho+(V+w[i])/a**4)
        dz = np.empty_like(z)
        dz[:,0] = U
        dz[:,1] = -S-3*y*U-force
        dz[:,2] = a*y
        dz[:,3] = heat
        dz[:,4] = a**4*y*(4*S*S-2*U*U+2*S*force)
        dz[:,5:] = depth
        return dz*(np.exp(v)/K[i])[:,None]

    def rk(z, i, v, dv, free=False):
        h = dv[:,None]
        a = rhs(z,i,v,free)
        b = rhs(z+h*a/2,i,v+dv/2,free)
        c = rhs(z+h*b/2,i,v+dv/2,free)
        d = rhs(z+h*c,i,v+dv,free)
        return z+h/6*(a+2*b+2*c+d)

    # Delay is a matching sensitivity test. Carry the field freely to the
    # matching surface, then debit the full instantaneous fermion energy there.
    v = np.zeros(len(jobs))
    match = np.log1p(delay)
    while (i := np.flatnonzero(v < match)).size:
        dv = np.minimum(step,match[i]-v[i])
        z[i] = rk(z[i],i,v[i],dv,True)
        v[i] += dv
    i = np.arange(len(jobs))
    debit = bath(z,i)[0]
    fraction = debit/z[:,1]**2
    require(np.all((fraction > 0) & (fraction < 1) & (z[:,1] > 0)), 'seed energy')
    require(np.allclose(fraction[delay==0],seed,rtol=1e-11,atol=0), 'massless seed')
    z[:,1] = np.sqrt(z[:,1]**2-debit)

    def event(state):
        return state[:,0] if inward else state[:,1]

    active = np.ones(len(jobs),dtype=bool)
    # Group events by timestep to avoid hundreds of one-row bisections.
    while (i := np.flatnonzero(active)).size:
        trial = rk(z[i],i,v[i],np.full(len(i),step))
        keep = event(trial) > 0
        active[i[~keep]] = False
        z[i[keep]] = trial[keep]
        v[i[keep]] += step
        require(np.max(v) < 10, 'turn missing')

    i = np.arange(len(jobs))
    lo, hi = np.zeros(len(jobs)), np.full(len(jobs),step)
    for _ in range(42):
        mid = (lo+hi)/2
        positive = event(rk(z,i,v,mid)) > 0
        lo[positive] = mid[positive]
        hi[~positive] = mid[~positive]
    z = rk(z,i,v,hi)
    sigma = np.expm1(v+hi)/K
    S,U,a,V,work = z[:,:5].T
    require(np.max(abs(event(z))) < 1e-12 and np.min(z[:,5:]) >= 0, 'event or depth')
    rho = bath(z,i)[0]
    r = S*S+U*U+rho+V/a**4
    y = np.sqrt(r+w/a**4)
    trace = np.max(abs((a**4*r+w)/work-1))
    if inward:
        require(np.all(U<0), 'direction')
        # At the next zero the momentum scale is different. Evaluate the
        # two-state map on the original comoving mesh and extremize its phase.
        occupations = np.exp(-math.pi*k*k-z[:,5:])
        arg = -math.pi*k*k*(up/(-U*a*a))[:,None]
        P = np.exp(arg)
        overlap = 2*np.sqrt(P*(-np.expm1(arg))*occupations*(1-occupations))
        coeff = (amp/(a**4*U**2))[:,None]*(wt*(cutoff/2)*k**3)
        require(np.allclose((coeff*P).sum(axis=1),seed,rtol=1e-9,atol=0), 'seed')
        rel = rho/U**2
        require(np.allclose((coeff*occupations).sum(axis=1),rel,rtol=1e-9,atol=0),
                'surviving massless fraction')
        incoherent = (coeff*P*(1-2*occupations)).sum(axis=1)
        spread = (coeff*overlap).sum(axis=1)
        return np.array([sigma,a,U,V,rel,incoherent,spread]).T, trace
    require(np.all((a**3*r <= up**2*(1+1e-8)) & (sigma <= math.pi/2)),
            'turn bound')
    require(np.all((S>0) & (V>=0) & (rho>=0)), 'sign')
    values = np.array([sigma,a,S,y,V,rho,NU*w/(a**4*r),V/(a**4*r),
                       rho/r,(S*S+U*U)/r]).T
    output = []
    for j,(q,nj,d,t) in enumerate(jobs):
        row = dict({s:q[s] for s in LABELS}, N=nj, lam=d, K=float(K[j]))
        row.update(zip(TRACK,map(float,values[j]),strict=True))
        if t:
            row.update(delay=t, kinetic_debit=float(fraction[j]))
        output.append(row)
    return output, values, trace


def compute(name,jobs,write,g=G):
    _, coarse, _ = solve(jobs,.02,40,4.,g=g)
    rows, fine, error = solve(jobs,.01,64,5.,g=g)
    # Suppress relative ratios of exponentially small residuals.
    scale = np.maximum(np.abs(fine),1e-5)
    gap = np.max(abs(fine-coarse)/scale,axis=0)
    print(name,'grid:',gap,'stress:',error,flush=True)
    require(np.max(gap) < 2e-6 and error < 5e-9, 'numerical checks')
    compare(ROOT/name,rows,write,2e-8)
    return rows


def main(write):
    rows = read(ROOT/'crossings.csv')
    full = compute('turns.csv',samples(rows,[0]),write)
    compute('species.csv',samples(rows,[0],(160,)),write)
    small = [q for q in rows if q['case']=='0-16384' and q['stretch']==1
             and q['drag']==.3 and (q['q0']<.34 or q['q0']==.6)]
    require(len(small)==2, 'matching sample')
    delayed = compute('matching.csv',samples(small,[3,6,12],(1,30,160)),write)
    require(len(full)==720 and len(delayed)==144, 'counts')
