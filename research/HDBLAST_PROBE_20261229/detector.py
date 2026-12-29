"""Local two-point probes and alternative free spectra at the same measured energy."""
import csv
from functools import lru_cache
from math import cos, sin, sqrt, pi, expm1, hypot, fsum, isclose
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
L = .06
AREA2 = (L/2)**2
THREE = (0., .12, .24)
FOUR = (0., .06, .12, .24)
TEST = (-37, 76, -53, 10)


def dot(a, b):
    return fsum(x*y for x, y in zip(a,b,strict=True))


def close(a, b, tol=2.e-11):
    assert isclose(a,b,rel_tol=tol,abs_tol=tol), (a,b)


def window(w):
    """Centered real Fourier transform of the window, divided by L/2."""
    z = w*L/2
    if z == 0:
        return 1.
    if abs(z) == pi:
        return .5
    return sin(z)/(z*(1-(z/pi)**2))


@lru_cache(None)
def mode(n, delays):
    a,b = window(1-n),window(1+n)
    angles = [n*(L+2*d) for d in delays]
    return (n*b*b/2, n*(a*a+b*b)/2,
            tuple(n*a*b*cos(y) for y in angles), tuple(n*a*b*sin(y) for y in angles))


@lru_cache(None)
def direct(n,d):
    """Simpson sum of the original q,p amplitude on a comoving worldline."""
    blocks = 512
    f = h = 0j
    for j in range(blocks+1):
        t = j*L/blocks
        weight = 4 if j%2 else 2 if 0<j<blocks else 1
        value = weight*sin(pi*t/L)**2*complex(cos(t),sin(t))
        f += value*cos(n*(t+d))
        h += value*sin(n*(t+d))/n
    return f*L/(3*blocks),h*L/(3*blocks)


def amplitudes(state,delays):
    out = [0.]*len(delays)
    vacuum = diagonal = E = 0.
    for n,(Q,P,C) in enumerate(state,1):
        N = (n*Q+P/n-1)/2
        x = (n*Q-P/n)/2
        assert min(Q,P)>0 and Q*P-C*C>=.25-1.e-9
        v,w,a,b = mode(n,delays)
        E += n**3*N
        vacuum += v
        diagonal += v+w*N
        for k,d in enumerate(delays):
            u = AREA2*(v+w*N+a[k]*x+b[k]*C)
            f,h = direct(n,d)
            cross = f.conjugate()*h
            qform = n*n*(Q*abs(f)**2+P*abs(h)**2+2*C*cross.real-cross.imag)
            close(u,qform,2.e-12)
            out[k] += u
    return out,max(E,0.),AREA2*vacuum,AREA2*diagonal


def thermal(M,E):
    def test(beta):
        count = response = 0.
        for n in range(1,M+1):
            v,w,_,_ = mode(n,THREE)
            N = 1/expm1(n*beta)
            count += n**3*N
            response += v+w*N
        return count,response*AREA2
    lo,hi = 0.,60.
    for _ in range(80):
        mid = (lo+hi)/2
        if test(mid)[0] > E:
            lo = mid
        else:
            hi = mid
    total,response = test(hi)
    close(total,E)
    return response


def constant_gap(data):
    """Minimum maximum residual against a nonnegative constant."""
    return max((max(data)-min(data))/2,-min(data))


def separator():
    """Upper bound on weighted vacuum-subtracted clicks under the five-level null."""
    assert sum(TEST)<0
    support = 0.
    for n in (4,5):
        _,w,a,b = mode(n,FOUR)
        p,q = dot(TEST,a),dot(TEST,b)
        D = -sum(TEST)*w
        t = sqrt(D*D-p*p-q*q)
        support += (D-t)/2
        # The extremizing squeezed mode must attain its support. Cross-check
        # by propagating the unscaled q,p amplitude and a pure squeezed covariance.
        N,x,y = (D/t-1)/2,p/(2*t),q/(2*t)
        Q,P = (N+.5+x)/n,(N+.5-x)*n
        close(Q*P-y*y,.25)
        values = []
        for d in FOUR:
            f,h = direct(n,d)
            values.append(n*n*((Q-.5/n)*abs(f)**2+(P-n/2)*abs(h)**2+
                                2*y*(f.conjugate()*h).real)/AREA2)
        close(dot(TEST,values),(D-t)/2,5.e-9)
    return support*AREA2


def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


def response():
    source = {}
    for r in read('moments.csv'):
        levels = source.setdefault((r['run'],r['stage']),[])
        assert int(r['n']) == len(levels)+1
        levels.append(tuple(float(r[k]) for k in ('Q','P','C')))
    energies = {(r['run'],r['stage']):float(r['free']) for r in read('release.csv')}
    assert energies.keys()==source.keys()
    support = separator()
    out = []
    for key,state in source.items():
        run,stage = key
        M = len(state)
        u,E,v,phase = amplitudes(state,FOUR)
        close(energies[key],E,2.e-8)
        ground = amplitudes(source[run,'ground'],FOUR)[0]
        contrast = [a-b for a,b in zip(u,ground)]
        residual = [a-v for a in u]
        gap = (dot(TEST,residual)-support)/sum(map(abs,TEST))
        out.append(dict(run=run,stage=stage,M=M,energy=E,U0=u[0],U1=u[2],U2=u[3],extra=u[1],
                        vacuum=v,dephased=phase,thermal=thermal(M,E),
                        flat=(max(u)-min(u))/2,stationary=constant_gap(residual),
                        stationary_addition=constant_gap(contrast),classical_addition=max(0.,-min(contrast)),
                        fifth_floor=max(0.,gap)))
    return out


def output(name,rows,write):
    if write:
        with (ROOT/name).open('w',newline='') as f:
            wr = csv.DictWriter(f,rows[0],lineterminator='\n')
            wr.writeheader()
            wr.writerows(rows)
    for a,b in zip(rows,read(name),strict=True):
        assert a.keys()==b.keys()
        for k,v in a.items():
            if isinstance(v,str):
                assert b[k]==v
            else:
                close(float(b[k]),v,2.e-8 if name=='imitation.csv' else 2.e-12)


def target(r,count):
    return tuple((r[k]-r['vacuum'])/AREA2 for k in
                 (('U0','U1','U2') if count==3 else ('U0','extra','U1','U2')))


def fourth_only(r):
    """If only n=4 is anomalous, the two contrasts fix its complex moment."""
    y = target(r,3)
    _,w,a,b = mode(4,THREE)
    p,q = a[1]-a[0],b[1]-b[0]
    s,t = a[2]-a[0],b[2]-b[0]
    det = p*t-q*s
    x = ((y[1]-y[0])*t-(y[2]-y[0])*q)/det
    z = (p*(y[2]-y[0])-s*(y[1]-y[0]))/det
    Nmin = (sqrt(1+4*(x*x+z*z))-1)/2
    left = y[0]-x*a[0]-z*b[0]-w*Nmin
    least = 64*Nmin+max(0.,left)/mode(1,THREE)[1]
    assert left<0 or least>r['energy']
    return left,least


def inputs(r,count,H):
    delays = THREE if count==3 else FOUR
    # For H=512 minimize energy instead of fixing it.
    beta = mode(H,delays)[1]/H**3 if H<512 else 0.
    E = r['energy']
    d = tuple(y-beta*E for y in target(r,count))
    price = 1/(mode(1,delays)[1]-beta)
    eq = []
    for n in range(1,H+1):
        _,w,a,b = mode(n,delays)
        reduced = w-n**3*beta
        if n<=3:
            assert 0<reduced and price*reduced<=n**3+1.e-12
        else:
            eq.append((n,reduced,a,b))
    return delays,beta,d,price,eq


def optimize(r,count,H):
    """Concave dual optimization in three or four variables. NumPy is optional on replay."""
    import numpy as np
    _,_,d,price,eq = inputs(r,count,H)
    n,w,a,b = map(np.array,zip(*eq))
    A = np.stack((a,b),axis=2)
    e = n.astype(float)**3
    d = np.array(d)

    def derivatives(v):
        g = v@A
        den = e-v.sum()*w
        g2 = (g*g).sum(axis=1)
        det = den**2-g2
        if min(det)<=0 or min(den)<=0:
            return None
        t = np.sqrt(det)
        x = g/(2*t[:,None])
        N = g2/(2*t*(den+t))
        B = A+(w/den)[:,None,None]*g[:,None,:]
        direction = (B@g[:,:,None]).reshape(-1,count)
        h = B@B.transpose(0,2,1)+direction[:,:,None]*direction[:,None,:]/det[:,None,None]
        grad = d-w@N-(A@x[:,:,None]).sum(axis=0).ravel()
        val = d@v-(g2/(2*(den+t))).sum()
        return val,grad,(h/(2*t[:,None,None])).sum(axis=0)

    # First try the unconstrained stationary point. Then constrain sum(v)
    # to its cap, which permits a stationary contribution at level one.
    for active in (False,True):
        if active:
            v = np.full(count,price/count)
            T = np.vstack((-np.ones(count-1),np.eye(count-1)))
        else:
            v = np.zeros(count)
            T = np.eye(count)
        for _ in range(80):
            val,grad,hess = derivatives(v)
            g = T.T@grad
            if np.linalg.norm(g)<1.e-11:
                break
            step = T@np.linalg.solve(T.T@hess@T,g)
            for j in range(65):
                u = v+step/2**j
                new = derivatives(u)
                if new and (new[0]>val+.01*(grad@step)/2**j or
                            (grad@step<1.e-11 and np.linalg.norm(T.T@new[1])<np.linalg.norm(g))):
                    v = u
                    break
            else:
                raise ArithmeticError("Dual line search stalled")
        else:
            raise ArithmeticError("Dual solve did not converge")
        if active or v.sum()<=price:
            return tuple(map(float,v))


def verify(r,count,H,v):
    """Recover physical second moments and independently check the dual bound."""
    delays,beta,d,price,eq = inputs(r,count,H)
    E = r['energy']
    assert sum(v)<=price+1e-10
    cost = 0.
    lower = dot(d,v)
    remaining = list(d)
    fitted = [(0.,0.,0.)]*3
    for n,w,a,b in eq:
        p,q = dot(v,a),dot(v,b)
        g = hypot(p,q)
        D = n**3-w*sum(v)
        assert D>g
        t = sqrt((D-g)*(D+g))
        x,z = p/(2*t),q/(2*t)
        N = g*g/(2*t*(D+t))
        lower -= g*g/(2*(D+t))
        cost += n**3*N
        fitted.append((N,x,z))
        for j in range(count):
            remaining[j] -= w*N+a[j]*x+b[j]*z
    low = max(0.,price*sum(remaining)/count)
    cost += low
    fitted[0] = (low,0.,0.)
    close(lower,cost,1.e-9)
    # A positive gap excludes a match. Otherwise add the unused energy at H,
    # keeping the anomalous moment fixed. This does not affect reduced data.
    feasible = int(cost<=E and H<512)
    if feasible:
        N,x,z = fitted[-1]
        fitted[-1] = (N+(E-cost)/H**3,x,z)
    norm = sum(map(abs,v))
    loss = 0.
    if H==512:
        c = 2*pi*pi*(1+1/H)**3/(L/2)**3
        assert c*c*max(norm,abs(sum(v))) < H**8/2
        loss = c**4*norm**2/(12*H**12)
    witness = AREA2*max(0.,lower-E)/norm if H<512 else 0.
    # Check primal response without transformed weights, including the full
    # shared vacuum in the finite fixed-energy comparisons.
    values = [0.]*count
    spent = 0.
    cov = []
    vacuum = 0.
    for n,(N,x,z) in enumerate(fitted,1):
        base,w,a,b = mode(n,delays)
        vacuum += base*AREA2
        assert N>=0 and x*x+z*z<=N*(N+1)+1e-11
        spent += n**3*N
        cov.append(((N+.5+x)/n,(N+.5-x)*n,z))
        for j in range(count):
            values[j] += AREA2*(w*N+a[j]*x+b[j]*z)
    close(spent,E if feasible else cost,1.e-10)
    wanted = [AREA2*(y+beta*spent) for y in d]
    err = max(abs(x-y) for x,y in zip(values,wanted))
    assert err<2e-11
    if H<512:
        direct_state = amplitudes(cov,delays)[0]
        for raw,y in zip(direct_state,wanted):
            close(raw,y+vacuum,2.e-11)
    return dict(run=r['run'],stage=r['stage'],settings=count,H=H,
                E=E,J=cost,dual=lower,tail=loss,matched=feasible if H<512 else -1,
                residual=err,floor=witness,low_N=low,
                v0=v[0],v1=v[1],v2=v[2],v3=v[3] if count==4 else 0.)


def alternatives(rows,extended):
    known = {} if extended else {(r['run'],r['stage'],int(r['settings']),int(r['H'])):r
                                 for r in read('imitation.csv')}
    for r in rows:
        if r['M']==3 and r['run'].startswith('B10b') and r['run'].endswith('_150'):
            fourth_only(r)
            for count,H in ((3,5),(4,7),(4,8),(4,9),(4,512)):
                if extended:
                    v = optimize(r,count,H)
                else:
                    saved = known[r['run'],r['stage'],count,H]
                    v = tuple(float(saved[f'v{j}']) for j in range(count))
                yield verify(r,count,H,v)


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    write = '--write' in sys.argv
    extended = write or '--extended' in sys.argv
    rows = response()
    output('detector.csv',rows,write)
    fits = list(alternatives(rows,extended))
    output('imitation.csv',fits,write)
    print('Responses',len(rows),'alternative checks',len(fits),'reoptimized',extended)
    print('Maximum reduced primal residual',max(q['residual'] for q in fits))
    print('Maximum primal-dual gap',max(abs(q['dual']-q['J']) for q in fits))
    cutoff = 32768
    vc = AREA2/2*fsum(n*window(1+n)**2 for n in range(1,cutoff+1))
    remainder = AREA2*(2*pi*pi/(L/2)**3)**2/(8*cutoff**4)
    print('Free vacuum through',cutoff,vc,'upper bound on omitted part',remainder)


if __name__=='__main__':
    main()
