"""Two undamped helicities on a common driven shell, with a separate scalar impulse check."""
import json
from math import acosh, log, pi, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import DOP853
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
BASE = HERE / 'base'
DOC = json.loads((BASE / 'base' / 'input.json').read_text())
RATE = DOC['rate']
FRACTIONS = [0., 1e-18, 1e-15, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, 1e-2, .1, 1.]
LABELS = 'a H phi u m x3 y3 x12 y12 incident reflected compression impulse work3 work12'.split()


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def solve(pulse, launch=16384, split=1):
    src = DOC['inputs'][f'{pulse}-{launch}']
    tx, jx = np.array(src['incident']).T
    c0 = src['crossings']['contact']
    a0, B = c0['a'], src['B']
    limits = np.array(json.loads((BASE / f'lower{pulse}.json').read_text()))
    stops, lower = limits[:,0] / RATE, limits[:,1] * 1e-12
    deadline = .002
    require(tx[0] == 0 < deadline < tx[-1], 'input coverage')
    grid = np.unique(np.r_[tx[tx < deadline], [24/RATE, 48/RATE], stops, deadline])
    if split == 2:
        grid = np.sort(np.r_[grid, (grid[1:] + grid[:-1]) / 2])
    inc = np.interp(grid, tx, jx)
    seeds = np.array(FRACTIONS) * 1e-60
    vals = np.zeros((len(grid), len(LABELS), len(seeds)))
    for k in range(5):
        vals[0,k] = c0[['a','H','phi','u','mass'][k]]
    vals[0,5] = np.sqrt(2*(1e-60-seeds))
    vals[0,7] = np.sqrt(2*seeds)

    def rhs(z, j):
        a,H,phi,u,m,x,y,X,Y = z[:9]
        v = phi/.0012
        p = 1e6*phi
        b = 95*(p*p+.01)**(-.1)/(1+(p/69)**2)
        F, P = j*j, (j-b*u)**2
        r = .5*(x*x+y*y+X*X+Y*Y)*(a0/a)**4
        e = .01272*v*v*(3-2*v)+.5*u*u+r
        G = B*(x*y+X*Y)*(a0/a)**4
        drive = 2*b*j-b*b*u-(6*.01272/.0012)*v*(1-v)
        out = np.empty_like(z)
        out[0] = a*H
        out[1] = a**-2 - 2*m/a**4 - (1+e)*(3*u*u+4*r) - F - P
        out[2] = u
        out[3] = drive-3*H*u-G
        out[4] = -2*a**4*((1+e+H)*F-(1+e-H)*P)
        out[5], out[6] = 3*y/a, (B*u-3/a)*x
        out[7], out[8] = 12*Y/a, (B*u-12/a)*X
        out[9], out[10] = F, P
        out[11] = -H*(3*u*u+4*r)
        out[12] = (a/a0)**3*drive
        out[13], out[14] = B*u*x*y, B*u*X*Y
        return out

    def advance(i, z, f=1.):
        dt = (grid[i+1]-grid[i])*f
        j, dj = inc[i], (inc[i+1]-inc[i])*f
        k = np.empty((DOP853.n_stages,z.size))
        k[0] = rhs(z,j).ravel()
        for r in range(1,DOP853.n_stages):
            w = z + dt*(DOP853.A[r,:r] @ k[:r]).reshape(z.shape)
            k[r] = rhs(w,j+dj*DOP853.C[r]).ravel()
        return z + dt*(DOP853.B @ k).reshape(z.shape)

    for i in range(len(grid)-1):
        vals[i+1] = advance(i,vals[i])
    require(np.all(np.isfinite(vals)), 'finite trajectories')
    time = grid[:-1] + np.diff(grid)/2
    active = (time > 48/RATE) & (time < stops[-1])
    floors = lower[np.minimum(len(lower)-1,np.searchsorted(stops,time))]
    exact = np.r_[0,np.cumsum(np.diff(grid)*(inc[:-1]**2+inc[:-1]*inc[1:]+inc[1:]**2)/3)]
    v0 = np.searchsorted(grid,24/RATE)
    v1 = np.searchsorted(grid,48/RATE)

    def one(index):
        f = FRACTIONS[index]
        z = vals[:,:,index]
        u = z[:,3]
        require(np.all((u[:v0+1]>=0)&(u[:v0+1]<=3e-8)) and
                np.all((u[v0:v1+1]>=1.5e-8)&(u[v0:v1+1]<=1.1e-7)), 'startup')
        neg = np.flatnonzero((u[1:]<=0)&(u[:-1]>0))
        last = int(neg[0]) if len(neg) else len(grid)-2

        def event(i, func=None):
            def loss(h):
                return func(advance(i,z[i],h),inc[i]+(inc[i+1]-inc[i])*h)
            h = 1. if func is None else brentq(loss,0,1,xtol=1e-14)
            t = grid[i] + h*(grid[i+1]-grid[i])
            return t, advance(i,z[i],h)

        def energies(row):
            a,H,phi,u,m,x,y,X,Y = row[:9]
            v = phi/.0012
            r3 = .5*(x*x+y*y)*(a0/a)**4
            r12 = .5*(X*X+Y*Y)*(a0/a)**4
            return r3,r12,.01272*v*v*(3-2*v)+.5*u*u+r3+r12

        def record(t,row):
            r3,r12,e = energies(row)
            a,H,phi,u,m,x,y,X,Y = row[:9]
            return dict(t=t,s=t*RATE,a=a,H=H,phi=phi,u=u,mass=m,kinetic=.5*u*u,
                        r3=r3,r12=r12,e=e,incident=row[9],reflected=row[10],
                        compression=row[11],impulse=row[12],work3=row[13],work12=row[14],
                        x3=x,y3=y,x12=X,y12=Y,
                        impulse3=a0*B*(x*x-z[0,5]**2)/6,
                        impulse12=a0*B*(X*X-z[0,7]**2)/24)

        end_t,end_z = event(last,(lambda w,j:w[3]) if len(neg) else None)
        end = record(end_t,end_z)
        require((end['u']<1e-10)==(f>=1e-15),'stall scan')
        r3,r12,e = energies(z.T)
        top = int(np.argmax(u[:last+1]))
        left = top if rhs(z[top],inc[top])[3]>0 else top-1
        peak = record(*event(left,lambda w,j:rhs(w,j)[3]))
        below = np.flatnonzero(active & (np.minimum(u[:-1],u[1:]) < floors))
        floor = None
        if len(below) and below[0]<=last:
            k = int(below[0])
            if u[k] < floors[k]:
                floor = record(grid[k],z[k])
                floor['jump'] = True
            else:
                floor = record(*event(k,lambda w,j:w[3]-floors[k]))
                floor['jump'] = False
            floor['limit'] = floors[k]
        require((floor is not None)==(f>=1e-4), 'drive floor scan')
        if floor:
            require(not floor['jump'] and floor['s']<end['s'], 'smooth floor exit')
        half = None
        wave = r3+r12
        q = wave-.5*u*u
        events = np.flatnonzero((q[:-1]<0)&(q[1:]>=0))
        if len(events) and events[0]<=last:
            def equal(w,j):
                r3,r12,e = energies(w)
                return r3+r12-.5*w[3]**2
            half = record(*event(int(events[0]),equal))

        a,H,phi,u,m,x,y,X,Y,F,P,K,I,W,Z = np.vstack((z[:last+1],end_z)).T
        e = energies([a,H,phi,u,m,x,y,X,Y])[2]
        def norm(v):return float(np.max(np.abs(v)))
        residuals = dict(
            total=norm(e-1e-60-F+P-K),
            impulse=norm((a/a0)**3*u+a0*B*((x*x-x[0]**2)/6+(X*X-X[0]**2)/24)-I),
            long=norm(.5*(x*x+y*y-x[0]**2)-W),
            short=norm(.5*(X*X+Y*Y-X[0]**2)-Z),
            junction=norm(H*H+a**-2-e*(2+e)-m/a**4),
            incident=norm(F[:-1]-exact[:last+1]))
        require(max(residuals.values())<1e-13,'work and shell identities')
        require(np.min(a)>4.69 and np.max(a)<4.71 and np.min(H)>-.02 and np.max(H)<0,
                'geometry bounds')
        require(np.max((wave[:last+1]-end['r3']-end['r12']))<1e-13, 'wave maximum')
        require(peak['u']>=max(u)-1e-12,'speed maximum')
        if len(neg):
            require(rhs(end_z,np.interp(end_t,tx,jx))[3]<-1, 'turn direction')
            require(half is not None and peak['s']<half['s']<end['s'], 'event order')
        return dict(fraction=f,stall=bool(len(neg)),peak=peak,floor=floor,half=half,
                    end=end,errors=residuals)
    return [one(i) for i in range(len(seeds))]


def summarize(d):
    n, a, U = 12., 4.7, .155
    B = DOC['inputs']['0-16384']['B']
    k = n/a
    omega = sqrt(k*(B*U-k))
    decades = RATE*log(10)/(2*omega)
    def lead(u):
        return RATE/omega*acosh(sqrt(2*(U-k/B)/(U-u)))
    width = lead(U/sqrt(2))-lead(0.)
    L = 50e-6/1.973269804e-16
    one = n/(12*pi*pi*(2.435e18*L)**2*a**4)
    require(11483<decades<11484 and 7316<width<7317, 'analytic timing')
    require(5.45e-64<one<5.46e-64, 'free quantum')
    out = dict(omega=omega,clock_per_decade=decades,clock_half_to_stall=width,
               energy_one_quantum=one)
    for p in '01':
        main = d['main'+p]
        primary = main[FRACTIONS.index(.001)]
        frac = primary['end']['r12']/primary['end']['e']
        require(.932<frac<.934 and .158<primary['end']['phi']/.0012<.161, 'stall')
        times = [r['end']['s'] for r in main if r['stall']]
        decades_m = [log(f,10.) for f in FRACTIONS[2:]]
        lags = -np.diff(times)/np.diff(decades_m)
        widths = [r['end']['s']-r['half']['s'] for r in main if r['stall']]
        require(np.max(abs(lags/decades-1))<.0062, 'logarithmic scan')
        require(max(abs(w/width-1) for w in widths)<.008, 'width scan')
        out['pulse'+p] = dict(wave_share=frac,lags=lags.tolist(),widths=widths)
        for fmt in ('low','fine'):
            other = d[fmt+p]
            err = {}
            for stage in ('peak','floor','half','end'):
                values = []
                for x,y in zip(main,other,strict=True):
                    require((x[stage] is None)==(y[stage] is None), 'events')
                    if x[stage] is not None:
                        values.append(abs(x[stage]['s']-y[stage]['s']))
                err[stage] = max(values)
            err['density'] = max(abs(x['end']['r12']-y['end']['r12'])
                                 for x,y in zip(main,other,strict=True))
            if fmt=='fine':
                require(max(err.values())<1e-6 and err['density']<1e-13, 'refined intervals')
            else:
                require(err['end']<.03 and err['floor']<.07 and err['peak']<.17
                        and err['density']<2e-8,'launch comparison')
            out[fmt+p] = err
    return out


def compare(x,y,key):
    if isinstance(x,dict):
        require(x.keys()==y.keys(),key)
        for k in x:
            compare(x[k],y[k],key+'/'+k)
    elif isinstance(x,list):
        for i,(a,b) in enumerate(zip(x,y,strict=True)):
            compare(a,b,f'{key}/{i}')
    elif x is None or isinstance(x,bool):
        require(x is y,key)
    else:
        # Numerical zeros of the speed and small residuals have an absolute test.
        tol = 2e-12 if key.endswith(('/u','/kinetic')) or '/errors/' in key else 1e-85
        if key.startswith('/check/'):
            tol = 1e-7 if not key.endswith('/density') else 1e-13
        require(abs(x-y)<tol+2e-7*abs(y),key)


if __name__=='__main__':
    file = HERE/'neutral.json'
    data = {}
    for p in (0,1):
        for tag,steps,split in [('main',16384,1),('low',8192,1),('fine',16384,2)]:
            data[tag+str(p)] = solve(p,steps,split)
            print('Recomputed pulse',p,'with',steps,'launch steps and',split,'substeps',flush=True)
    data['check'] = summarize(data)
    if '--write' in sys.argv:
        file.write_text(json.dumps(data,indent=1)+'\n')
    compare(data,json.loads(file.read_text()),'')
    print('Verified the shared drive without particle currents.')
