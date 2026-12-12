"""Compare externally switched Dirac probes on the Cloud 5 wave interpolants."""
from concurrent.futures import ProcessPoolExecutor
import json
from math import cosh, exp, expm1, hypot, pi, sqrt
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
RSTAR = 1.e-25
L = 50e-6 / 1.973269804e-16
E0 = sqrt(6) * 2.435e18 / L * sqrt(2*RSTAR)
OMEGA = sqrt(.303 * E0)
MU = .000511 / OMEGA
MODES = ((0.,.35),(-.65,.35),(.65,.35),(.95,.35),(0.,.8))
DURATIONS = (3.,)
FINE = 16384


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def extract(args):
    archive, pulse, steps = args
    model = run_path(str(archive/'study/drain.py'))
    wall, wave = model['W'], model['Damped'](320,60)
    result = wall['launch'](steps,pulse,wave)
    data = result['table']
    require(result['gap'] > 0 and wave.nu == 320000 and np.all(np.diff(data[:,0])>0),
            'invalid trajectory')
    density = np.sum(data[:,10:14]**2,axis=1)/(2*data[:,2]**4)
    k = int(np.flatnonzero(density>=RSTAR)[0])
    require(k > 1 and k+2 < len(data) and max(density[:k]) < RSTAR, 'threshold')
    # Recover the first sampled upcrossing. Subtracting the nearby time origin
    # avoids loss of significance in the root and short-interval evaluation.
    rows = data[k-2:k+3]
    time = rows[:,0]
    slopes = np.array([wall['rhs'](row[2:],row[1],wave) for row in rows])
    state = CubicHermiteSpline(time-time[1],rows[:,2:],slopes,extrapolate=False)
    def excess(dt):
        z = state(dt)
        return (z[8:12]@z[8:12])/(2*RSTAR*z[0]**4)-1
    offset = brentq(excess,0.,time[2]-time[1],xtol=1e-21)
    z = state(offset)
    a,H,phi,u = z[:4]
    X,Y = z[8:10],z[10:12]
    dX,dY = 3*Y/a, (wave.B*u-3/a)*X-wave.nu*Y/a
    require(abs(excess(offset))<2e-13 and 4.69<a<4.71 and 0<a*u<1, 'bad crossing')
    # Express the Hermite data in dimensionless s and E0 units.
    knots = (time-time[1]-offset)*L*OMEGA
    require(knots[0] < -16*max(DURATIONS) < 0 < 16*max(DURATIONS) < knots[-1],
            'window outside archived coverage')
    cols = [0,10,11]
    ys = rows[:,2:][:,cols]
    dys = slopes[:,cols]/(L*OMEGA)
    slope = (Y@dY/(Y@Y)-2*H)/(L*OMEGA)
    row = dict(pulse=pulse,steps=steps,nu=wave.nu,t=time[1]+offset,
               a=a,H=H,phi=phi,u=u,X=X.tolist(),Y=Y.tolist(),
               da_dt=a*H,dX_dt=dX.tolist(),dY_dt=dY.tolist(),
               rms_over_E0=np.linalg.norm(Y)/(a*a*sqrt(2*RSTAR)),
               log_rms_slope_rhs=slope,bracket_s=knots[1:3].tolist(),
               step_s=knots[2]-knots[1])
    return row,knots,ys,dys


def histories(archive):
    jobs = [(archive,m,n) for m in (0,1) for n in (8192,FINE)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        return list(pool.map(extract,jobs))


def interpolant(history):
    coeff = []
    for meta,knots,ys,dys in history:
        # The whole probe fits inside the original crossing step. Recenter the
        # same cubic at s=0 so the profiles can be evaluated together.
        require(knots[1] < -48 and knots[2] > 48, 'probe spans several steps')
        fn = CubicHermiteSpline(knots,ys,dys,extrapolate=False)
        coeff.append([fn(0.),fn(0.,1),fn(0.,2)/2,fn(0.,3)/6])
        a,y,z = fn(0.)
        da,dy,dz = fn(0.,1)
        meta['log_rms_slope_hermite'] = (y*dy+z*dz)/(y*y+z*z)-2*da/a
    c0,c1,c2,c3 = np.asarray(coeff).transpose(1,2,0)

    def rms(s):
        a,y,z = c0+s*(c1+s*(c2+s*c3))
        ans = np.empty(1+len(history))
        ans[0] = 1.
        ans[1:] = np.hypot(y,z)/(sqrt(2*RSTAR)*a*a)
        return ans

    require(max(abs(rms(0.)[1:]-[r[0]['rms_over_E0'] for r in history]))<1e-13,
            'recentered cubic changed the central field')
    return rms


def bump(x):
    return exp(-x*x/(1-x*x)) if abs(x)<1 else 0.


RADIUS = 1/quad(bump,0,1,epsabs=1e-14,epsrel=2e-14)[0]


def analytic(T,ratio,transverse):
    k, mass = T*ratio, hypot(MU,transverse)
    p,m = hypot(k+T,mass),hypot(k-T,mass)
    a,b = pi*T*(T+(p-m)/2),pi*T*(T-(p-m)/2)
    return (exp(pi*T*(2*T-p-m))*expm1(-2*a)*expm1(-2*b)
            /(expm1(-2*pi*T*p)*expm1(-2*pi*T*m)))


def integrate(rms, T, shape, tol=2e-13, cutoff=16.):
    if shape == 'sauter':
        end = cutoff*T
        def gate(s): return cosh(s/T)**-2
    else:
        end = RADIUS*T
        def gate(s): return bump(s/end)
    k,p = np.asarray(MODES).T
    k = k*T
    mass = np.hypot(MU,p)
    count = len(rms(0))
    area = np.array([quad(lambda s: gate(s)*rms(s)[i],-end,end,epsabs=3e-13,
                          epsrel=3e-13)[0] for i in range(count)])
    # k is the midpoint of asymptotic kinetic momenta for every profile.
    start,finish = k-area[:,None]/2,k+area[:,None]/2
    angle = .5*np.arctan2(mass,start)
    initial = np.concatenate((-area/2, -np.sin(angle).ravel(),np.cos(angle).ravel()))
    initial = initial.astype(complex)

    def rhs(s,state):
        out = np.empty_like(state)
        out[:count] = gate(s)*rms(s)
        z = state[:count,None].real+k
        x,y = state[count:].reshape(2,count,-1)
        dx,dy = out[count:].reshape(2,count,-1)
        dx[:] = -1j*(z*x+mass*y)
        dy[:] = -1j*(mass*x-z*y)
        return out

    sol = solve_ivp(rhs,(-end,end),initial,method='DOP853',rtol=tol,atol=tol*.003)
    require(sol.success and np.isfinite(sol.y).all(), 'Dirac evolution')
    x,y = sol.y[count:].reshape(2,count,len(k),-1)
    norm = np.max(abs(abs(x)**2+abs(y)**2-1))
    impulse = np.max(abs(sol.y[:count,-1]-area/2))
    angle = .5*np.arctan2(mass,finish)
    out = abs(np.cos(angle)*x[:,:,-1]+np.sin(angle)*y[:,:,-1])**2
    require(np.all((out>=0)&(out<=1)), 'invalid occupations')
    return out,dict(areas=area.tolist(),max_norm_error=norm,max_impulse_error=impulse)


def calculate(history):
    rms = interpolant(history)
    runs = []
    for T in DURATIONS:
        results = {}
        full = {}
        for shape in ('sauter','compact'):
            out,checks = integrate(rms,T,shape)
            loose,_ = integrate(rms,T,shape,tol=2e-12)
            checks['max_solver_change'] = np.max(abs(out-loose))
            if shape=='sauter':
                short,_ = integrate(rms,T,shape,cutoff=12)
                checks['max_tail_change'] = np.max(abs(out-short))
                checks['max_analytic_error'] = max(abs(out[0]-[analytic(T,*m) for m in MODES]))
            require(max(v for name,v in checks.items() if name.startswith('max_'))<1e-9,
                    'integration drift')
            require(max(abs(a-2*T) for a in checks['areas'])<1e-6, 'area mismatch')
            fluence = 4*T/3 if shape=='sauter' else 2*RADIUS*T*quad(
                lambda x:bump(x)**2,0,1,epsabs=2e-14,epsrel=2e-14)[0]
            results[shape] = dict(occupations=out.tolist(),checks=checks,
                                  flat_rms_squared_integral=fluence)
            full[shape] = out
        summary = dict(
            max_gate_change=np.max(abs(full['sauter']-full['compact'])),
            max_unmodulated_gate_change=max(abs(full['sauter'][0]-full['compact'][0])),
            max_modulation=max(np.max(abs(f[1:]-f[0])) for f in full.values()),
            max_pulse_change=max(max(abs(f[2]-f[4])) for f in full.values()),
            max_resolution_change=max(np.max(abs(f[1::2]-f[2::2])) for f in full.values()))
        require(summary['max_gate_change']>.21 and summary['max_modulation']<5.e-6 and
                summary['max_pulse_change']<1.3e-8 and summary['max_resolution_change']<1e-10,
                'probe comparison changed')
        require(full['sauter'][2,2]>full['sauter'][2,1] and
                full['compact'][2,2]<full['compact'][2,1], 'mirrored ordering')
        runs.append(dict(T=T,results=results,summary=summary))
    return dict(E0_GeV2=E0,omega_GeV=OMEGA,mu=MU,compact_radius_over_T=RADIUS,
                modes_k_over_T_and_p_perp=[list(m) for m in MODES],
                profiles=['flat_rms','0-8192','0-16384','1-8192','1-16384'],
                history=[r[0] for r in history],runs=runs)


def compare(new,ref,key='window'):
    if isinstance(new,dict):
        require(new.keys()==ref.keys(),key)
        for name in new:
            compare(new[name],ref[name],key+'/'+name)
    elif isinstance(new,list):
        require(len(new)==len(ref),key)
        for i,value in enumerate(new):
            compare(value,ref[i],key+'/'+str(i))
    elif isinstance(new,str):
        require(new==ref,key)
    else:
        if '/history/' in key:
            tol = 2e-7*abs(ref)
        elif '/checks/' in key or '/summary/' in key:
            tol = 2e-10
        else:
            tol = 2e-11
        require(abs(new-ref)<=tol,key)


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Pass the prepared root of the Cloud 5 archive')
    actual = calculate(histories(Path(sys.argv[1]).resolve()))
    compare(actual,json.loads((HERE/'window.json').read_text()))
    print(json.dumps(actual['runs'][0]['summary'],indent=2,allow_nan=False))
